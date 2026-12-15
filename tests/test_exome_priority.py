"""Regression cases for exome review. No clinical or network input."""

import io
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.exome_compare import changes, coverage, paired, positions
from acmg_snv.exome_population import install
from acmg_snv.exome_rank import (
    eligible_partner,
    review_pairs,
    pair_options,
    pairing,
    phase,
    ranked_cases,
    details,
)
from acmg_snv.model import Variant
from acmg_snv.vcep import Catalog, apply_profile
from catalogue.exome import compare_recall
from catalogue.exome.pair_trial import choose, rank
from test_exome_resources import COLS, HEADER, INFO, ROW, write


def event(pos, gt="0|1", parent="inconnu", weight=0):
    return {
        "allele": f"chr1:{pos}:A:G",
        "call": {"gt": gt, "ps": "7", "index": 1},
        "origin": parent,
        "priority": weight,
        "weights": {"PP3": weight},
        "effect": "missense_variant",
        "quality": [],
        "transcript": "NM_test",
        "disease": "test",
    }


class Families(unittest.TestCase):
    def test_conflict(self):
        a = event(2, parent="paternel")
        for gt, parent in [("1|0", "paternel"), ("0|1", "maternel")]:
            b = event(4, gt, parent)
            self.assertEqual(phase(a, b), "discordante")
            self.assertIsNone(pair_options([a, b]))
        self.assertIsNone(pair_options([a, event(5)]))

    def test_molecular_support(self):
        a = event(1, "0/1", weight=1)
        b = event(3, "0/1")
        c = event(7, "0/1", weight=1)
        b["weights"] = {"PP4": 0.5, "panel": 1}
        self.assertEqual(pair_options([a, b])[-1], 1)
        self.assertEqual(pair_options([a, b, c])[2], c)
        self.assertEqual(pair_options([a, c])[-1], 1)
        a["origin"], c["origin"] = "maternel", "paternel"
        self.assertEqual(pair_options([a, c])[-1], 2)
        self.assertEqual(pair_options([b, event(9)])[-1], 1)

    def test_same_site(self):
        a, b = event(1, "1/2"), event(1, "1/2")
        b["allele"] = "chr1:1:A:T"
        a["call"].update(multi_record=7)
        b["call"].update(index=2, multi_record=8)
        self.assertIsNone(pairing(a, b))
        b["call"]["multi_record"] = 7
        self.assertEqual(pairing(a, b), "deux ALT du même génotype")

    def test_synonymous(self):
        a = dict(event(1), effect="synonymous_variant")
        self.assertFalse(eligible_partner(a))
        a["annotation"] = {"spliceai": 0.2}
        self.assertTrue(eligible_partner(a))
        a["annotation"]["projection_conflict"] = True
        self.assertFalse(eligible_partner(a))
        self.assertFalse(eligible_partner(dict(event(1), transcript="")))

    def test_pair_validation(self):
        a, b = "chr1:1:A:G", "chr1:3:A:G"
        self.assertIsNone(choose([a, b], {"G": {("chr1", "3")}}))
        row = dict(
            event(1),
            mode="AR",
            gene="G",
            partner=b,
            category="primary",
            tie=0,
            score=None,
        )
        self.assertEqual(rank([row], [b, a], "G", set()), 1)
        self.assertIsNone(rank([row], [b, a], "H", set()))
        self.assertIsNone(rank([row], [a, "other"], "G", set()))

    def test_phase_not_pm3(self):
        header = HEADER + COLS + "\tFORMAT\tCASE\n"
        line = ROW.replace("A\tG", "A\tG,T") + ".\tGT\t1/2\n"
        with (
            tempfile.TemporaryDirectory() as folder,
            closing(sqlite3.connect(":memory:")) as db,
            closing(Classifier()) as engine,
        ):
            opts = {"directory": folder}
            stream = io.StringIO(header + line)
            paired(db, engine, stream, opts, Path(folder))
            row = next(r for r in ranked_cases(db) if r["partner"])
            pairs = list(review_pairs(db, [row["allele"]]))
            self.assertTrue(any(p["bonus"] == row["bonus"] for p in pairs))
            for v in details(db, row):
                pm3 = next(c for c in v["criteria"] if c["code"] == "PM3")
                expected = 2 if v["allele"].endswith(":G") else None
                self.assertEqual(pm3["points"], expected)
                if expected:
                    self.assertIn(
                        "PMID:31160754:S2:compound", pm3["evidence_ids"]
                    )
                self.assertIn("Bonus de tri unique", pm3["lead"])


class PopulationTrial(unittest.TestCase):
    def test_exits(self):
        rows = [dict(allele="a", partner="b", rank=1, category="primary")]
        baseline = positions(rows)
        report = changes(baseline, {"a": 2, "c": 1}, 1)
        self.assertEqual(report["exited"], 2)
        self.assertEqual(report["entered"], 1)
        with self.assertRaises(ValueError):
            coverage({"files": {}})

    def test_paired_gains_and_losses(self):
        rows = [
            ({"hpo": a}, {"hpo": b})
            for a, b in [(1, 2), (50, None), (120, 50), (None, 39)]
        ]
        report = compare_recall.changes(rows, "hpo", 50)
        self.assertEqual(
            report,
            {
                "without": 2,
                "with": 3,
                "gained": 2,
                "lost": 1,
            },
        )

    def test_reject_incomplete_or_different_sources(self):
        with tempfile.TemporaryDirectory() as tmp:
            left, right = Path(tmp) / "a", Path(tmp) / "b"
            for folder in (left, right):
                folder.mkdir()
                for name in ("spikes.vcf", "labels.json", "HG.coding.vcf"):
                    (folder / name).write_text("identical")
                files = {} if folder == left else {"1": {"extract": True}}
                status = {"gnomad": {"files": files, "missing": ["X"]}}
                (folder / "spikes.json").write_text(json.dumps(status))
            with self.assertRaisesRegex(ValueError, "24 index"):
                compare_recall.check(left, right, ["HG"])
            (right / "HG.coding.vcf").write_text("different")
            with self.assertRaisesRegex(ValueError, "HG.coding.vcf"):
                compare_recall.check(left, right, ["HG"])

    def test_paired(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            closing(sqlite3.connect(":memory:")) as db,
            closing(Classifier()) as engine,
            patch("socket.socket.connect", side_effect=AssertionError),
        ):
            folder = Path(tmp)
            path = folder / "gnomad.exomes.v4.1.sites.chr13.vcf.bgz"
            write(path, INFO.replace("AC_grpmax=1", "AC_grpmax=200"))
            install(path, folder, extract=True)
            data = io.StringIO(HEADER + COLS + "\n" + ROW + ".\n")
            options = {"directory": folder, "compare_population": True}
            stats = paired(db, engine, data, options, folder)
            self.assertFalse(stats["population_comparison"]["complete"])
            self.assertEqual(stats["gnomad_hits"], 1)
            self.assertIn(
                "chr13:",
                (folder / "comparaison.tsv").read_text(encoding="utf-8-sig"),
            )


class Cardiac(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = Catalog()

    def assess(self, gene, faf, confirmed=True, **extra):
        data = dict(
            popmax_faf=faf,
            popmax_an=10000,
            population_pass=True,
            population_source="gnomAD v4.1",
        )
        context = {"vcep_population_confirmed": confirmed}
        profile = self.catalog.resolve(gene, "MONDO:0005045", "AD")["profile"]
        return apply_profile(profile, data | extra, context, {})

    def test_thresholds(self):
        self.assertEqual(self.assess("MYBPC3", 0.0001), {})
        self.assertEqual(
            self.assess("MYBPC3", 0.0002)["BS1"]["strength"], "strong"
        )
        for gene in "MYH7 TNNI3 TNNT2 TPM1 ACTC1 MYL2 MYL3".split():
            self.assertEqual(
                self.assess(gene, 0.0001)["BS1"]["status"], "applied"
            )
            self.assertEqual(list(self.assess(gene, 0.001)), ["BA1"])

    def test_mybpc3_requires_comparable_population(self):
        data = dict(
            popmax_faf=0.00021,
            popmax_an=30000,
            population_pass=True,
            population_source="gnomAD v4.1",
        )
        ctx = dict(gene="MYBPC3", inheritance="AD", disease="MONDO:0005045")
        v = Variant("11", 47332100, "T", "A")
        with closing(Classifier()) as engine:
            for confirmed in (False, True):
                ctx["vcep_population_confirmed"] = confirmed
                r = engine.classify(v, ctx, local_population=data)
                bs1 = next(c for c in r["criteria"] if c["code"] == "BS1")
                self.assertEqual(bs1["points"], -4 if confirmed else None)
                self.assertEqual(r["status"], "review_required")
                self.assertIn("GN095", bs1["source"])

    def test_guards(self):
        advisory = self.assess("TNNT2", 0.002, False)["BA1"]
        self.assertNotIn("strength", advisory)
        self.assertEqual(advisory["status"], "not_evaluable")
        self.assertEqual(self.assess("MYBPC3", 0.1, popmax_an=9999), {})
        self.assertEqual(self.assess("MYBPC3", 0.1, population_pass=False), {})
        for d, mode in [("MONDO:0005021", "AD"), ("MONDO:0005045", "AR")]:
            self.assertIsNone(
                self.catalog.resolve("MYBPC3", d, mode)["profile"]
            )


class MatchedControls(unittest.TestCase):
    def test_strict_expert_calls(self):
        from catalogue.exome.expert_trial import parse

        row = (
            "1\t10\t.\tA\tT\t.\tPASS\tCLNREVSTAT=reviewed_by_expert_panel;"
            "GENEINFO=GENE:1;CLNSIG=Benign;ORIGIN=1"
        )
        index = {"1": [(1, 15)]}
        self.assertEqual(parse(row, index)[1:], ("GENE", "control"))
        for old, new in [
            ("ORIGIN=1", "ORIGIN=2"),
            ("GENE:1", "GENE:1|OTHER:2"),
            ("Benign", "Uncertain_significance"),
            ("reviewed_by_expert_panel", "single_submitter"),
        ]:
            self.assertIsNone(parse(row.replace(old, new), index))

    def test_matched_sampling_is_bounded_and_stable(self):
        from acmg_snv.exome_input import Allele
        from catalogue.exome.expert_trial import matches

        def group(alt):
            return {i: Allele("1", i, "A", alt) for i in range(1, 10)}

        rows = {"positive": group("C"), "control": group("T")}
        first = list(matches({"G": rows}))
        self.assertEqual(len(first), 5)
        rows["control"] = dict(reversed(list(rows["control"].items())))
        self.assertEqual(list(matches({"G": rows})), first)
