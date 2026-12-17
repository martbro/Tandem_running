"""Small synthetic chromosomes exercise the offline install and paired run."""

import hashlib
import io
from contextlib import closing, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

from acmg_snv.exome_local import InstalledClassifier
from acmg_snv.exome_population import install
from acmg_snv.exome_research import insert, reason
from acmg_snv.exome_web import visible
from acmg_snv.model import CHROMOSOMES, Variant
from catalogue.benchmark import ranking, ssd
from catalogue.benchmark.common import fingerprint, read, snapshot

KEY = "chr13:20189481:A:G"


def chromosome(root, chrom):
    path = root / f"gnomad.exomes.v4.1.1.sites.chr{chrom}.vcf"
    names = "AC AN grpmax AC_grpmax AN_grpmax fafmax_faf95_max"
    content = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chr{chrom},assembly=gnomAD_GRCh38>",
        *(f"##INFO=<ID={k},Number=1>" for k in names.split()),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        f"chr{chrom}\t20189481\t.\tA\tG\t.\tPASS\t"
        "AC=4;AN=80000;grpmax=afr;AC_grpmax=3;AN_grpmax=11000",
    ]
    path.write_text("\n".join(content) + "\n", encoding="ascii")
    return path


def manifest(root):
    result = {}
    for c in CHROMOSOMES:
        raw = chromosome(root, c).read_bytes()
        md5 = hashlib.md5(raw, usedforsecurity=False).hexdigest()
        result[c] = dict(bytes=len(raw), md5=md5)
    return result


def inputs():
    ref = dict(key=KEY, gene="GJB2", truth="P/LP")
    call = dict(prediction="LP", status="returned", criteria={})
    return [ref], snapshot("GeneBe", [KEY], {KEY: call})


class Offline(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.args = SimpleNamespace(
            directory=self.root,
            source=self.root,
            bench=self.root,
            series=["pilot"],
            check=False,
            indexed=False,
            output=None,
        )

    def test_paired(self):
        expected = manifest(self.root)
        with (
            patch("acmg_snv.exome_gnomad.manifest", return_value=expected),
            patch("acmg_snv.exome_population.manifest", return_value=expected),
            patch.object(ssd, "inputs", return_value=inputs()),
            patch("socket.socket.connect", side_effect=AssertionError),
            redirect_stdout(io.StringIO()),
        ):
            self.args.check = True
            ssd.run(self.args)
            self.assertFalse((self.root / "ssd").exists())
            self.args.check = False
            ssd.run(self.args)
            with self.assertRaises(ValueError):
                ssd.run(self.args)
        self.check_reports(self.root / "ssd")

    def check_reports(self, out):
        table = (out / "pilot/criteres.tsv").read_text(encoding="utf-8-sig")
        self.assertIn("PM2", table)
        self.assertTrue((out / "bilan.html").exists())
        self.assertTrue((out / "pilot/genebe/rapport.html").exists())
        info = read(out / "pilot/effet/resultats.json")
        self.assertEqual(ssd.counts(info), 1)
        self.assertEqual(info["sources"][0]["resources"]["hits"], 0)
        self.assertEqual(
            len(read(out / "bilan.json")["resources"]["gnomad"]["files"]), 24
        )

    def test_extract(self):
        path = chromosome(self.root, "13")
        with self.assertRaisesRegex(ValueError, "24 VCF"):
            ssd.install(self.args)
        install(path, self.root, extract=True)
        self.args.indexed = True
        with self.assertRaisesRegex(ValueError, "incomplets"):
            ssd.install(self.args)
        with closing(InstalledClassifier(self.root)) as engine:
            hit = engine.classify(Variant.parse("13-20189481-A-G"), {})
            miss = engine.classify(Variant.parse("13-20189481-A-T"), {})
            self.assertTrue(hit["local_index"]["matched"])
            self.assertTrue(hit["local_index"]["extract"])
            self.assertFalse(miss["local_index"]["matched"])
            for report in miss.get("disease_reports", [miss]):
                self.assertFalse(
                    any(
                        c["code"] == "PM2" and c["status"] == "applied"
                        for c in report["criteria"]
                    )
                )

    def test_no_inferred_eligibility(self):
        from acmg_snv.rule_population import assess_population

        ann = dict(
            population_pass=True,
            population_group="nfe",
            population_source="gnomAD",
            population_eligible=False,
            population_ac=4000,
            population_an=50000,
        )
        for criterion in assess_population(ann, {}).values():
            self.assertEqual(criterion["status"], "not_evaluable")
            self.assertIn("4000/50000", criterion["reason"])

    def test_explicit_values_skip_lookup(self):
        with closing(InstalledClassifier(self.root)) as engine:
            with patch.object(
                engine.installed.population,
                "lookup",
                side_effect=AssertionError,
            ):
                engine.classify(
                    Variant.parse("13-20189481-A-G"), {}, local_site=None
                )


def row():
    data = dict(public=[], internal=None, common=False)
    return dict(
        observations=data,
        quality=[],
        reference_checked=True,
        transcript="NM",
        classification=None,
        provisional=None,
        criteria=[],
        effect="missense_variant",
        disease="",
        origin="inconnu",
        call={},
        weights={"PP3": 1},
    )


def item(priority):
    return ([1, priority, 0], "Test", "GENE", "", None)


class Review(TestCase):
    def test_guards(self):
        r = row()
        self.assertIsNone(reason(r))
        r["call"]["copies"] = 2
        self.assertTrue(reason(r))
        for change in (
            dict(quality=["DP"]),
            dict(classification="B"),
            dict(provisional="LB"),
            dict(disease="MONDO:1"),
            dict(annotation=dict(projection_conflict=True)),
            dict(reference_checked=False),
            dict(effect="synonymous_variant"),
            dict(criteria=[dict(code="BP4", status="applied")]),
        ):
            self.assertIsNone(reason(r | change))
        data = r["observations"]
        data["public"] = [["1", "Pathogenic", ""]]
        self.assertIn("P/LP", reason(r))
        data["internal"] = {"class": "LB"}
        self.assertIsNone(reason(r))
        data["internal"] = None
        data["gnomad"] = dict(faf=0.005, faf_an=10000, faf_group="nfe")
        self.assertIsNone(reason(r))

    def test_limit_no_duplicates(self):
        main = [dict(allele=str(k), category="primary") for k in range(60)]
        items = {k: item(i) for i, k in enumerate("abcd")}
        extra = [dict(allele=k, category="research") for k in items]
        rows = insert(main + extra, items)
        promoted = [r for r in rows if visible(r, "exploratory")]
        self.assertEqual([r["rank"] for r in promoted], [20, 35, 50])
        self.assertEqual([r["allele"] for r in promoted], list("dcb"))
        self.assertEqual(len({r["allele"] for r in rows}), 64)
        self.assertEqual(rows[-1]["rank"], 1)
        self.assertEqual(rows[20]["allele"], "19")
        self.assertTrue(all(r["score"] is None for r in promoted))

    def test_one_spike_at_a_time(self):
        cases = [dict(key=k, base="bg") for k in "xy"]
        study = dict(groups=dict(bg=["b"], spikes=["x", "y"]), cases=cases)
        logs = dict(spikes=dict(exploratory=dict(x=item(2), y=item(1))))
        calls = {
            "b": {"bg": [1, 1, 1]},
            "x": {"spikes": None},
            "y": {"spikes": None},
        }
        doc = snapshot(
            "Tandem rank", calls, calls, logs=logs, study=fingerprint(study)
        )
        self.assertEqual(ranking.ranks(study, doc), dict(x=2, y=2))
