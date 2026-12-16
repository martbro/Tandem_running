"""Offline population, protein, phenotype and specification checks."""

import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.exome_frequency import adjustment
from acmg_snv.exome_hpo import ancestry, build, lookup, status
from acmg_snv.exome_missense import observations, segment, support, tie
from acmg_snv.exome_rank import eligible_partner
from acmg_snv.exome_score import signals
from acmg_snv.model import Variant
from catalogue.exome.replay import position
from catalogue.exome.build_rmc import boundary


class Population(unittest.TestCase):
    def setUp(self):
        self.site = dict(faf=0.001, faf_group="nfe", faf_an=10000)
        self.data = dict(public=[], gnomad=self.site)
        self.report = dict(criteria=[], context=dict(inheritance="AD"))

    def test_inheritance(self):
        for mode, expected in (
            ("AD", {"FAF_AD": -1}),
            ("XLD", {"FAF_XLD": -1}),
            ("XL", {}),
            ("AR", {}),
            ("other", {}),
        ):
            self.report["context"]["inheritance"] = mode
            self.assertEqual(
                adjustment(self.report, self.data, False), expected
            )
        self.report["context"]["inheritance"] = "AR"
        self.site["faf"] = 0.005
        self.assertEqual(
            adjustment(self.report, self.data, False), {"FAF_AR": -0.5}
        )
        self.assertEqual(
            adjustment(self.report, self.data, True), {"fréquent": -4}
        )

    def test_exceptions(self):
        for key in ("ba1_exception", "high_penetrance"):
            ctx = dict(inheritance="AD")
            ctx[key] = key == "ba1_exception"
            r = dict(self.report, context=ctx)
            self.assertEqual(adjustment(r, self.data, True), {})
        for code in ("BS1", "BA1", "PVS1", "PM3"):
            r = dict(self.report, criteria=[dict(code=code, status="applied")])
            self.assertEqual(adjustment(r, self.data, True), {})
        self.data["public"] = [(1, "Pathogenic", ""), (2, "Benign", "")]
        self.assertEqual(adjustment(self.report, self.data, False), {})

    def test_missing_and_invalid(self):
        for bad in (
            {"faf_an": 9999},
            {"faf_group": ""},
            {"faf": None},
            {"faf": float("nan")},
            {"faf": 1.1},
        ):
            data = dict(self.data, gnomad=self.site | bad)
            self.assertEqual(adjustment(self.report, data, False), {})

    def test_ar_pair_can_still_form(self):
        v = dict(
            priority=-0.5,
            weights={"FAF_AR": -0.5},
            quality=[],
            transcript="T",
            disease="D",
            effect="missense_variant",
        )
        self.assertTrue(eligible_partner(v))
        self.assertFalse(eligible_partner(dict(v, priority=-1)))


class Phenotypes(unittest.TestCase):
    def test_ontology(self):
        with (
            tempfile.TemporaryDirectory() as root,
            closing(sqlite3.connect(":memory:")) as db,
            closing(sqlite3.connect(":memory:")) as index,
        ):
            path = Path(root) / "hp.obo"
            path.write_text(ONTOLOGY)
            db.execute("CREATE TABLE hpo(gene,term)")
            db.execute("CREATE TABLE source(name,sha256)")
            db.execute("INSERT INTO source VALUES('hpo','first')")
            db.executemany(
                "INSERT INTO hpo VALUES(?, 'HP:0000120')",
                ((f"G{i}",) for i in range(60)),
            )
            db.execute("INSERT INTO hpo VALUES('A','HP:0000121')")
            build(index, db, path)
            self.assertEqual(status(index, db)["genes"], 61)
            self.check_index(index)
            db.execute("UPDATE source SET sha256='new'")
            with self.assertRaises(ValueError):
                status(index, db)

    def check_index(self, db):
        hits, weights = lookup(db, ["HP:0000122"])
        self.assertEqual(weights, {"A": 0.25})
        self.assertIn("via HP:0000119", hits["A"][0])
        _, weights = lookup(db, ["HP:0000122", "HP:0000221"])
        self.assertEqual(weights, {"A": 0.5})
        self.assertFalse(lookup(db, ["HP:0000118", "HP:0000005"])[0])

    def test_no_cycle(self):
        with self.assertRaises(ValueError):
            ancestry({"X": ["Y"], "Y": ["X"]})

    def test_no_extra_points(self):
        r = dict(context={}, criteria=[])
        data = {"hpo_weight": 0.25}
        hits = ["HP:0000122", "HP:0000122"]
        self.assertEqual(signals(r, "", data, hits)["PP4"][0], 0.25)
        r["criteria"] = [{"code": "PP4", "status": "applied"}]
        self.assertNotIn("PP4", signals(r, "", data, hits))

    def test_replay_with_competing_pair(self):
        def row(key, priority, partner=""):
            return dict(
                allele=key,
                gene=key,
                disease="D",
                mode="AR",
                score=0,
                partner=partner,
                priority=priority,
                tie=0,
                category="primary",
            )

        rows = [row("a", 1, "b"), row("b", 2), row("a", 0), row("c", 0)]
        self.assertEqual(position(rows, "a", {"c": 0.25}), (3, "a"))
        self.assertEqual(position(rows, "a", {"a": 0.5, "c": 0.25}), (2, "a"))


ONTOLOGY = """[Term]
id: HP:0000118
[Term]
id: HP:0000119
is_a: HP:0000118 ! root
[Term]
id: HP:0000120
is_a: HP:0000118
[Term]
id: HP:0000121
alt_id: HP:0000221
is_a: HP:0000119
is_a: HP:0000120
[Term]
id: HP:0000122
is_a: HP:0000119
[Term]
id: HP:0000005
"""


class Protein(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def test_protein_identity(self):
        ann = dict(
            gene="SEPHS1",
            transcript="NM_012247.5",
            consequence="missense_variant",
            hgvsp="p.(Arg371Gln)",
        )
        db = self.engine.pm1_atlas.db
        obs = observations(db, ann, ann)
        self.assertIn("UniProt", support(obs, {}))
        self.assertIsNone(observations(db, dict(ann, hgvsp="p.Ala371Gln"), ann))
        self.assertIsNone(observations(db, ann, dict(ann, transcript="OTHER")))
        self.assertEqual(boundary("Arg2", "ARM"), 2)
        self.assertIsNone(boundary("Met2", "ARM"))

    def test_regional_guards(self):
        self.assertTrue(segment("NM_000020.3", 1))
        obs = dict(rmc=dict(oe=0.4, p=0.001), features=[])
        data = {"missense_reason": support(obs, {})}
        self.assertEqual(tie({"criteria": []}, data), 0.125)
        r = {"criteria": [dict(code="PM1", status="not_applicable")]}
        self.assertEqual(tie(r, data), 0)
        obs["rmc"]["p"] = 0.01
        self.assertFalse(support(obs, {}))

    def pp3(self, gene, score, **kwargs):
        scope = self.engine.catalog.for_gene(gene)[0]
        ctx = dict(disease=scope["disease"], inheritance=scope["inheritance"])
        ann = dict(
            gene=gene,
            transcript="NM_TEST.1",
            mane="MANE Select",
            source="synthetic",
            consequence="missense_variant",
            revel=score,
        )
        with patch("socket.socket.connect", side_effect=AssertionError):
            report = self.engine.classify(
                Variant("1", 123, "A", "G"), ctx, ann | kwargs
            )
        self.assertEqual(report["status"], "review_required")
        return next(c for c in report["criteria"] if c["code"] == "PP3")

    def test_all_new_specs(self):
        count = 0
        for policy in self.engine.missense_specs.values():
            if "scope" not in policy or "predictors" in policy:
                continue
            row = self.pp3(policy["scope"]["gene"], 0.96)
            self.assertEqual(row["strength"], policy["PP3"][0]["strength"])
            self.assertIn(policy["url"], row["source"])
            count += 1
        self.assertEqual(count, 16)

    def test_boundaries(self):
        self.assertEqual(self.pp3("OTC", 0.932)["points"], 4)
        self.assertEqual(self.pp3("OTC", 0.773)["points"], 2)
        self.assertEqual(self.pp3("OTC", 0.644)["points"], 1)
        self.assertIsNone(self.pp3("CYP1B1", 0.7725)["points"])
        self.assertIsNone(self.pp3("ABCD1", 0.85)["points"])
        self.assertIsNone(
            self.pp3("PAX6", 0.99, revel_applicable=False)["points"]
        )
        with patch.dict(self.engine.missense_specs["GN156@1.0"], sha256="new"):
            self.assertIsNone(self.pp3("OTC", 0.96)["points"])
