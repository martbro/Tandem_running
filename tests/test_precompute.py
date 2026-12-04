import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from acmg_snv.criteria import fill_records
from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from acmg_snv.precompute import index_residue, create_tables, residue_candidates
from acmg_snv.precomputed_rules import apply_revel
from acmg_snv.track_cache import apply_tracks, build_tracks, mane_revel
from acmg_snv.web import _classify

ALLELE = "13-20189481-A-G"
TX = "NM_004004.6"
DISEASE = "MONDO:0019497"


class PrecomputationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def test_primary_evidence_and_scoping_without_network(self):
        for allele, expected in ((ALLELE, 11), ("13-20189473-C-T", 10)):
            with patch("socket.socket.connect", side_effect=AssertionError("network")):
                reports = _classify(self.engine, {"variant": allele})["disease_reports"]
            target = next(r for r in reports if r["context"]["disease"] == DISEASE)
            self.assertEqual(target["score"], expected)
            self.assertEqual(target["status"], "review_required")
            self.assertIsNone(target["classification"])
            self.assertTrue(all("precomputed_variables" not in r for r in reports if r is not target))
            rows = {r["code"]: r for r in target["criteria"]}
            for code, points in (("PS4", 4), ("PP1", 4), ("PM3", 2)):
                self.assertEqual(rows[code]["points"], points)
                self.assertTrue(rows[code]["reviewed_publications"][0]["used"])
            self.assertEqual(rows["PP3"]["points"], 1 if allele == ALLELE else None)
            for code in ("BA1", "BS1", "PM2", "PS3"):
                self.assertIsNone(rows[code]["points"])
            self.assertEqual(rows["PM2"]["status"], "not_met")
            self.assertEqual(rows["BA1"]["status"], "not_applied")
            self.assertEqual(rows["PS3"]["status"], "not_applied")

    def test_vep_entry_point_and_conflict(self):
        pasted = ('##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: '
                  'Allele|Consequence|SYMBOL|Feature|MANE_SELECT|REVEL">\n'
                  '13\t20189481\t.\tA\tG\t.\tPASS\tCSQ=G|missense_variant|GJB2|ENST00000382848|NM_004004.6|0.1')
        reports = _classify(self.engine, {"variant": ALLELE, "annotation": pasted})["disease_reports"]
        target = next(r for r in reports if r["context"]["disease"] == DISEASE)
        rows = {r["code"]: r for r in target["criteria"]}
        for code in ("PP3", "BP4"):
            self.assertIn("discordant", rows[code]["reason"])
            self.assertIsNone(rows[code]["points"])
        self.assertEqual(rows["PP1"]["points"], 4)

    def test_other_specification_threshold_and_required_splicing(self):
        policy = self.engine.missense_specs["GN082@1.1"]
        for score, splice, code, strength in ((.773, None, "PP3", "moderate"), (.644, None, "PP3", "supporting"),
                                               (.29, None, "BP4", None), (.29, 0, "BP4", "supporting")):
            rows = fill_records({})
            apply_revel({"key": "x", "revel": score, "spliceai": splice}, rows, lambda c, s: True, None, policy)
            self.assertEqual(rows[code]["strength"], strength)
        self.assertIsNone(mane_revel({"revel_max": "0.91", "vep": ""}, [], "A"))

    def test_compact_cache_and_failed_build(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            variants = path / "panel.txt"
            variants.write_text(ALLELE + "\n" + ALLELE + "\n", encoding="utf-8")
            output = path / "site.db"
            with patch("acmg_snv.track_cache.read_resources", return_value={"release":"test","gnomad":{"version":"test"}}), \
                 patch("acmg_snv.track_cache.population", return_value=({"population_ac": 7, "population_an": 13},"site")) as lookup:
                self.assertEqual(build_tracks(variants, output, "test.json"), 1)
                lookup.assert_called_once()
                variants.write_text(ALLELE + "\ninvalid\n", encoding="utf-8")
                with self.assertRaises(ValueError):
                    build_tracks(variants, path / "failed.db", "test.json")
                self.assertFalse((path / "failed.db").exists())
            with closing(sqlite3.connect(output)) as db:
                rows = [{"gene": "GJB2", "transcript": TX}]
                apply_tracks(db, "test", Variant.parse(ALLELE), rows, {})
                self.assertEqual(rows[0]["population_ac"], 7)
                rows[0]["population_ac"] = 4
                apply_tracks(db, "test", Variant.parse(ALLELE), rows, {})
                self.assertEqual(rows[0]["population_ac"], 4)
                self.assertEqual(apply_tracks(db, "test", Variant.parse("13-20189481-A-C"), rows, {}), [])
            cfg = path / "lab.json"
            cfg.write_text(json.dumps({"assembly":"GRCh38","release":"test","tracks_db":"site.db"}), encoding="utf-8")
            with closing(Classifier(resources=cfg)) as engine:
                report = engine.classify(Variant.parse(ALLELE), {"gene":"GJB2","disease":DISEASE,"inheritance":"AR"})
                self.assertEqual(report["annotation"]["population_ac"], 7)

    def test_comparator_is_a_scoped_lead(self):
        with closing(sqlite3.connect(":memory:")) as db:
            create_tables(db)
            row = {"Variation": f"{TX}(GJB2):c.101T>C (p.Met34Thr)", "Assertion":"Likely Pathogenic",
                   "HGNC Gene Symbol":"GJB2", "Uuid":"test", "Evidence Repo Link":"https://example.org"}
            index_residue(db, row, "other", DISEASE, "AR")
            ctx = {"gene":"GJB2","transcript":TX,"inheritance":"AR"}
            ann = {"consequence":"missense_variant","hgvsp":"p.Met34Thr","key":"target"}
            self.assertEqual(residue_candidates(db, ann, ctx, {DISEASE})[0]["code"], "PS1")
            ann["hgvsp"] = "p.Met34Val"
            self.assertEqual(residue_candidates(db, ann, ctx, {DISEASE})[0]["code"], "PM5")
            self.assertFalse(residue_candidates(db, ann, ctx | {"inheritance":"AD"}, {DISEASE}))
            self.assertFalse(residue_candidates(db, ann | {"key":"other"}, ctx, {DISEASE}))
