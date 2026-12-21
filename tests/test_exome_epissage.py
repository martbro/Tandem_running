"""Audit the entire canonical SNV atlas and its offline decision path."""

from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from acmg_snv.ann_mane import ManeStore
from acmg_snv.ann_vcf import merge_predictions, parse_vcf_annotation
from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from acmg_snv.panel_reference import PanelReference
from acmg_snv.panel_splice import (
    atlas, concordant, decision, filter_site, measure, preserved, shifted,
)
from catalogue.benchmark.panel_audit import loss_audit
from catalogue.benchmark.tandem import decision as compact

DATA = Path(__file__).resolve().parents[1] / "acmg_snv" / "data"


class Canonical(TestCase):
    @classmethod
    def setUpClass(cls):
        ref = PanelReference(DATA / "mane-grch38-bases.sqlite")
        cls.addClassCleanup(ref.close)
        cls.store = ManeStore(DATA / "mane-v1.5.sqlite", ref)
        cls.addClassCleanup(cls.store.close)
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def test_reference(self):
        self.assertEqual(len(atlas()), 11)
        count = 0
        for gene, entry in atlas().items():
            for key, scores in entry["records"].items():
                rows = self.store.lookup(Variant.parse(key))
                tx = entry["transcript"]
                row, = [r for r in rows if r["transcript"] == tx]
                self.assertEqual(gene, row["gene"])
                self.assertIn(row["splice_offset"], (-2, -1, 1, 2))
                self.assertEqual(len(scores), 8)
                self.assertTrue(all(-1 <= v <= 1 for v in scores))
                count += 1
        self.assertEqual(count, 1812)

    def project(self, gene, key):
        key = Variant.parse(key)
        rows = self.store.lookup(key)
        row, = [r for r in rows if r["gene"] == gene]
        spec = dict(gene=gene, transcript=row["transcript"])
        target = {}
        ann = dict(key=key.key)
        wrong = dict(row, transcript="NM_0.0")
        self.assertIsNone(measure(spec, wrong, ann))
        self.assertIsNone(measure(spec, row, dict(key="other")))
        level, _ = decision(spec, row, ann, target)
        return level, target["splice_prediction"]["state"]

    def test_frames(self):
        for gene, key, level in [
            ("GAA", "17-80113368-T-G", "very_strong"),
            ("GAA", "17-80110057-T-G", "strong"),
            ("GAA", "17-80118652-G-T", "moderate"),
            ("GCK", "7-44152270-C-T", "very_strong"),
            ("HNF4A", "20-44428334-G-T", "strong"),
            ("HNF4A", "20-44413802-T-A", "very_strong"),
            ("ACADVL", "17-7224716-T-G", "very_strong"),
            ("IDUA", "4-1002487-T-G", "very_strong"),
        ]:
            self.assertEqual(self.project(gene, key), (level, "projected"))

    def test_review(self):
        for gene, key, reason in [
            ("PAH", "12-102894920-T-G", "gain"),
            ("PAH", "12-102917069-A-G", "site"),
            ("GAA", "17-80119271-G-T", "loss"),
            ("GCK", "7-44188908-C-T", "boundary"),
            ("GAMT", "19-1399197-T-G", "panel"),
            ("ITGB3", "17-47307639-T-G", "panel"),
        ]:
            self.assertEqual(self.project(gene, key), (None, reason))

    def report(self, key):
        with patch("socket.socket.connect", side_effect=AssertionError):
            data = self.engine.classify(Variant.parse(key), {})
        for r in data.get("disease_reports", [data]):
            rows = {c["code"]: c for c in r["criteria"]}
            if "GN0" in rows["PVS1"]["reason"]:
                return r, rows
        self.fail(key)

    def test_negative_strand(self):
        report, rows = self.report("12-102852814-C-T")
        row = rows["PVS1"]
        self.assertEqual(row["points"], 8)
        self.assertEqual(report["status"], "review_required")
        for token in ("OpenSpliceAI", "hypothétique", "codon 295", "NMD"):
            self.assertIn(token, row["reason"])
        self.assertNotIn("spliceai", report["annotation"])
        self.assertEqual(row["splice_prediction"]["loss_min"], .959305,
                         msg=str(row["splice_prediction"]))
        for code in ("PP3", "BP4", "PM4", "PS3"):
            self.assertFalse(rows[code]["points"])

    def test_veto(self):
        report, rows = self.report("12-120999628-G-C")
        self.assertTrue(rows["PVS1"]["panel_suspended"])
        self.assertFalse(rows["PVS1"]["points"])
        refs = [dict(key="x", met=dict(PVS1="strong"))]
        counts = loss_audit(refs, {"x": compact(report)})["canonical"]
        self.assertEqual(counts["model_available"], 1)
        self.assertEqual(counts["splice_projected"], 1)
        self.assertEqual(counts["suspended"], 1)
        self.assertEqual(counts["recovered"], 0)

    def test_initiation(self):
        for key, points in [
            ("4-987085-A-G", 8), ("19-1401476-T-C", 2), ("12-120978770-T-C", 8),
        ]:
            _, rows = self.report(key)
            self.assertEqual(rows["PVS1"]["points"], points)


class Filters(TestCase):
    def test_site(self):
        meta = dict(splice_motif="GT")
        row = dict(hgvsc="c.8+1G>C", splice_offset=1, transcript_geometry=meta)
        data = dict(ref=.8, alt=.0, loss_min=.8, gain_max=.199)
        self.assertIsNone(filter_site(row, {}, data, {}))
        for key, val in [
            ("gain_max", .2), ("ref", .799), ("loss_min", .799), ("alt", .201),
        ]:
            self.assertTrue(filter_site(row, {}, data | {key: val}, {}))
        for ann in [
            dict(lof=dict(predicted_nmd=False)), dict(splice_offset=-1),
            dict(lof=dict(splice_cautions_reviewed=False)),
            dict(splice_effect_predicted=False),
        ]:
            self.assertTrue(filter_site(row, ann, data, {}))
        meta["splice_motif"] = "GC"
        self.assertTrue(filter_site(row, {}, data, {}))

    def test_panel_boundaries(self):
        for pos, nmd, expected in [
            (915, True, "very_strong"), (916, False, None),
            (917, None, None), (917, False, "moderate"),
        ]:
            skip = dict(stop_residue=pos, predicted_nmd=nmd)
            self.assertEqual(shifted("GAA", 15, skip), expected)
        for gene in ("ACADVL", "IDUA", "PAH"):
            self.assertIsNone(shifted(gene, 4, skip))
        for gene, exon in [("GAA", 17), ("HNF1A", 7), ("HNF4A", 5)]:
            data = dict(protein_fraction_lost=.1)
            self.assertIsNone(preserved(gene, exon, data))

    def test_csq(self):
        cols = ["Allele", "SYMBOL", "SpliceAI_pred_SYMBOL"]
        cols += ["SpliceAI_pred_DS_" + k for k in ("AG", "AL", "DG", "DL")]
        v = Variant.parse("12-102852814-C-T")
        line = "12\t102852814\t.\tC\tT\t.\tPASS\tCSQ=T|PAH|PAH|0|0|0.1|0.8"
        target = {}
        row, = parse_vcf_annotation(v, line, cols)
        merge_predictions(target, row)
        self.assertEqual(target["spliceai_deltas"], [0, 0, .1, .8])
        self.assertTrue(concordant(target, 1))
        self.assertFalse(concordant(target, -2))
        part, = parse_vcf_annotation(v, line.replace("0.1", "."), cols)
        merge_predictions(target, part)
        self.assertNotIn("spliceai_deltas", target)
        self.assertFalse(concordant(target, 1))

    def test_external(self):
        for ds in [[], [0, 0, 0], [0, 0, .2, .8], [0, 0, 0, .7],
                   [0, None, 0, .8], [False, 0, 0, .8], [0, 0, 0, .9]]:
            self.assertFalse(concordant(dict(spliceai=.8, spliceai_deltas=ds),
                                        1))
        ann = dict(spliceai=.9, spliceai_deltas=[0, .9, 0, 0])
        self.assertTrue(concordant(ann, -1))
        self.assertFalse(concordant(ann | dict(spliceai_applicable=False), -1))
