"""Loss-of-function profiles, native projections and uncensored diagnostics."""

import io
import sqlite3
from contextlib import closing
from unittest import TestCase
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_rank import unpack
from acmg_snv.model import Variant
from acmg_snv.panel_loss import caution, coding_limit, splice_defect
from acmg_snv.transcript_geometry import nmd_geometry, nmd_note
from catalogue.benchmark.panel_audit import loss_audit
from catalogue.benchmark.review import loss_table
from catalogue.benchmark.tandem import resolve


def pvs1(report):
    return next(row for row in report["criteria"] if row["code"] == "PVS1")


class Boundaries(TestCase):
    def test_junction(self):
        for distance, prediction in [
            (50, False), (51, None), (55, None), (56, True),
        ]:
            ends = [300, 600, 900]
            stop = 600 - distance
            fields = nmd_geometry(ends, stop, 0)
            self.assertIs(fields.get("predicted_nmd"), prediction)
            message = nmd_note(ends, stop, 0, fields)
            self.assertIn(f"{distance} nt", message)
        tiny = nmd_geometry([300, 309, 500], 270, 0)
        self.assertFalse(tiny["predicted_nmd"])

    def test_uncertain(self):
        for ends, pos, label in [
            ([300, 600], 299, "partagé"),
            ([300, 600], 120, "réinitiation"),
            ([401, 600], 275, "400 nt"),
        ]:
            data = nmd_geometry(ends, pos, 0)
            self.assertNotIn("predicted_nmd", data)
            self.assertIn(label, nmd_note(ends, pos, 0, data))

    def test_positions(self):
        for gene, change, expected in [
            ("HNF1A", 1767, "very_strong"), ("HNF1A", 1768, None),
            ("HNF1A", 1769, "strong"), ("HNF1A", 1803, "strong"),
            ("HNF1A", 1804, "supporting"), ("HNF4A", 1257, "very_strong"),
            ("HNF4A", 1258, "supporting"), ("RPE65", 1584, "very_strong"),
            ("RPE65", 1585, "strong"), ("GAA", 2746, None),
        ]:
            codon = (change + 2) // 3
            self.assertEqual(coding_limit(gene, codon, change, {})[0], expected)

    def test_escape(self):
        for gene, codon, expected in [
            ("GAMT", 213, "strong"), ("GAMT", 214, "moderate"),
            ("GAA", 917, "moderate"), ("GAA", 916, None),
            ("GCK", 435, "very_strong"), ("ITGB3", 610, None),
        ]:
            meta = dict(computed_lof=dict(predicted_nmd=False),
                        protein_length=236, exon_number=10)
            level, _ = coding_limit(gene, codon, 3 * codon, meta)
            self.assertEqual(level, expected)

    def test_cautions(self):
        report = dict(reference_checked=True, vcep={},
                      context=dict(gene_disease_validity="strong"))
        rows = {k: dict(status="not_evaluable") for k in ("BS3", "BP7", "BP4")}
        self.assertIsNone(caution({}, report, rows))
        for ann in [
            dict(loftee=dict(call="LC")), dict(lof=dict(rescue_possible=True)),
            dict(lof=dict(alternative_functional_transcript=True)),
            dict(lof=dict(rna_confirmed=True)),
        ]:
            self.assertTrue(caution(ann, report, rows))
        rows["BP4"]["status"] = "applied"
        self.assertTrue(caution({}, report, rows))

    def test_donor(self):
        spec = dict(gene="RPE65")
        native = dict(splice_offset=2, hgvsc="NM_000329.3:c.1243+2T>A",
                      transcript_geometry=dict(splice_motif="GT"))
        self.assertTrue(splice_defect(spec, native, {}))
        gc = native | dict(hgvsc="NM_000329.3:c.1243+2T>C")
        self.assertFalse(splice_defect(spec, gc, {}))
        for ds, expected in [
            ([0, .9, 0, .1], False), ([0, 0, 0, .9], True), ([], False),
        ]:
            ann = dict(spliceai=.9, spliceai_deltas=ds)
            self.assertEqual(splice_defect(spec, native, ann), expected)


class Native(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def reports(self, key, context=None):
        with patch("socket.socket.connect", side_effect=AssertionError):
            data = self.engine.classify(Variant.parse(key), context or {})
        return data.get("disease_reports", [data])

    def test_offline(self):
        for key, gene, points in [
            ("17-80117015-G-A", "GAA", 8), ("17-80104587-A-G", "GAA", 4),
            ("12-121001169-C-T", "HNF1A", 1), ("20-44413795-C-T", "HNF4A", 8),
            ("17-44383652-G-A", "ITGA2B", 8), ("17-47287213-C-A", "ITGB3", 8),
            ("1-68441001-C-T", "RPE65", 8), ("1-68431469-A-T", "RPE65", 8),
        ]:
            hits = [r for r in self.reports(key) if pvs1(r)["points"]]
            self.assertEqual(len(hits), 1, key)
            self.assertEqual(hits[0]["context"]["gene"], gene)
            self.assertEqual(pvs1(hits[0])["points"], points)
            self.assertEqual(hits[0]["status"], "review_required")

    def test_scope_and_mixed_effect(self):
        ctx = dict(gene="GAA", disease="MONDO:0009290", inheritance="AR")
        for extra in [dict(inheritance="AD"), dict(mechanism="GOF")]:
            result, = self.reports("17-80117015-G-A", ctx | extra)
            self.assertFalse(pvs1(result)["points"])
        for r in self.reports("1-68449896-G-A"):
            self.assertFalse(pvs1(r)["points"])

    def test_audit(self):
        ctx = dict(gene="IDUA", disease="MONDO:0001586", inheritance="AR")
        report, = self.reports("4-1002117-C-T", ctx)
        call = resolve(report)
        self.assertIn("PVS1", call["panel_suspended"])
        ref = dict(key="a", met={"PVS1": "strong"})
        stats = loss_audit([ref], {"a": call})
        self.assertEqual(stats["stop_gained"]["suspended"], 1)
        self.assertEqual(stats["stop_gained"]["applied"], 0)
        self.assertIn("Non-sens", loss_table(stats))

    def test_vcf(self):
        stream = io.StringIO(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            "17\t80117015\t.\tG\tA\t.\tPASS\t.\tGT:DP:GQ\t0/1:60:50\n"
        )
        with closing(sqlite3.connect(":memory:")) as db:
            analyze(db, self.engine, stream, {})
            sql = "SELECT payload FROM candidates WHERE disease=?"
            row = unpack(db.execute(sql, ("MONDO:0009290",)).fetchone()[0])
        self.assertEqual(pvs1(row)["points"], 8)
        self.assertIn("564 nt", pvs1(row)["reason"])
        self.assertNotIn("PVS1", row["weights"])
