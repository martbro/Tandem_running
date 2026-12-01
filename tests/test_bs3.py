"""S4 exclusions for benign protein-assay evidence in the generic framework."""

import unittest

from acmg_snv.ann_mane import _transcript_effect
from acmg_snv.annotations import parse_annotation
from acmg_snv.criteria import fill_records
from acmg_snv.engine import Classifier, combination_alerts
from acmg_snv.model import Variant


VARIANT = Variant.parse("chr1:123:A:G")
ANNOTATION = {
    "gene": "GENE_DEMO", "transcript": "NM_TEST.1",
    "consequence": "missense_variant",
}
CONTEXT = {
    "inheritance": "AD", "disease": "Maladie simulée", "reviewed": True,
    "zygosity": "heterozygous",
    "conflict_resolution": "Revue des observations simulées.",
}
PROTEIN_ASSAY = {
    "code": "BS3", "strength": "strong", "reason": "Essai protéique simulé",
    "source": "laboratoire", "evidence_ids": ["essai"],
}
CONTROLS = {
    "code": "BS2", "strength": "strong", "reason": "Témoins simulés",
    "source": "cohorte", "evidence_ids": ["témoins"],
}


class Bs3Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def check(self, **fields):
        report = self.engine.classify(
            VARIANT, CONTEXT, ANNOTATION | fields, [CONTROLS, PROTEIN_ASSAY]
        )
        bs3 = next(item for item in report["criteria"] if item["code"] == "BS3")
        return report, bs3

    def test_review_cannot_reinstate_ineligible_assay(self):
        for data in (
            {"spliceai": 0.2}, {"spliceai": 0.8},
            {"splice_effect_predicted": True}, {"exon_boundary_3bp": True},
            {"consequence": "splice_region_variant&missense_variant"},
        ):
            with self.subTest(data=data):
                report, bs3 = self.check(**data)
                self.assertEqual(report["status"], "review_required")
                self.assertIsNone(report["classification"])
                self.assertEqual(bs3["status"], "not_applicable")
                self.assertIsNone(bs3["points"])
                self.assertIn("BS3 exclu", bs3["reason"])
                self.assertIn("essai", bs3["evidence_ids"])

    def test_no_exclusion_for_inapplicable_score_or_intronic_region_alone(self):
        for data in (
            {"spliceai": 0.199}, {"spliceai": 0.8, "spliceai_applicable": False},
            {"consequence": "splice_region_variant"},
        ):
            with self.subTest(data=data):
                report, bs3 = self.check(**data)
                self.assertEqual(report["status"], "approved")
                self.assertEqual(bs3["points"], -4)

    def test_tsv_flags_are_parsed(self):
        content = ("chrom\tpos\tref\talt\texon_boundary_3bp\tsplice_effect_predicted\n"
                   "1\t123\tA\tG\tfalse\ttrue")
        annotation = parse_annotation(content, VARIANT)[0]
        self.assertIs(annotation["exon_boundary_3bp"], False)
        self.assertIs(annotation["splice_effect_predicted"], True)

    def test_mane_marks_exactly_three_exonic_bases_on_each_side(self):
        record = {
            "gene": "GENE_DEMO", "transcript": "NM_TEST.1", "mane": "Select",
            "release": "test", "strand": "+", "exon": [(100, 120), (140, 160)],
            "CDS": [(100, 120, 0), (140, 160, 0)], "complete_cds": False,
        }
        for pos, expected in [
            (102, True), (103, False), (117, False), (118, True),
            (121, False), (139, False), (142, True), (143, False), (160, True),
        ]:
            with self.subTest(pos=pos):
                result = _transcript_effect(None, record, Variant("1", pos, "A", "G"))
                self.assertIs(result["exon_boundary_3bp"], expected)

    def test_vcep_keeps_its_own_eligibility_rules(self):
        rows = fill_records({"BS3": {"status": "applied", "strength": "strong"}})
        alerts = combination_alerts(rows, {"spliceai": 0.8}, generic=False)
        self.assertEqual(alerts, [])
        self.assertEqual(rows["BS3"]["points"], -4)
