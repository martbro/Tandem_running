"""R12 patient and cDNA reference information at the report approval step."""

import unittest

from acmg_snv.engine import Classifier
from acmg_snv.model import Variant


class ReportReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.classifier = Classifier()
        cls.addClassCleanup(cls.classifier.close)

    def classify(self, annotation=None, **context):
        return self.classifier.classify(
            Variant.parse("chr1:123:A:G"),
            {"inheritance": "AD", "disease": "Maladie simulée",
             "reviewed": True} | context,
            {"gene": "GENE_DEMO", "transcript": "NM_000001",
             "consequence": "missense_variant", "revel": 0.8} | (annotation or {}),
        )

    def test_incomplete_approval_preserves_provisional_result(self):
        expected = self.classify(reviewed=False)
        self.assertEqual(expected["status"], "provisional")
        for zygosity in (None, "unknown"):
            with self.subTest(zygosity=zygosity):
                report = self.classify(zygosity=zygosity)
                self.assertEqual(report["status"], "provisional")
                self.assertEqual(report["score"], expected["score"])
                self.assertEqual(report["classification"], expected["classification"])
                self.assertIn("zygosité", " ".join(report["alerts"]))

    def test_approved_with_recognised_zygosity_without_cdna(self):
        for zygosity in ("heterozygous", "homozygous", "hemizygous", "mosaic"):
            with self.subTest(zygosity=zygosity):
                report = self.classify(zygosity=zygosity)
                self.assertEqual(report["status"], "approved")
                self.assertEqual(report["context"]["zygosity"], zygosity)

    def test_unversioned_cdna_blocks_approval(self):
        report = self.classify({"hgvsc": "c.4A>G"}, zygosity="heterozygous")
        self.assertEqual(report["status"], "provisional")
        self.assertIn("version", " ".join(report["alerts"]))

    def test_matching_version_in_annotation_hgvs_or_request(self):
        for annotation, context in [
            ({"hgvsc": "c.4A>G", "transcript": "NM_000001.2"}, {}),
            ({"hgvsc": "NM_000001.2:c.4A>G"}, {}),
            ({"hgvsc": "c.4A>G"}, {"transcript": "NM_000001.2"}),
        ]:
            with self.subTest(annotation=annotation, context=context):
                report = self.classify(annotation, zygosity="heterozygous", **context)
                self.assertEqual(report["status"], "approved")
                self.assertEqual(report["context"]["transcript"], "NM_000001.2")

    def test_contradictory_accession_or_version_blocks_approval(self):
        for accession in ("NM_000001.3", "NM_000002.2", "ENST000100.1"):
            with self.subTest(accession=accession):
                report = self.classify(
                    {"transcript": "NM_000001.2", "hgvsc": accession + ":c.4A>G"},
                    zygosity="heterozygous",
                )
                self.assertEqual(report["status"], "provisional")
                self.assertEqual(report["context"]["transcript"], "NM_000001.2")
                self.assertIn("même transcrit", " ".join(report["alerts"]))

    def test_missing_disease_still_prevents_approval(self):
        report = self.classify(zygosity="heterozygous", disease="")
        self.assertEqual(report["status"], "provisional")
        self.assertIn("maladie", " ".join(report["alerts"]))
