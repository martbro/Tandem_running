"""Integration of gene cards with the normal, offline classification paths."""
import json
import unittest

from acmg_snv.engine import Classifier
from acmg_snv.gene_catalog import GeneCatalog
from acmg_snv.model import Variant
from acmg_snv.web import _classify

ALLELE = Variant.parse("chr10:123:A:G")
ADK = {"gene": "ADK", "transcript": "NM_006721.4", "consequence": "stop_gained"}
NMD = {"source": "essai simulé", "evidence_id": "simulation-1",
       "transcript_relevant": True, "rescue_possible": False,
       "nmd_region": "standard", "predicted_nmd": True}


class CatalogueIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def test_autofill_web_without_genetic_or_patient_evidence(self):
        r = _classify(self.engine, {"variant": ALLELE.key, "annotation": json.dumps(ADK)})
        expected = {"disease": "MONDO:0100255", "inheritance": "AR",
                    "mechanism": "LOF", "gene_disease_validity": "strong"}
        self.assertEqual(r["gene_catalog"]["applied"], expected)
        self.assertTrue(r["gene_catalog"]["references"])
        self.assertEqual(r["status"], "not_evaluable")
        self.assertNotIn("zygosity", r["context"])

    def test_allele_evidence_and_explicit_precedence(self):
        annotation = dict(ADK, lof=NMD)
        report = self.engine.classify(ALLELE, {}, annotation)
        self.assertEqual(report["score"], 8)
        self.assertEqual(report["classification"], "VUS")
        report = self.engine.classify(ALLELE, {"mechanism": "GOF"}, annotation)
        self.assertNotIn("mechanism", report["gene_catalog"]["applied"])
        self.assertIsNone(report["score"])

    def test_ambiguity_and_non_matching_context(self):
        other = dict(ADK, gene="KCNQ1", transcript="NM_000218.3")
        report = self.engine.classify(ALLELE, {}, other)
        self.assertEqual(report["status"], "needs_context")
        self.assertFalse(report["context"]["mechanism"])
        self.assertFalse(report["context"]["disease"])
        report = self.engine.classify(ALLELE, {"disease": "Affection différente"}, ADK)
        self.assertFalse(report["gene_catalog"]["applied"])

    def test_verified_alias_for_protein_assay(self):
        assay = {"gene":"ADK", "mechanism":"LOF", "disease":"MONDO:0100255",
                 "validated":True, "strength":"moderate", "reason":"Simulation",
                 "source":"Étude simulée", "evidence_id":"protein-assay-2"}
        context = {"disease": "OMIM:614300"}
        report = self.engine.classify(ALLELE, context, dict(ADK, functional_ps3=assay))
        self.assertEqual(report["context"]["disease"], context["disease"])
        self.assertEqual(report["score"], 2)
        other = dict(assay, disease="MONDO:0012313")
        report = self.engine.classify(ALLELE, context, dict(ADK, functional_ps3=other))
        self.assertIsNone(report["score"])

    def test_explicit_disease_with_only_a_vcep_scope(self):
        report = self.engine.classify(ALLELE, {"disease": "MONDO:0018947"},
                                      {"gene": "DNM2", "transcript": "NM_001005361.3",
                                       "consequence": "missense_variant"})
        self.assertEqual(report["gene_catalog"]["applied"],
                         {"inheritance": "AD", "vcep_specification": "GN148@1.0"})
        self.assertTrue(report["vcep"]["requires_review"])
        self.assertEqual(report["status"], "review_required")

    def test_definitive_grade_in_segregation_and_manual_precedence(self):
        annotation = {"gene": "A4GALT", "consequence": "missense_variant"}
        context = {"disease": "MONDO:0100587", "gene_disease_validity": "definitive",
                   "segregation_evidence": {"cosegregation": True}}
        report = self.engine.classify(ALLELE, context, annotation)
        self.assertTrue(report["context"]["segregation_evidence"]["definitive_gene_disease"])
        self.assertEqual(report["status"], "needs_context")  # Missing variant transcript.
        context["segregation_evidence"]["definitive_gene_disease"] = False
        report = self.engine.classify(ALLELE, context, annotation)
        self.assertFalse(report["context"]["segregation_evidence"]["definitive_gene_disease"])

    def test_restricted_mechanism_and_contested_association(self):
        restricted = self.engine.classify(ALLELE, {"disease": "G2P:G2P03501"},
                                          {"gene": "CNOT9", "consequence": "stop_gained"})
        self.assertFalse(restricted["context"]["mechanism"])
        self.assertEqual(restricted["gene_catalog"]["suggested"]["mechanism"], "LOF")
        contested = self.engine.classify(ALLELE, {"disease": "MONDO:0018997"},
                                         {"gene": "A2ML1", "consequence": "stop_gained"})
        self.assertEqual(contested["gene_catalog"]["status"], "review")
        self.assertFalse(contested["gene_catalog"]["applied"])

    def test_no_catalogue_leaves_context_unchanged(self):
        import tempfile
        with tempfile.TemporaryDirectory() as path:
            values, audit = GeneCatalog(path).prefill({"inheritance":"AD"}, "ADK")
        self.assertEqual(values, {"inheritance":"AD"})
        self.assertEqual(audit["status"], "unavailable")
