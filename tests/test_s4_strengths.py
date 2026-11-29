"""S4 exceptions to the usual moderate strengths of PM1 and PM4."""

import unittest

from acmg_snv.engine import Classifier
from acmg_snv.model import Variant


class S4StrengthTests(unittest.TestCase):
    variant = Variant.parse("chr1:123:A:G")
    context = {"inheritance": "AD", "disease": "Maladie simulée"}
    annotation = {"gene": "GENE_DEMO", "transcript": "NM_TEST.1"}
    truncation = {
        "last_exon": True, "truncation_causes_gof": True,
        "truncation_gof_established": True, "transcript_relevant": True,
        "source": "Étude du mécanisme", "evidence_id": "étude-1",
        "disease": "Maladie simulée",
    }

    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def criterion(self, code, consequence, fields=None, context=None, update=None):
        annotation = self.annotation | {"consequence": consequence} | (fields or {})
        report = self.engine.classify(
            self.variant, self.context | (context or {}), annotation,
            [update] if update else [],
        )
        return next(row for row in report["criteria"] if row["code"] == code)

    def test_pm1_strong_requires_reviewed_residue_and_protein_effect(self):
        update = {"code": "PM1", "strength": "strong", "reason": "Résidu invariant critique",
                  "source": "Étude structurale", "critical_residue": True}
        row = self.criterion("PM1", "missense_variant", update=update)
        self.assertEqual(row["points"], 4)
        self.assertIs(row["critical_residue"], True)
        for consequence, fields, changes in [
            ("missense_variant", {}, {"critical_residue": False}),
            ("missense_variant", {}, {"critical_residue": "true"}),
            ("missense_variant", {}, {"source": ""}),
            ("stop_gained", {}, {}),
            ("splice_donor_variant", {}, {}),
            ("missense_variant", {"spliceai": 0.2}, {}),
            ("missense_variant", {"splice_effect_predicted": True}, {}),
        ]:
            with self.subTest(consequence=consequence, fields=fields, changes=changes):
                with self.assertRaises(ValueError):
                    self.criterion("PM1", consequence, fields, update=update | changes)

    def test_last_exon_gof_truncation_supports_pm4_strength(self):
        context = {"mechanism": "GOF"}
        row = self.criterion("PM4", "stop_gained", {"lof": self.truncation}, context)
        self.assertEqual((row["points"], row["evidence_ids"]), (4, ["étude-1"]))
        moderate = self.truncation | {"truncation_gof_established": False}
        row = self.criterion("PM4", "stop_gained", {"lof": moderate}, context)
        self.assertEqual(row["points"], 2)

    def test_manual_pm4_strong_has_same_eligibility_as_automatic(self):
        update = {"code": "PM4", "strength": "strong", "reason": "Mécanisme confirmé",
                  "source": "Étude du mécanisme", "evidence_ids": ["étude-1"]}
        row = self.criterion("PM4", "stop_gained", {"lof": self.truncation},
                             {"mechanism": "GOF"}, update)
        self.assertEqual((row["points"], row["origin"]), (4, "manual"))
        for change, mechanism in [
            ({"last_exon": False}, "GOF"),
            ({"truncation_causes_gof": False}, "GOF"),
            ({"truncation_gof_established": False}, "GOF"),
            ({"transcript_relevant": False}, "GOF"), ({"source": ""}, "GOF"),
            ({"disease": ""}, "GOF"), ({"disease": "Autre maladie"}, "GOF"),
            ({}, "LOF"),
        ]:
            with self.subTest(change=change, mechanism=mechanism):
                fields = {"lof": self.truncation | change}
                row = self.criterion("PM4", "stop_gained", fields, {"mechanism": mechanism})
                self.assertNotEqual(row["strength"], "strong")
                with self.assertRaisesRegex(ValueError, "PM4"):
                    self.criterion("PM4", "stop_gained", fields, {"mechanism": mechanism}, update)

    def test_stop_loss_and_vcep_precedence(self):
        row = self.criterion("PM4", "stop_lost",
                             {"lof": self.truncation | {"stop_before_polya": True}})
        self.assertEqual(row["points"], 2)
        row = self.criterion("PM4", "stop_gained", {"gene": "MYH7", "lof": self.truncation},
                             {"mechanism": "GOF", "disease": "MONDO:0005045"})
        self.assertIsNone(row["strength"])
