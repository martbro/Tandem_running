"""Functional evidence is specific to the assessed allele and disease mechanism."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from acmg_snv.engine import Classifier
from acmg_snv.functional import load_ps3
from acmg_snv.model import Variant
from acmg_snv.web import _classify


VARIANT = Variant.parse("chr1:123:A:G")
ANNOTATION = {"gene": "GENE_DEMO", "transcript": "NM_TEST.1",
              "consequence": "missense_variant"}
CONTEXT = {"gene": "GENE_DEMO", "disease": "MONDO:0000001",
           "mechanism": "LOF", "inheritance": "AD"}
HEADER = "variant\tstrength\treason\tgene\tdisease\tmechanism\n"
SPECIFIC = "chr1:123:A:G\tstrong\tEssai A\tgene_demo\tMONDO_0000001\tloss-of-function\n"
OTHER = "chr1:123:A:G\tsupporting\tEssai B\tgene_demo\tMONDO:0000002\tGOF\n"
LEGACY = "variant\tstrength\treason\nchr1:123:A:G\tstrong\tAncien essai\n"


def ps3(report):
    return next(row for row in report["criteria"] if row["code"] == "PS3")


class FunctionalScopeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def classify(self, *, context=CONTEXT, annotation=ANNOTATION, text=None):
        return self.engine.classify(VARIANT, context, annotation, ps3=load_ps3(text=text))

    def test_two_diseases_same_allele_and_normalized_duplicate(self):
        table = HEADER + SPECIFIC + OTHER
        scope_a = CONTEXT | {"disease": "http://purl.obolibrary.org/obo/MONDO_0000001"}
        scope_b = CONTEXT | {"disease": "MONDO:0000002", "mechanism": "gain of function"}
        self.assertEqual(ps3(self.classify(context=scope_a, text=table))["points"], 4)
        self.assertEqual(ps3(self.classify(context=scope_b, text=table))["points"], 1)
        duplicate = SPECIFIC.replace("loss-of-function", " LoF ").replace("MONDO_", "MONDO:")
        with self.assertRaisesRegex(ValueError, "même contexte"):
            load_ps3(text=table + duplicate)

    def test_each_scope_field_and_allele_is_required(self):
        cases = [
            ({"gene": "OTHER_GENE"}, ANNOTATION | {"gene": "OTHER_GENE"}),
            ({"mechanism": "GOF"}, ANNOTATION),
            ({"disease": "MONDO:0000002"}, ANNOTATION),
            ({"disease": ""}, ANNOTATION),
            ({"mechanism": ""}, ANNOTATION),
        ]
        for changed, annotation in cases:
            with self.subTest(changed=changed):
                row = ps3(self.classify(context=CONTEXT | changed, annotation=annotation,
                                        text=HEADER + SPECIFIC))
                self.assertEqual(row["status"], "not_applied")
                self.assertIsNone(row["points"])
                self.assertEqual(row["functional_observations"][0]["reason"], "Essai A")
        row = ps3(self.classify(text=HEADER + SPECIFIC.replace("123:A:G", "123:A:T")))
        self.assertNotEqual(row["status"], "applied")

    def test_unspecified_values_cannot_match_each_other(self):
        for context, line in [
            (CONTEXT | {"mechanism": "OTHER"}, SPECIFIC.replace("loss-of-function", "OTHER")),
            (CONTEXT | {"disease": "Unknown"}, SPECIFIC.replace("MONDO_0000001", "unknown")),
        ]:
            row = ps3(self.classify(context=context, text=HEADER + line))
            self.assertEqual(row["status"], "not_applied")

    def test_matched_literature_survives_unrelated_or_unscoped_lab_data(self):
        curated = {"validated": True, "gene": "GENE_DEMO", "disease": CONTEXT["disease"],
                   "mechanism": "LOF", "reason": "Article", "source": "Publication",
                   "evidence_id": "PMID-test", "strength": "moderate"}
        annotation = ANNOTATION | {"functional_ps3": curated}
        for text in (HEADER + OTHER, LEGACY):
            row = ps3(self.classify(text=text, annotation=annotation))
            self.assertEqual((row["origin"], row["points"]), ("curated", 2))
        for field in ("gene", "disease", "mechanism"):
            missing = {k: v for k, v in curated.items() if k != field}
            row = ps3(self.classify(annotation=ANNOTATION | {"functional_ps3": missing}))
            self.assertEqual(row["status"], "not_applied")
        with self.assertRaisesRegex(ValueError, "discordant"):
            self.classify(annotation=ANNOTATION | {"functional_ps3": curated | {
                "variant": "chr1:123:A:T"}})

    def test_legacy_web_input_retains_provenance_and_can_be_reviewed(self):
        payload = {"context": CONTEXT, "variant": VARIANT.key,
                   "annotation": json.dumps(ANNOTATION), "ps3": LEGACY, "ps3_name": "ancien.tsv"}
        withheld = ps3(_classify(self.engine, payload))
        self.assertIsNone(withheld["points"])
        self.assertEqual(withheld["functional_observations"][0]["source"], "ancien.tsv")
        decision = {"code": "PS3", "strength": "supporting", "reason": "Revue ciblée",
                    "source": "Dossier relu"}
        reviewed = ps3(_classify(self.engine, payload | {"overrides": [decision]}))
        self.assertEqual((reviewed["origin"], reviewed["points"]), ("manual", 1))
        self.assertEqual(reviewed["previous"]["status"], "not_applied")

    def test_configured_match_survives_upload_for_another_disease(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "essais.tsv"
            path.write_text(HEADER + SPECIFIC, encoding="utf-8")
            engine = Classifier(ps3=path)
            self.addCleanup(engine.close)
            row = ps3(engine.classify(VARIANT, CONTEXT, ANNOTATION,
                                      ps3=load_ps3(text=HEADER + OTHER)))
        self.assertEqual((row["points"], row["source"]), (4, "essais.tsv"))
