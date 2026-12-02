"""Regression cases for the distributed offline data and allele-specific evidence."""

import csv
import json
import tempfile
from types import SimpleNamespace
import unittest
from pathlib import Path
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from acmg_snv.offline_evidence import build_clinvar, build_evidence
from acmg_snv.offline_sources import add_predictions, annotate_vep, population
from acmg_snv.transcript_geometry import geometry, nmd_geometry
from acmg_snv.web import _classify

ALLELE = "10-74314674-G-T"
SCOPE = {
    "gene": "ADK",
    "transcript": "NM_006721.4",
    "disease": "MONDO:0100255",
    "inheritance": "AR",
}
META = dict(
    SCOPE,
    assembly="GRCh38",
    framework="ACGS 2026",
    reviewed=True,
    version="simulation-1",
    source="Simulated fixture, not clinical evidence",
)
CARD = dict(
    META,
    kind="card",
    exon=4,
    consequence="stop_gained",
    evidence_id="card:1",
    lof={"transcript_relevant": True, "rescue_possible": False},
)
ASSAY = dict(
    META,
    kind="observation",
    evidence_id="assay:1",
    variant=ALLELE,
    mechanism="LOF",
    functional_ps3={"validated": True, "reason": "Essai simulé", "strength": "strong"},
)


def by_code(report, code):
    return next(row for row in report["criteria"] if row["code"] == code)


class VariantOnlyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def test_variant_only_browser_and_negative_strand_vcep(self):
        report = _classify(self.engine, {"variant": "chrX-18647303-C-A"})
        self.assertEqual(report["status"], "multiple_contexts")
        self.assertIsNone(report["classification"])
        self.assertTrue(report["reference_checked"])
        target = next(
            r
            for r in report["disease_reports"]
            if r["context"]["inheritance"] == "XL" and r["context"]["disease"] == "MONDO:0010725"
        )
        self.assertEqual(target["annotation"]["hgvsc"], "NM_000330.4:c.214G>T")
        self.assertEqual(by_code(target, "PVS1")["points"], 8)
        self.assertEqual(target["provisional_classification"], "VUS")
        self.assertEqual(target["status"], "review_required")
        for r in report["disease_reports"]:
            self.assertEqual(len(r["criteria"]), 28)
            if r is not target:
                self.assertIsNone(by_code(r, "PVS1")["strength"])

    def test_real_expert_assessment_is_scoped_and_not_copied(self):
        report = _classify(self.engine, {"variant": "22-19724087-C-T"})
        matched = [r for r in report["disease_reports"] if r.get("expert_observations")]
        self.assertEqual(len(matched), 1)
        self.assertEqual(matched[0]["context"]["inheritance"], "AR")
        self.assertTrue(any(row.get("published_assessments") for row in matched[0]["criteria"]))
        self.assertFalse(any(row["points"] for row in matched[0]["criteria"]))

    def test_missing_evidence_and_bad_reference(self):
        r = _classify(self.engine, {"variant": ALLELE})
        self.assertTrue(r["annotation"]["lof"]["predicted_nmd"])
        self.assertNotIn("rescue_possible", r["annotation"]["lof"])
        self.assertIsNone(r["score"])
        with self.assertRaisesRegex(ValueError, "incompatible"):
            _classify(self.engine, {"variant": "10-74314674-T-G"})
        r = _classify(self.engine, {"variant": "1-1-A-G"})
        self.assertFalse(r["reference_checked"])
        self.assertEqual(len(r["criteria"]), 28)

    def resources(self, root, records):
        src = root / "data.jsonl"
        src.write_text("\n".join(map(json.dumps, records)), encoding="utf-8")
        build_evidence(src, root / "e.sqlite")
        config = root / "tandem.json"
        config.write_text(
            json.dumps({"assembly": "GRCh38", "release": "test", "evidence_db": "e.sqlite"})
        )
        return config

    def run_local(self, rows, context=None, annotation=None):
        with tempfile.TemporaryDirectory() as d:
            config = self.resources(Path(d), rows)
            engine = Classifier(resources=config)
            try:
                return engine.classify(Variant.parse(ALLELE), context or {}, annotation)
            finally:
                engine.close()

    def test_exon_card_and_assay(self):
        r = self.run_local([CARD, ASSAY])
        self.assertEqual(by_code(r, "PVS1")["points"], 8)
        self.assertEqual(r["score"], 8)  # PS3 cannot duplicate the PVS1 observation here.
        self.assertIn("card:1", by_code(r, "PVS1")["evidence_ids"][0])
        self.assertEqual(r["status"], "review_required")
        self.assertEqual(self.run_local([CARD])["classification"], "VUS")
        self.assertNotEqual(by_code(r, "PS3")["status"], "applied")

    def test_card_does_not_transfer_to_another_exon_or_version(self):
        rows = [
            dict(CARD, exon=5),
            dict(CARD, transcript="NM_006721.3", evidence_id="old"),
            dict(ASSAY, disease="MONDO:0000001"),
        ]
        r = self.run_local(rows)
        self.assertNotIn("local_evidence", r)
        self.assertIsNone(r["score"])

    def test_conflicting_rescue_remains_unknown(self):
        r = self.run_local([CARD, dict(CARD, evidence_id="card:2", lof={"rescue_possible": True})])
        self.assertIsNone(r["score"])
        self.assertNotIn("rescue_possible", r["annotation"]["lof"])
        self.assertTrue(any("discordantes" in a for a in r["alerts"]))

    def test_comparator_same_residue_independent_assay_and_case(self):
        comparator = dict(
            META,
            kind="comparator",
            evidence_id="comp",
            variant="10-74314675-A-G",
            hgvsp="p.Ala68Gly",
            classification="P",
            independently_curated=True,
            protein_splice_impact_excluded=True,
        )
        denovo = {
            "case_id": "case1",
            "family_id": "fam1",
            "parents_tested": True,
            "denovo_established": True,
            "parental_relationships": "confirmed",
            "phenotype_fit": "specific",
            "reason": "simulation",
        }
        observed = dict(
            META,
            kind="observation",
            variant=ALLELE,
            evidence_id="study:1",
            family={"denovo": [denovo]},
            protein_splice_impact_excluded=True,
        )
        a = dict(
            gene="ADK",
            transcript=SCOPE["transcript"],
            consequence="missense_variant",
            hgvsp="p.Ala68Gly",
        )
        r = self.run_local([comparator, observed, ASSAY], SCOPE, a)
        for code in ("PS1", "PS2", "PS3"):
            self.assertEqual(by_code(r, code)["status"], "applied", code)
        self.assertNotIn("zygosity", r["context"])

    def test_bad_evidence_does_not_create_index(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            with self.assertRaisesRegex(ValueError, "lof.rescue_possible"):
                self.resources(root, [dict(CARD, lof={"rescue_possible": "false"})])
            self.assertFalse((root / "e.sqlite").exists())

    def test_clinvar_summary_is_a_lead(self):
        cols = [
            "Assembly",
            "Chromosome",
            "PositionVCF",
            "ReferenceAlleleVCF",
            "AlternateAlleleVCF",
            "Name",
            "GeneSymbol",
            "ClinicalSignificance",
            "ReviewStatus",
            "VariationID",
            "PhenotypeIDS",
            "LastEvaluated",
        ]
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            with (root / "summary.tsv").open("w") as out:
                writer = csv.writer(out, delimiter="\t")
                writer.writerow(cols)
                writer.writerow(
                    [
                        "GRCh38",
                        "10",
                        74314674,
                        "G",
                        "T",
                        "NM_006721.4(ADK):c.202G>T (p.Glu68Ter)",
                        "ADK",
                        "Pathogenic",
                        "test",
                        "1234",
                        "test",
                        "test",
                    ]
                )
            build_clinvar(root / "summary.tsv", root / "c.sqlite")
            cfg = root / "sources.json"
            cfg.write_text(
                json.dumps({"assembly": "GRCh38", "release": "test", "clinvar_db": "c.sqlite"})
            )
            engine = Classifier(resources=cfg)
            try:
                r = engine.classify(Variant.parse(ALLELE), {})
            finally:
                engine.close()
            self.assertEqual(r["clinvar_observations"][0]["VariationID"], "1234")
            self.assertIsNone(r["classification"])

    def test_nmd_boundaries_and_long_exons(self):
        self.assertEqual(nmd_geometry([300, 600, 900], 220, 0)["nmd_region"], "standard")
        self.assertEqual(nmd_geometry([300, 600, 900], 550, 0)["nmd_region"], "3prime_escape")
        self.assertEqual(nmd_geometry([300, 600, 900], 90, 0)["nmd_region"], "5prime_escape")
        self.assertFalse(nmd_geometry([410, 650, 850], 250, 0))
        self.assertFalse(nmd_geometry([300, 600, 900], 150, 0))

    def test_stop_loss_search_and_splice_hypothesis(self):
        record = {
            "strand": "+",
            "chrom": "1",
            "transcript": "NM_TEST.1",
            "exon": [(1, 12), (21, 26), (41, 58)],
            "CDS": [(1, 12, 0), (21, 26, 0), (41, 49, 0)],
            "complete_cds": True,
        }
        genome = "ATG" + "CAA" * 3 + "N" * 8 + "CAA" * 2 + "N" * 14 + "CAACAATAA" + "CCCTAGCCC"
        reference = SimpleNamespace(sequence=lambda chrom, a, b: genome[a - 1 : b])
        result = geometry(
            record, reference, Variant("1", 47, "T", "C"), {"consequence": "stop_lost"}
        )
        self.assertTrue(result["computed_lof"]["stop_before_polya"])
        splice = geometry(
            record,
            reference,
            Variant("1", 27, "G", "T"),
            {"consequence": "splice_donor_variant", "splice_offset": 1},
        )
        self.assertEqual(splice["exon_number"], 2)
        self.assertEqual(
            splice["exon_skip_prediction"],
            {"splice_out_of_frame": False, "protein_fraction_lost": 0.25},
        )
        self.assertNotIn("splice_out_of_frame", splice["computed_lof"])

    def test_covered_absence_needs_group_denominator(self):
        from acmg_snv.offline_sources import covered_absence

        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "an.vcf.gz"
            path.touch()
            Path(str(path) + ".tbi").touch()
            cfg = {
                "eligible": True,
                "group": "afr",
                "executable": "tabix",
                "version": "fixture",
                "coverage": {"file": str(path), "an": "AN_afr", "scope_review": "simulation"},
            }
            v = Variant.parse(ALLELE)
            line = "\t".join(("chr10", "74314674", ".", "G", ".", ".", "PASS", "AN_afr=60000"))
            with (
                patch("acmg_snv.offline_sources.indexed_contigs", return_value={"chr10"}),
                patch("acmg_snv.offline_sources.local_header", return_value=[]),
                patch("acmg_snv.offline_sources.run_local", return_value=line),
            ):
                self.assertEqual(covered_absence(v, cfg, Path("sites"))["population_ac"], 0)
                self.assertIsNone(covered_absence(v, dict(cfg, eligible=False), Path("sites")))

    def test_site_adapters_preserve_allele_and_reject_missing_counts(self):
        cfg = {
            "group": "afr",
            "ac": "AC_afr",
            "an": "AN_afr",
            "version": "fixture",
            "eligible": True,
        }
        v = Variant.parse(ALLELE)
        line = "chr10\t74314674\t.\tG\tT\t.\tPASS\tAC_afr=4;AN_afr=60000"

        def query(lines):
            return patch(
                "acmg_snv.offline_sources.query_site", return_value=(Path("fixture.gz"), lines, "")
            )

        with query([line]):
            result, _ = population(v, cfg)
            self.assertEqual((result["population_ac"], result["population_an"]), (4, 60000))
        with query([]):
            result, note = population(v, cfg)
            self.assertFalse(result)
            self.assertIn("absence", note)
        with query([line.replace("AC_afr=4;AN_afr=60000", "SpliceAI=T|ADK|0|0|0.1|0.9|0|0|3|5")]):
            rows = [{"gene": "ADK"}, {"gene": "OTHER"}]
            add_predictions(v, rows, [{"format": "spliceai", "version": "fixture"}])
            self.assertEqual(rows[0]["lof"]["spliceai_donor_loss"], 0.9)
            self.assertNotIn("spliceai", rows[1])

    def test_vep_uses_offline_cache(self):
        cfg = dict(executable="vep", version="115", cache="/local/cache")
        data = (
            '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|SYMBOL|Feature">\n'
            "10\t74314674\t.\tG\tT\t.\t.\tCSQ=T|stop_gained|ADK|ENST001.1"
        )
        with patch("acmg_snv.offline_sources.run_local", return_value=data) as runner:
            rows = annotate_vep(Variant.parse(ALLELE), cfg, "/local/fasta")
        self.assertEqual(rows[0]["transcript"], "ENST001.1")
        self.assertIn("--offline", runner.call_args.args[0])
        self.assertEqual(runner.call_args.args[0][0], "vep")
