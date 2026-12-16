"""Review limits, scoped ClinGen thresholds and masked benchmark provenance."""

import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from acmg_snv.ann_vcf import _to_annotation, merge_predictions
from acmg_snv.engine import Classifier
from acmg_snv.exome_panel import splice_guard
from acmg_snv.exome_score import prediction, tie_break
from acmg_snv.exome_shortlist import evidence, measurements, select, support
from acmg_snv.exome_web import visible
from acmg_snv.model import Variant
from catalogue.exome.compare_missense import measure
from catalogue.exome.validation import (
    SHA, TARGETS, checked, download, resources,
)


def item(**kwargs):
    row = dict(
        allele="chr2:30:T:C", gene="G", disease="MONDO:1234567", mode="AD",
        effect="missense_variant", quality=[], priority=0, weights={},
        annotation={}, context={}, observations={}, criteria=[],
    )
    return row | kwargs


def main_row(allele, partner="", n=1):
    return dict(
        category="primary", rank=n, allele=allele, partner=partner,
        gene="G", priority=1, score=None, tie=0, disease="D", mode="AR",
    )


class Supplement(unittest.TestCase):
    def test_ineligible(self):
        for changes in [
            dict(quality=["DP faible"]), dict(weights={"fréquent": -4}),
            dict(annotation={"projection_conflict": True}), dict(priority=-1),
            dict(effect="synonymous_variant"), dict(weights={"FAF_AR": -0.5}),
            dict(criteria=[dict(code="BS3", status="applied")]),
        ]:
            row = item(observations={"alpha": 0.99}, **changes)
            self.assertIsNone(evidence(row))

    def test_assay_and_region(self):
        self.assertIsNone(evidence(item()))
        assay = dict(code="PS3", status="applied")
        self.assertIn("PS3 retenu", evidence(item(criteria=[assay]))[1])
        self.assertEqual(support(0.35, None, "UniProt"), 1)
        self.assertEqual(support(0.35, None, ""), 0)
        self.assertEqual(support(0.9, 0.1, "RMC"), 0)
        self.assertEqual(support(0.1, 0.9, ""), 0)
        self.assertEqual(support(0.564, None, ""), 2)
        self.assertEqual(support(0.792, None, ""), 3)
        self.assertEqual(support(None, 0.644, ""), 2)
        self.assertEqual(support(None, 0.773, ""), 3)
        self.assertEqual(support(0.98, 0.98, ""), 3)

    def test_measurements(self):
        row = item(
            annotation=dict(revel=0.99, alphamissense=0),
            context=dict(mechanism="GOF"), observations=dict(alpha=0.98),
        )
        self.assertEqual(measurements(row), (0, None))
        row["annotation"] = dict(alphamissense_applicable=False)
        self.assertEqual(measurements(row), (None, None))

    def test_alpha_precedence(self):
        ann = dict(consequence="missense_variant", alphamissense=0)
        data = {"alpha": 0.99}
        hints = {}
        prediction(ann, data, {"missense_variant"}, set(), hints)
        self.assertEqual(hints, {})
        self.assertEqual(tie_break(ann, False, data), 2)
        ann.update(alphamissense_applicable=False)
        self.assertEqual(tie_break(ann, False, data), 2.5)
        ann.pop("alphamissense_applicable")
        ann.pop("alphamissense")
        self.assertEqual(tie_break(ann, False, {"alpha": 0}), 2)

    def test_budget(self):
        rows = [main_row("a", "b")]
        pool = [(i, {"allele": key}) for i, key in enumerate("abccdefghijklmn")]
        result = select(pool, rows)
        self.assertEqual([x["allele"] for x in result], list("cdefghijkl"))
        self.assertEqual(result[-1]["rank"], 10)
        self.assertNotIn("rank", pool[-1][1])
        self.assertFalse(visible({"category": "missense"}, "all"))
        self.assertTrue(visible({"category": "missense"}, "missense"))

    def test_equal_budgets(self):
        rows = [main_row(str(i).zfill(3)) for i in range(70)]
        pool = [(0, dict(allele="069", gene="G", partner=""))]
        self.assertTrue(measure(rows, pool, "069", "G")["gained"])
        self.assertTrue(measure(rows, pool, "055", "G")["lost"])
        self.assertFalse(measure(rows, pool, "069", "OTHER")["gained"])

    def test_controls(self):
        labels = json.loads(checked(TARGETS, SHA).read_text())
        self.assertEqual(len(labels), 300)
        self.assertEqual(len({gene for gene, *_ in labels}), 300)
        self.assertEqual(len({k for _, a, b in labels for k in (a, b)}), 600)
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                resources(Path(tmp), False)


class Setup(unittest.TestCase):
    def test_setup_cached(self):
        content = b"giab"
        digest = hashlib.sha256(content).hexdigest()
        sources = {"HG004": dict(url="test", sha256=digest)}
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch("catalogue.exome.validation.sources", return_value=sources),
            patch("urllib.request.urlopen") as fetch,
            patch("builtins.print"),
        ):
            args = SimpleNamespace(directory=tmp)
            fetch.return_value = io.BytesIO(content)
            download(args)
            download(args)
            fetch.assert_called_once()
            path = Path(tmp) / "giab" / "HG004.vcf.gz"
            path.write_bytes(b"corrupt")
            with self.assertRaises(ValueError):
                download(args)
            self.assertEqual(path.read_bytes(), b"corrupt")

    def test_refuse_partial(self):
        state = dict(
            release="gnomAD exomes v4.1.1 GRCh38", missing=[],
            files={"1": {"extract": True}},
        )
        with patch("catalogue.exome.validation.inventory", return_value=state):
            for flag in (True, False):
                with self.assertRaises(ValueError):
                    resources(Path("."), flag)


class Panels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def rows(self, gene, **kw):
        scope, = self.engine.catalog.for_gene(gene)
        ctx = dict(disease=scope["disease"], inheritance=scope["inheritance"])
        ann = dict(
            gene=gene, transcript="NM_TEST.1", mane="MANE Select",
            consequence="missense_variant", source="synthetic",
        )
        with patch("socket.socket.connect", side_effect=AssertionError):
            result = self.engine.classify(Variant("1", 123, "A", "G"),
                                          ctx, ann | kw)
        self.assertEqual(result["status"], "review_required")
        return {r["code"]: r for r in result["criteria"]}

    def test_scopes(self):
        genes = set()
        for policy in self.engine.missense_specs.values():
            if "predictors" not in policy:
                continue
            gene = policy["scope"]["gene"]
            genes.add(gene)
            rows = self.rows(gene, revel=.95, alphamissense=.98, cadd_phred=30)
            pp3 = rows["PP3"]
            self.assertEqual(pp3["status"], "applied", gene)
            self.assertIn(policy["url"], pp3["source"])
            self.assertIsNone(rows["BP4"]["points"])
        self.assertEqual(len(genes), 21)

    def test_voting(self):
        for gene in ["CTLA4", "PIK3CD", "PIK3R1", "BMPR2"]:
            self.assertIsNone(self.rows(gene, revel=.99)["PP3"]["points"])
        row = self.rows("BMPR2", alphamissense=.792, cadd_phred=25.3)
        self.assertEqual(row["PP3"]["points"], 1)
        self.assertEqual(len(row["PP3"]["evidence_ids"]), 2)
        r = self.rows("PIK3R1", revel=.8, cadd_phred=25.9)
        self.assertIsNone(r["PP3"]["points"])
        r = self.rows("BMPR2", revel=.29, cadd_phred=22.7, spliceai=.1)
        self.assertEqual(r["BP4"]["points"], -1)
        r = self.rows("BMPR2", revel=.29, cadd_phred=22.7)
        self.assertIsNone(r["BP4"]["points"])

    def test_edges(self):
        for gene, score, points in [
            ("MYOC", .932, 4), ("MYOC", .931, 2), ("MYOC", .7721, None),
            ("ACADVL", .75, None), ("DICER1", .75, 1),
            ("GATM", .773, 1), ("IDUA", .774, 2), ("ABCA4", .773, 2),
            ("HBB", .8, None), ("RUNX1", .88, 1),
        ]:
            self.assertEqual(self.rows(gene, revel=score)["PP3"]["points"],
                             points, gene)
        for score, points in [(.016, -4), (.017, -2), (.184, -1), (.291, None)]:
            row = self.rows("MYOC", revel=score, spliceai=.01)
            self.assertEqual(row["BP4"]["points"], points)
        row = self.rows("RUNX1", revel=.499, spliceai=.2)
        self.assertEqual(row["BP4"]["points"], -1)
        self.assertEqual(self.rows("RUNX1", spliceai=.38)["PP3"]["points"], 1)

    def test_guardrails(self):
        for kw in [
            dict(revel_applicable=False), dict(projection_conflict=True),
            dict(lof={"rna_confirmed": True}),
        ]:
            r = self.rows("MYOC", revel=.95, **kw)
            self.assertIsNone(r["PP3"]["points"])
        policy = self.engine.missense_specs["GN019@2.1"]
        with patch.dict(policy, sha256="changed"):
            self.assertIsNone(self.rows("MYOC", revel=.95)["PP3"]["points"])

    def test_prediction_sources(self):
        partial = _to_annotation(dict(CADD_PHRED="0", SpliceAI_DS_DL="0.05"))
        target = {}
        merge_predictions(target, partial, "local.vcf")
        self.assertEqual(target["cadd_phred"], 0)
        self.assertFalse(splice_guard(target, "MYOC"))
        full = {f"SpliceAI_DS_{k}": "0.01" for k in ("AG", "AL", "DG", "DL")}
        row = _to_annotation(dict(full, CADD_PHRED="25.3"))
        merge_predictions(target, row, "another.vcf")
        self.assertEqual(target["cadd_phred"], 0)
        self.assertFalse(splice_guard(target, "MYOC"))
        merge_predictions(target, row)
        self.assertEqual(target["cadd_phred"], 25.3)
        self.assertTrue(splice_guard(target, "MYOC"))

    def test_vep(self):
        row = _to_annotation(dict(CADD_PHRED="25.3", SpliceAI_DS_DL="0.05"))
        self.assertEqual(row["cadd_phred"], 25.3)
        self.assertFalse(splice_guard(row, "RUNX1"))
        with self.assertRaises(ValueError):
            _to_annotation(dict(CADD_PHRED="nan"))
