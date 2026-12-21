"""Check GRCh38 coordinates, scopes, exclusions and held-out comparisons."""

import unittest
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.exome_comparison import compatible
from acmg_snv.exome_mechanism import panel_review, profiles
from acmg_snv.exome_score import signals
from acmg_snv.exome_shortlist import evidence
from acmg_snv.exome_specific import regional_strength, stop_strength
from acmg_snv.exome_windows import conserved
from acmg_snv.model import Variant
from catalogue.exome.build_windows import intervals
from catalogue.exome.validation import (
    NEW, NEW_SHA, TARGETS, checked, read_labels,
)


def criterion(report, code):
    return next(r for r in report["criteria"] if r["code"] == code)


def context(gene):
    p = next(p for p in profiles().values() if p["gene"] == gene)
    return {k: p[k] for k in ("gene", "inheritance", "disease")}


class Specific(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def report(self, gene, key, **extra):
        v = Variant.parse(key)
        ctx = context(gene)
        with patch("socket.socket.connect", side_effect=AssertionError):
            if not extra:
                return self.engine.classify(v, ctx)
            ann = self.engine.panel_mane.lookup(v)[0]
            return self.engine.classify(v, ctx, ann | extra)

    def test_scopes(self):
        self.assertEqual(len(profiles()), 25)
        for (gene, disease, mode, tx), profile in profiles().items():
            scope = self.engine.catalog.resolve(gene, disease, mode)
            guide, = [g for g in scope["guidance"] if g["exact"]]
            self.assertEqual(profile["sha256"], guide["detail_sha256"])
            self.assertEqual(profile["rule_set"], guide["rule_set"])
            self.assertEqual(profile["transcript"], tx)

    def test_loss(self):
        for gene, key in [
            ("PAH", "12-102877489-A-C"), ("IDUA", "4-1001518-G-T"),
            ("CTLA4", "2-203870650-T-A"), ("GUCY2D", "17-8014971-G-T"),
            ("KCNQ1", "11-2583458-T-A"),
        ]:
            report = self.report(gene, key)
            self.assertEqual(report["status"], "review_required")
            self.assertEqual(report["context"]["mechanism"], "LOF")
            self.assertEqual(criterion(report, "PVS1")["points"], 8, gene)

    def test_limits(self):
        for gene, pos, level in [
            ("CTLA4", 182, "very_strong"), ("CTLA4", 183, "strong"),
            ("CTLA4", 202, "moderate"), ("CTLA4", 224, None),
            ("KCNQ1", 581, "very_strong"), ("KCNQ1", 582, "moderate"),
            ("KCNQ1", 621, "supporting"), ("GUCY2D", 1069, "strong"),
        ]:
            self.assertEqual(stop_strength(gene, pos, 3 * pos, {}), level)
        self.assertIsNone(stop_strength("PAH", 429, 1285, {}))
        self.assertEqual(stop_strength("PAH", 429, 1286, {}), "strong")
        self.assertEqual(stop_strength("OTC", 345, 1033, {}), "strong")
        self.assertIsNone(stop_strength("OTC", 344, 1032, {}))

    def test_conflicts(self):
        key = "4-1001518-G-T"
        for extra in [
            dict(projection_conflict=True), dict(hgvsc="NM_000203.5:c.1A>T"),
            dict(spliceai=0.2), dict(lof={"rescue_possible": True}),
            dict(lof={"transcript_relevant": False}),
        ]:
            row = criterion(self.report("IDUA", key, **extra), "PVS1")
            self.assertIsNone(row["points"])
        ctx = context("IDUA") | dict(mechanism="GOF")
        r = self.engine.classify(Variant.parse(key), ctx)
        self.assertIsNone(criterion(r, "PVS1")["points"])
        self.assertEqual(r["context"]["mechanism"], "GOF")

    def test_expert_veto(self):
        row = criterion(self.report("IDUA", "4-1002117-C-T"), "PVS1")
        self.assertEqual(row["proposed_strength"], "very_strong")
        self.assertIn("discordant", row["reason"])
        self.assertIsNone(row["points"])
        self.assertIsNone(row["strength"])

    def test_blocked_triage(self):
        report = self.report("IDUA", "4-1002117-C-T")
        self.assertIn("discordant", panel_review([report])[0])
        self.assertNotIn("PVS1", signals(report, "inconnu", {}, []))

    def test_ras(self):
        for gene, key in [
            ("MRAS", "3-138373058-C-T"), ("RRAS2", "11-14295786-T-A"),
            ("PPP1CB", "2-28776973-A-T"),
        ]:
            report = self.report(gene, key)
            self.assertEqual(report["context"]["mechanism"], "GOF")
            self.assertIsNone(criterion(report, "PVS1")["points"])

    def test_pm1(self):
        for gene, key in [
            ("IDUA", "4-1001518-G-A"), ("GUCY2D", "17-8014929-T-A"),
            ("OTC", "X-38369847-A-C"),
        ]:
            self.assertEqual(criterion(self.report(gene, key), "PM1")["points"],
                             2, gene)
        row = criterion(self.report("KCNQ1", "11-2583441-G-A"), "PM1")
        self.assertIsNone(row["points"])
        self.assertIn("PM2", row["reason"])
        self.assertEqual(regional_strength("GUCY2D", "F", 883), "moderate")
        self.assertEqual(regional_strength("GUCY2D", "A", 874), "supporting")

    def test_pah(self):
        v = "12-102877491-A-C"
        for score, expected in [(None, None), (.932, None), (.9, 2)]:
            row = criterion(self.report("PAH", v, revel=score), "PM1")
            self.assertEqual(row["points"], expected)
        self.assertIsNone(regional_strength("PAH", "A", 61))

    def test_public_leads(self):
        for key, code in [("4-1001476-G-A", "PM5"), ("4-1002092-C-A", "PS1")]:
            row = criterion(self.report("IDUA", key), code)
            hits = row["comparator_candidates"]
            self.assertTrue(any(x.get("review_only") for x in hits))
            self.assertFalse(any(x["allele"] == Variant.parse(key).key
                                 for x in hits))
            self.assertIsNone(row["points"])

    def compare(self, key, comp, code, **changes):
        item = self.engine.panel_mane.lookup(Variant.parse(comp))[0]
        item.update(
            context("IDUA"), variant_id=comp, source="synthetic",
            classification="P", independently_curated=True,
            protein_splice_impact_excluded=True,
        )
        report = self.report(
            "IDUA", key, comparators=[item | changes],
            protein_splice_impact_excluded=True,
        )
        return criterion(report, code)["points"]

    def test_comparators(self):
        for key, other, code, points in [
            ("4-1001476-G-A", "4-1001477-G-T", "PM5", 2),
            ("4-1002092-C-A", "4-1002092-C-G", "PS1", 4),
        ]:
            args = (key, other, code)
            self.assertEqual(self.compare(*args), points)
            lp = self.compare(*args, classification="LP")
            self.assertEqual(lp, points // 2)
            for override in [
                dict(independently_curated=False), dict(inheritance="AD"),
                dict(protein_splice_impact_excluded=False), dict(spliceai=.2),
                dict(hgvsp="p.Arg56Gly"), dict(variant_id=key),
            ]:
                self.assertIsNone(self.compare(*args, **override))

    def test_specification(self):
        spec = dict(gene="GUCY2D", key="GN167@1.0")
        target = dict(spliceai=.05)
        other = dict(specification=spec["key"], spliceai=.01)
        self.assertTrue(compatible(spec, target, other, "PM5"))
        self.assertFalse(compatible(spec, {}, other, "PM5"))
        self.assertFalse(compatible(spec, target, {}, "PS1"))


class Replication(unittest.TestCase):
    def test_holdout(self):
        old = read_labels(TARGETS)
        new = read_labels(checked(NEW, NEW_SHA))
        self.assertEqual(len(new), 231)
        self.assertEqual(len({g for g, _, _ in old + new}), 531)
        self.assertEqual(len({v for _, a, b in old + new for v in (a, b)}),
                         1062)

    def test_windows(self):
        motif = "ACDEFGHIKLMNPQRST"
        self.assertEqual(list(intervals(motif, "AAA" + motif)), [[9, 9, 3]])
        self.assertFalse(list(intervals(motif, motif * 2)))
        self.assertFalse(list(intervals(motif, motif[:-1] + "A")))

    def test_no_default_weight(self):
        ann = dict(
            gene="BICD2", transcript="NM_001003800.2",
            consequence="missense_variant",
        )
        hit = conserved(ann, ("Y", 538, "C"), ("Q8TD16", "Y538C", .9953))
        self.assertIsNotNone(hit)
        row = dict(
            annotation=ann, context={}, observations=dict(alpha_window=hit),
            criteria=[], quality=[], priority=0, weights={}, disease="D",
            effect="missense_variant", gene="BICD2", allele="A", mode="AD",
        )
        self.assertIsNone(evidence(row))
        self.assertIsNotNone(evidence(row, window_test=True))
        ann["projection_conflict"] = True
        self.assertIsNone(conserved(ann, ("Y", 538, "C"),
                                    ("Q8TD16", "Y538C", .9953)))
