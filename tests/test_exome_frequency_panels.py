"""Regression tests for disease, release and population boundaries."""

import io
import sqlite3
import ssl
from contextlib import closing
import urllib.error
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from acmg_snv import panel_frequency as rules
from acmg_snv.criteria import assign_points, fill_records
from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_gnomad import LATEST, release
from acmg_snv.exome_rank import unpack
from acmg_snv.exome_population import annotation
from acmg_snv.exome_setup import download
from acmg_snv.model import Variant
from acmg_snv.vcep import Catalog, vcep_level
from catalogue.benchmark.panel_audit import compare
from catalogue.benchmark.tandem import resolve

KEY = "chr12:102852926:G:A"


def site(ac=1, **options):
    observation = dict(
        key=KEY, group="nfe", group_ac=ac, group_an=100_000,
        faf_group="afr", faf_an=20_000, faf=None,
        source=release(LATEST), extract=False, hom=0,
    )
    return observation | options


def policy(gene):
    return dict(rules.policies()[gene], gene=gene, url="public")


def decision(gene, obs):
    rows = fill_records({})
    rules.assign(policy(gene), obs, rows, lambda *a: True)
    assign_points(rows)
    return {
        k: r["strength"] for k, r in rows.items() if r["status"] == "applied"
    }


class Limits(TestCase):
    def test_scopes(self):
        catalog = Catalog()
        for gene, spec in rules.policies().items():
            res = catalog.resolve(gene, spec["disease"], spec["mode"])
            report = dict(
                vcep=res, reference_checked=True,
                context=dict(gene=gene, inheritance=spec["mode"]),
            )
            self.assertTrue(rules.match(report, dict(gene=gene)), gene)
            for code, test in spec["tests"].items():
                self.assertTrue(vcep_level(res, code, test[-1]), gene)
            guide = res["guidance"][0]
            guide["detail_sha256"] = "changed"
            self.assertIsNone(rules.match(report, dict(gene=gene)))

    def test_af(self):
        self.assertEqual(decision("PAH", site(19)), {"PM2": "supporting"})
        self.assertEqual(decision("PAH", site(20)), {})
        self.assertEqual(decision("PAH", site(200)), {"BS1": "strong"})
        self.assertEqual(decision("PAH", site(1500)), {"BA1": "standalone"})
        self.assertEqual(decision("GAA", site(1000)), {"BS1": "strong"})
        self.assertEqual(decision("GAA", site(99)), {"PM2": "moderate"})
        self.assertEqual(decision("MYOC", site(10)), {"PM2": "supporting"})

    def test_runx1(self):
        self.assertEqual(decision("RUNX1", site(4, group_an=2000)), {})
        self.assertEqual(decision("RUNX1", site(5, group_an=1999)), {})
        self.assertEqual(
            decision("RUNX1", site(5, group_an=2000)), {"BA1": "standalone"}
        )
        self.assertEqual(decision("RUNX1", site(1, faf=0.000001)), {})
        self.assertEqual(decision("RUNX1", site(15)), {"BS1": "strong"})

    def test_faf(self):
        self.assertEqual(decision("HNF1A", site(1000)), {})
        self.assertEqual(decision("HNF4A", site(3, faf=0.00001)), {})
        rare = site(1, faf=0.000003)
        self.assertEqual(decision("HNF1A", rare), {"PM2": "supporting"})
        self.assertEqual(decision("HNF1A", rare | dict(faf_group="fin")), {})
        self.assertEqual(
            decision("IDUA", site(650, faf=0.005)), {"BS1": "strong"}
        )
        gck = decision("GCK", site(6, faf=0.00004))
        self.assertEqual(gck, {"BS1": "strong"})

    def test_incomplete(self):
        for obs in [
            site(0), site(6000, group_an=5000), site(group="asj"),
            site(group_an=2000), site(group_an=None), site(group_ac=True),
        ]:
            self.assertEqual(decision("ACADVL", obs), {})

    def test_predictors(self):
        for score, strength in [
            (0.644, "supporting"), (0.74, None),
            (0.773, "moderate"), (0.932, "strong"),
        ]:
            rows = fill_records({})
            ann = dict(key=KEY, gene="PAH", consequence="missense_variant")
            rules.prediction(
                policy("PAH"), ann | dict(revel=score), rows, lambda *a: True
            )
            self.assertEqual(rows["PP3"]["strength"], strength)

    def test_bp4(self):
        ann = dict(key=KEY, gene="PAH", consequence="missense_variant")
        for score, expected in [(None, None), (0.1, None), (.09, "supporting")]:
            rows = fill_records({})
            data = ann | dict(revel=0.20, spliceai=score)
            rules.prediction(policy("PAH"), data, rows, lambda *a: True)
            self.assertEqual(rows["BP4"]["strength"], expected)

    def test_tls(self):
        err = urllib.error.URLError(ssl.SSLCertVerificationError("AKI"))
        with patch("urllib.request.urlopen", side_effect=err):
            with self.assertRaisesRegex(ValueError, "clinvar.vcf.gz"):
                download("https://example.org", Path("clinvar.vcf.gz"), 0)


class Clinical(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)

    def classify(self, obs, hidden=False):
        with patch("socket.socket.connect", side_effect=AssertionError):
            return self.engine.classify(
                Variant.parse(KEY), {}, local_site=obs,
                local_population={} if hidden else annotation(obs),
            )

    def test_exome(self):
        vcf = io.StringIO(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            "12\t102852926\t.\tG\tA\t.\tPASS\t.\tGT:DP:GQ\t0/1:60:50\n"
        )
        with (
            patch("acmg_snv.exome_population.Population.lookup",
                  return_value=site()),
            closing(sqlite3.connect(":memory:")) as db,
        ):
            analyze(db, self.engine, vcf, {})
            sql = "SELECT payload FROM candidates WHERE disease=?"
            hit = db.execute(sql, ("MONDO:0009861",)).fetchone()
            rows = unpack(hit[0])["criteria"]
        pm2 = next(r for r in rows if r["code"] == "PM2")
        self.assertEqual(pm2["points"], 1)

    def test_isolation(self):
        for obs, hidden in [
            (site(), True), (site(extract=True), False),
            (site(source=release("4.1")), False),
            (site(key="chr12:1:T:A"), False), (None, False),
        ]:
            result = self.classify(obs, hidden)
            for rep in result["disease_reports"]:
                self.assertFalse(any(
                    r["status"] == "applied" and r["code"] == "PM2"
                    for r in rep["criteria"]
                ))

    def test_exact_context(self):
        result = self.classify(site())
        seen = []
        for rep in result["disease_reports"]:
            for row in rep["criteria"]:
                if row["code"] == "PM2" and row["status"] == "applied":
                    seen.append(rep["context"]["disease"])
                    self.assertEqual(row["points"], 1)
                    self.assertTrue(row["strength_review"])
                    self.assertIn("GN006", row["source"])
                    self.assertEqual(rep["status"], "review_required")
        self.assertEqual(seen, ["MONDO:0009861"])

    def test_suspension_visible_in_benchmark(self):
        call = resolve(self.classify(site(2000)))
        ref = dict(
            gene="PAH", disease="mondo:0009861", mode="AR",
            key=KEY, truth="LP", met={"PM2": "moderate"}, negative=["BA1"],
        )
        result = compare([ref], dict(calls={KEY: call}))["all"]
        self.assertFalse(result["retained"]["BA1"].get("applied"))
        raw = result["before_panel_guard"]["BA1"]
        self.assertEqual(raw["against_negative"], 1)
        wrong = compare([ref | dict(mode="AD")], dict(calls={KEY: call}))
        self.assertEqual(wrong["all"]["scoped_with_provisional"]["NA"], 1)
