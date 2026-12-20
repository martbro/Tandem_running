"""Cross-check site absence, release boundaries and the SSD control arm."""

import io
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

from acmg_snv import panel_coverage as coverage
from acmg_snv.criteria import fill_records
from acmg_snv.exome import analyze
from acmg_snv.exome_gnomad import LATEST, release
from acmg_snv.exome_local import InstalledClassifier
from acmg_snv.exome_population import annotation
from acmg_snv.model import Variant
from acmg_snv.panel_frequency import assign, policies
from catalogue.benchmark.common import allele
from catalogue.benchmark.exomes import details, provider_for
from catalogue.benchmark.review import missed_case

KEY = "chr12:102877542:A:G"


def status(extract=False):
    shard = dict(sha256="test", extract=extract)
    return dict(release=release(LATEST), files={"12": shard})


def frequency(gene, count, **kwargs):
    obs = dict(
        key=KEY, group="nfe", group_ac=count, group_an=100000,
        faf_group="nfe", faf_an=100000, faf=None, source=release(LATEST),
    )
    spec = dict(policies()[gene], gene=gene, url="public")
    rows = fill_records({})
    assign(spec, obs | kwargs, rows, lambda *args: True)
    return {c: r["strength"] for c, r in rows.items() if r["strength"]}


class Sites(TestCase):
    def test_release(self):
        pop = SimpleNamespace(status=status())
        a = allele(KEY)
        evidence = coverage.panel_input(pop, a, None)
        expected = dict(population_source=release(LATEST))
        self.assertEqual(annotation(evidence), expected)
        self.assertIsNone(coverage.panel_input(pop, a, None, True))
        for info in (status(True), status() | dict(release=release("4.1")),
                     status() | dict(files={})):
            pop.status = info
            self.assertIsNone(coverage.panel_input(pop, a, None))

    def test_atlas(self):
        self.assertEqual(sum(map(len, coverage.atlas().values())), 26160)
        site = dict(key=KEY, no_pass=True)
        self.assertTrue(coverage.check("PAH", site)[0])
        self.assertFalse(coverage.check("VHL", site)[0])
        self.assertFalse(coverage.check("PAH", dict(key=KEY))[0])
        site["key"] = "chr12:102852926:G:A"
        self.assertFalse(coverage.check("PAH", site)[0])

    def test_thresholds(self):
        for an, dp, expected in [
            (1300000, .90, True), (1299999, .92, False), (1350000, .899, False),
        ]:
            table = {"PAH": {"chr12:102877542": [an, dp, False]}}
            with patch.object(coverage, "atlas", return_value=table):
                site = dict(key=KEY, no_pass=True)
                self.assertEqual(coverage.check("PAH", site)[0], expected)

    def test_groups(self):
        self.assertEqual(frequency("SERPINC1", 20), {})
        self.assertEqual(frequency("SERPINC1", 21), {"BS1": "strong"})
        self.assertEqual(frequency("KCNQ1", 400), {"BA1": "standalone"})
        self.assertEqual(frequency("KCNQ1", 1), {})
        self.assertEqual(frequency("RPE65", 100), {})
        self.assertEqual(frequency("RPE65", 100, faf=.0008), {"BS1": "strong"})
        self.assertEqual(
            frequency("VHL", 1, faf=1.56e-6), {"PM2": "supporting"}
        )

    def test_global(self):
        self.assertEqual(frequency("ABCA4", 163), {})
        self.assertEqual(frequency("ABCA4", 164), {"BS1": "supporting"})
        self.assertEqual(frequency("ABCA4", 1631), {"BS1": "strong"})
        self.assertEqual(frequency("ABCA4", 10, ac=50, an=500000), {})
        self.assertEqual(
            frequency("ABCA4", 10, ac=49, an=500000), {"PM2": "supporting"}
        )
        self.assertEqual(frequency("SCN1A", 1, ac=2, an=500000), {})
        self.assertEqual(frequency("SCN1A", 4), {})
        self.assertEqual(frequency("SCN1A", 5), {"BS1": "strong"})
        self.assertEqual(
            frequency("SCN1A", 1, ac=1, an=500000), {"PM2": "supporting"}
        )

    def test_observed(self):
        params = dict(key="chr14:95090493:C:A", ac=1, an=1000000)
        self.assertEqual(
            frequency("DICER1", 1, **params), {"PM2": "supporting"}
        )
        params["ac"] = 2
        self.assertEqual(frequency("DICER1", 1, **params), {})
        self.assertEqual(
            frequency("RUNX1", 1, key="chr21:34792173:C:T", faf=.000001), {}
        )


class Paths(TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.folder = Path(temp.name)
        cls.engine = InstalledClassifier(cls.folder)
        cls.addClassCleanup(cls.engine.close)
        cls.engine.installed.population.status = status()

    def test_single(self):
        with patch("acmg_snv.exome_population.Population.lookup") as find:
            find.return_value = None
            raw = self.engine.classify(Variant.parse(KEY), {})
        self.assertFalse(raw["local_index"]["matched"])
        hits = [
            r for sub in raw.get("disease_reports", [raw])
            for r in sub["criteria"]
            if r["code"] == "PM2" and r["status"] == "applied"
        ]
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["points"], 1)
        self.assertIn("1461608", hits[0]["reason"])

    def run_vcf(self, off):
        stream = io.StringIO(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            "12\t102877542\t.\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t0/1:60:50\n"
        )
        with (
            patch("acmg_snv.exome_population.inventory", return_value=status()),
            patch("acmg_snv.exome_population.Population.lookup",
                  return_value=None),
            closing(sqlite3.connect(":memory:")) as db,
            patch("socket.socket.connect", side_effect=AssertionError),
        ):
            stats = analyze(
                db, self.engine, stream, dict(directory=self.folder),
                provider=provider_for(off, False),
            )
            self.assertFalse(stats.get("gnomad_hits"))
            return details(db, self.folder, [KEY])[KEY]

    def test_control(self):
        actual = self.run_vcf(False)
        self.assertFalse(actual["selected"]["gnomad_pass"])
        self.assertIn("PM2", actual["selected"]["criteria"])
        self.assertNotIn("PM2", self.run_vcf(True)["selected"]["criteria"])
        row = dict(allele=KEY, gene="PAH", fond="HG004",
                   A="51", A_min="48", A_max="52")
        item = missed_case(row, {KEY: actual})
        self.assertEqual(item["reason"], "ex_aequo")
        self.assertEqual(item["bounds"], ["48", "52"])
        self.assertNotIn("call", item["selected"])
