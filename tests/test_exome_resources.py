"""Public-coordinate synthetic cases, no network or private observations."""

import gzip
import io
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_input import Allele
from acmg_snv.exome_lof import junction, review, truncation
from acmg_snv.exome_population import Population, annotation, install, manifest
from acmg_snv.exome_rank import ranked_cases, summary
from acmg_snv.exome_splice import apply, lookup, scores
from acmg_snv.exome_splice import install as install_splice
from catalogue.exome.replay import choose, position

SITE = Allele("13", 20189481, "A", "G")
HEADER = "##fileformat=VCFv4.2\n##reference=GRCh38\n"
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
ROW = "chr13\t20189481\t.\tA\tG\t.\tPASS\t"
SPLICE = "SpliceAI=G|GJB2|0.9|0|0|0.01|5|1|0|2"
INFO = (
    "AC=2;AN=80000;grpmax=afr;AC_grpmax=1;AN_grpmax=11000;"
    "fafmax_faf95_max_gen_anc=nfe;fafmax_faf95_max=0.00001;AN_nfe=35000"
)


def write(path, info=INFO, build="gnomAD_GRCh38"):
    with gzip.open(path, "wt") as out:
        out.write(HEADER)
        out.write(f"##contig=<ID=chr13,length=114364328,assembly={build}>\n")
        for key in [
            "AC",
            "AN",
            "AC_grpmax",
            "AN_grpmax",
            "grpmax",
            "fafmax_faf95_max",
        ]:
            out.write("##INFO=<ID=" + key + ",Number=1>\n")
        out.write(COLS + "\n" + ROW + info + "\n")
        out.write(
            ROW.replace("PASS", "AC0").replace("A\tG", "A\tT") + info + "\n"
        )
        out.write(ROW.replace("A\tG", "A\tAG") + info + "\n")


class Resources(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "gnomad.exomes.v4.1.sites.chr13.vcf.bgz"
        write(self.path)

    def test_hash_and_extract(self):
        self.assertEqual(len(manifest()), 24)
        with self.assertRaises(ValueError):
            install(self.path, self.root)
        n, _ = install(self.path, self.root, extract=True)
        self.assertEqual(n, 2)
        with closing(Population(self.root)) as pop:
            self.assertTrue(pop.status["files"]["13"]["extract"])
            self.assertIsNone(pop.lookup(Allele("13", 20189481, "A", "T")))
            self.assertIsNotNone(pop.lookup(Allele("13", 20189481, "A", "AG")))
            self.assertIsNone(pop.lookup(Allele("14", 20189481, "A", "G")))
            record = annotation(pop.lookup(SITE))
            self.assertFalse(record["population_eligible"])
            self.assertEqual(record["population_an"], 11000)
            self.assertEqual(record["popmax_an"], 35000)

    def test_resume_checks_identity(self):
        from acmg_snv.exome_population import inventory, reused

        install(self.path, self.root, extract=True)
        existing = inventory(self.root)["files"]
        self.assertTrue(reused(self.root, self.path, existing, True))
        write(self.path, INFO.replace("AC=2", "AC=3"))
        with self.assertRaises(ValueError):
            reused(self.root, self.path, existing, True)

    def test_failed_update_keeps_old_index(self):
        install(self.path, self.root, extract=True)
        for build, info in [("hg19", INFO), ("gnomAD_GRCh38", "AC=6;AN=2")]:
            write(self.path, info, build)
            with self.assertRaises(ValueError):
                install(self.path, self.root, replace=True, extract=True)
        with closing(Population(self.root)) as pop:
            self.assertEqual(pop.lookup(SITE)["ac"], 2)

    def test_offline_export(self):
        install(self.path, self.root, extract=True)
        stream = io.StringIO(HEADER + COLS + "\n" + ROW + SPLICE + "\n")
        with (
            closing(sqlite3.connect(":memory:")) as db,
            closing(Classifier()) as engine,
            patch("socket.socket.connect", side_effect=AssertionError),
        ):
            stats = analyze(db, engine, stream, {"directory": self.root})
            self.assertEqual(stats["gnomad_hits"], 1)
            row = summary(db, next(ranked_cases(db)))
            self.assertEqual(row["gnomad_faf_group"], "nfe")
            self.assertEqual(row["spliceai"], 0.9)

    def test_splice_cache(self):
        path = self.root / "delta.vcf"
        args = SimpleNamespace(directory=self.root, inputs=[path])
        path.write_text(HEADER + COLS + "\n" + ROW + SPLICE + "\n")
        install_splice(args)
        with closing(sqlite3.connect(self.root / "splice.sqlite")) as db:
            data = lookup(db, SITE, "")
            row = {"gene": "GJB2"}
            apply(row, data)
            self.assertEqual(row["spliceai"], 0.9)
            self.assertEqual(row["spliceai_donor_loss"], 0.01)
            other = {"gene": "OTHER"}
            apply(other, data)
            self.assertNotIn("spliceai", other)
        self.assertFalse(scores(SPLICE, "C"))
        with self.assertRaises(ValueError):
            scores(SPLICE.replace("0.9", "nan"), "G")
        path.write_text(
            HEADER.replace("38", "37") + COLS + "\n" + ROW + SPLICE + "\n"
        )
        with self.assertRaises(ValueError):
            install_splice(args)


class Geometry(unittest.TestCase):
    def test_stop_after_insertion_on_both_strands(self):
        for strand in "+-":
            seq = "ATG" + "AAA" * 199 + "TAA"
            if strand == "-":
                seq = seq[::-1].translate(str.maketrans("ACTG", "TGAC"))
            ref = SimpleNamespace(sequence=lambda c, a, b, s=seq: s[a - 1 : b])
            cds = [(1, 300, 0), (301, 603, 0)]
            if strand == "-":
                cds = [(304, 603, 0), (1, 303, 0)]
            model = {
                "chrom": "1",
                "strand": strand,
                "transcript": "T",
                "exon": [(a, b) for a, b, _ in sorted(cds)],
                "CDS": cds,
            }
            a = (
                Allele("1", 210, "A", "AT")
                if strand == "+"
                else Allele("1", 393, "T", "TA")
            )
            geo = truncation(model, ref, a, "frameshift_variant")
            self.assertEqual(geo["cds_stop_start"], 211)
            self.assertEqual(geo["last_junction_distance"], 91)
            self.assertTrue(geo["computed_lof"]["predicted_nmd"])

    def test_junction_deletion(self):
        model = {
            "exon": [(1, 8), (20, 30)],
            "CDS": [(1, 8, 0), (20, 30, 1)],
            "complete_cds": False,
            "strand": "+",
            "transcript": "T",
        }
        effect = junction(model, None, Allele("1", 8, "AC", "A"))
        self.assertEqual(effect["consequence"], "splice_donor_variant")
        self.assertNotIn("hgvsc", effect)
        inserted = junction(model, None, Allele("1", 9, "G", "GA"))
        self.assertEqual(inserted["consequence"], "splice_donor_variant")
        self.assertIsNone(junction(model, None, Allele("1", 10, "T", "TA")))

    def test_safeguards(self):
        terms = {"splice_donor_variant"}
        row = {
            "hgvsc": "NM_1:c.12+2T>C",
            "spliceai": 0.97,
            "spliceai_donor_loss": 0.1,
        }
        self.assertEqual(review({}, row, terms)[0], 0)
        row["spliceai_donor_loss"] = 0.9
        self.assertEqual(review({}, row, terms)[0], 1)
        self.assertEqual(review({"mechanism": "GOF"}, row, terms)[0], 0)
        self.assertEqual(
            review({}, {"lof": {"rescue_possible": True}}, terms)[0], 0
        )

    def test_clinical_splice_guard(self):
        from acmg_snv.rule_lof import splice_lof

        row = {"hgvsc": "NM_1:c.12+2T>C", "spliceai": 0.97}
        self.assertIn("GC", splice_lof({}, row)["reason"])
        row["spliceai_donor_loss"] = 0.85
        self.assertIn("cryptiques", splice_lof({}, row)["reason"])
        row["spliceai_applicable"] = False
        self.assertIn("GC", splice_lof({}, row)["reason"])

    def test_masked_ranking(self):
        self.assertIsNone(choose(SITE.key, {"b": {("chr13", "20189481")}}))
        a = {
            "allele": "1",
            "gene": "A",
            "mode": "AD",
            "disease": "D",
            "category": "primary",
            "partner": "",
            "tie": 0,
            "score": None,
            "priority": 1,
        }
        rows = [a, dict(a, allele="2", gene="B")]
        self.assertEqual(position(rows, "2", set()), (2, "B"))
        self.assertEqual(position(rows, "2", {"B"}), (1, "B"))
