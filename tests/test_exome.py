"""Synthetic public-coordinate cases. No patient data or network required."""

import gzip
import io
import json
import sqlite3
import tempfile
import unittest
from collections import Counter
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from acmg_snv.ann_vcf import parse_vcf_annotation
from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_cli import export
from acmg_snv.exome_data import build, internal_rows
from acmg_snv.exome_effects import consequence
from acmg_snv.exome_input import Allele, alleles, parse_options
from acmg_snv.exome_rank import details, phase, ranked_cases, unpack
from acmg_snv.exome_score import origin
from acmg_snv.exome_web import page, review

HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
)
SNV = "13\t20189481\t.\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t0/1:30:50"


def stream(row=SNV, samples="Case"):
    return io.StringIO(HEADER + samples + "\n" + row + "\n")


def indexes(folder):
    hpo = folder / "hpo.tsv"
    hpo.write_text(
        "gene_symbol\thpo_id\tdisease_id\n"
        "GJB2\tHP:0000001\tTEST\nGJB2\tHP:0000002\tTEST\n"
    )
    cv = folder / "cv.gz"
    with gzip.open(cv, "wt") as f:
        f.write("##reference=GRCh38\n")
        f.write("13\t20189481\t1\tA\tG\t.\t.\tCLNSIG=Benign\n")
    with closing(sqlite3.connect(folder / "research.sqlite")) as db, db:
        build(db, {"hpo": hpo, "clinvar": cv})


class Input(unittest.TestCase):
    def test_multi(self):
        row = (
            "1\t1\t.\tA\tT,G\t.\tLow\t.\tGT:AD:s0_GT:s1_GT\t0/2:19,0,1:0/2:0/0"
        )
        stats = Counter()
        (item,) = alleles(stream(row), parse_options({}), stats)
        self.assertEqual(item[0].alt, "G")
        self.assertEqual(item[1][0]["vaf"], 0.05)
        self.assertEqual(len(item[2]), 3)
        self.assertEqual(stats["absent"], 1)

    def test_pedigree(self):
        line = SNV + "\t0/0:50:30\t0/0:40:50"
        samples = "Case\tF\tM"
        with self.assertRaises(ValueError):
            list(alleles(stream(line, samples), parse_options({}), Counter()))
        opt = parse_options({"sample": "Case", "ped": "1 Case F M 2 2"})
        (item,) = alleles(stream(line, samples), opt, Counter())
        self.assertEqual(origin(item[1], opt), "de novo possible")
        item[1][0]["dp"] = 1
        self.assertEqual(origin(item[1], opt), "inconnu")

    def test_phase(self):
        a = {"origin": "inconnu", "call": {"gt": "2|0", "ps": "1", "index": 2}}
        b = {"origin": "inconnu", "call": {"gt": "1|0", "ps": "1", "index": 1}}
        self.assertEqual(phase(a, b), "cis")
        b["call"]["gt"] = "0|1"
        self.assertEqual(phase(a, b), "trans phasé")
        b["call"]["ps"] = "2"
        self.assertEqual(phase(a, b), "inconnue")

    def test_projection(self):
        self.assertEqual(consequence("ATGAAATAG", "ATGTAATAG"), "stop_gained")
        self.assertEqual(
            consequence("ATGAAATAG", "ATGAATAG"), "frameshift_variant"
        )
        self.assertEqual(Allele("1", 1, "A", "A" * 52).kind, "other")
        self.assertEqual(Allele("1", 1, "AC", "TG").kind, "MNV")

    def test_vep_deletion(self):
        a = Allele("1", 2, "AC", "A")
        keys = ["Allele", "Consequence", "SYMBOL"]
        row = "1\t2\t.\tAC\tA\t.\t.\tCSQ=-|frameshift_variant|TEST"
        got = parse_vcf_annotation(a, row, keys)
        self.assertEqual(got[0]["gene"], "TEST")
        multi = row.replace("AC\tA", "AC\tA,C")
        self.assertEqual(parse_vcf_annotation(a, multi, keys), got)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            parse_options({"hpo": "HP0000001"})
        vcf = stream().getvalue().replace("#CHROM", "##reference=hg19\n#CHROM")
        with self.assertRaises(ValueError):
            list(alleles(io.StringIO(vcf), parse_options({}), Counter()))
        with self.assertRaises(ValueError):
            list(alleles(stream(SNV.replace("0/1", "0/2")), {}, Counter()))


class Offline(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.engine = Classifier()
        self.addCleanup(self.engine.close)

    def run_case(self, row=SNV, **opt):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        with patch("socket.socket.connect", side_effect=AssertionError):
            analyze(
                db, self.engine, stream(row), dict(directory=self.folder, **opt)
            )
        return db, list(ranked_cases(db))

    def test_hpo_is_weak_and_never_activates_pp4(self):
        indexes(self.folder)
        db, rows = self.run_case()
        base = details(db, rows[0])[0]
        db, rows = self.run_case(hpo="HP:0000001,HP:0000002")
        r = details(db, rows[0])[0]
        self.assertEqual(r["priority"] - base["priority"], 0.5)
        self.assertEqual(r["score"], base["score"])
        self.assertEqual(r["classification"], base["classification"])
        self.assertEqual(len(r["criteria"]), 28)
        self.assertTrue(r["observations"]["public"])

    def test_optional_internal(self):
        local = self.folder / "interne.tsv"
        local.write_text("allele\taf\tclass\n13-20189481-A-G\t0.03\tB\n")
        db, rows = self.run_case()
        self.assertIsNone(details(db, rows[0])[0]["observations"]["internal"])
        db, rows = self.run_case(internal=local, secondary="GJB2")
        self.assertEqual(rows[0]["category"], "secondary")
        r = details(db, rows[0])[0]
        self.assertEqual(r["observations"]["internal"]["af"], 0.03)
        local.write_text("allele\taf\n13-20189481-A-G\t1.5\n")
        with self.assertRaises(ValueError):
            internal_rows(local)

    def test_indel_is_exploratory(self):
        db, rows = self.run_case(SNV.replace("\tG\t", "\tAG\t"))
        r = details(db, rows[0])[0]
        self.assertEqual(r["effect"], "frameshift_variant")
        self.assertIsNone(r["score"])
        self.assertIsNone(r["classification"])
        self.assertEqual(r["status"], "screening_only")
        self.assertIn("PVS1", r["weights"])

    def test_browser_and_export(self):
        db, rows = self.run_case()
        result = page(db, rows, {"category": "top", "query": "gjb2"})
        self.assertEqual(result["total"], 1)
        self.assertTrue(review(db, rows[0])["variants"])
        self.assertEqual(page(db, rows, {"category": "extra"})["total"], 0)
        stats = {}
        export(db, self.folder, stats, {"top": 0, "extra": 1})
        self.assertEqual(stats["additional"], 1)
        with gzip.open(
            self.folder / "criteres.jsonl.gz", "rt", encoding="utf8"
        ) as f:
            self.assertEqual(len(json.loads(next(f))["criteria"]), 28)

    def test_unsupported_kept_for_review(self):
        db, rows = self.run_case(SNV.replace("\tG\t", "\t<DEL>\t"))
        self.assertEqual(rows[0]["category"], "technical")
        (blob,) = db.execute("SELECT payload FROM candidates").fetchone()
        self.assertEqual(unpack(blob)["status"], "out_of_scope")
