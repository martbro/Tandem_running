"""Varaico integration, primary evidence, and replacement of a local snapshot."""

import gzip
import json
from pathlib import Path
import tempfile
import unittest

from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from acmg_snv.varaico import LiteratureIndex, update_varaico
from acmg_snv.web import _classify

HEADER = (
    "##fileformat=VCFv4.2\n##source=Varaico\n##reference=hg38\n"
    '##INFO=<ID=URL,Number=1,Type=String,Description="Link">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def entry(pos, alt, gene="GP1BB"):
    url = f"https://varaico.com/?gene={gene}&chrom=chr22&pos={pos}&ref=C&alt={alt}&assembly=hg38"
    return f"chr22\t{pos}\t.\tC\t{alt}\t.\t.\tURL={url}\n"


class VaraicoTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.vcf = self.root / "source.vcf.gz"
        self.db = self.root / "literature.sqlite"

    def write(self, records, header=HEADER):
        with gzip.open(self.vcf, "wt", encoding="utf-8") as out:
            out.write(header + records)

    def test_exact_lookup_dedup_refresh_and_removed_allele(self):
        self.write(2 * entry(19724087, "T") + entry(19724087, "T", "OTHER") + entry(19724087, "CT"))
        first = update_varaico(self.vcf, self.db, "first")
        self.assertEqual((first["vcf_records"], first["snv_links"]), (4, 2))
        old = LiteratureIndex(self.db)
        v = Variant.parse("22-19724087-C-T")
        self.assertEqual(len(old.lookup(v)["links"]), 2)
        old.close()
        self.write(entry(19724087, "A"))
        second = update_varaico(self.vcf, self.db, "second")
        self.assertNotEqual(second["sha256"], first["sha256"])
        new = LiteratureIndex(self.db)
        self.addCleanup(new.close)
        self.assertFalse(new.lookup(v)["indexed"])
        self.assertTrue(new.lookup(Variant.parse("22-19724087-C-A"))["indexed"])

    def test_failed_update_preserves_previous_snapshot(self):
        self.write(entry(19724087, "T"))
        update_varaico(self.vcf, self.db)
        before = self.db.read_bytes()
        for header, record in [
            (HEADER.replace("reference=hg38", "reference=hg19"), entry(19724087, "T")),
            (HEADER, entry(19724087, "T").replace("&alt=T", "&alt=A")),
            (HEADER, entry(19724087, "T").replace("varaico.com", "elsewhere.invalid")),
            (HEADER, ""),
        ]:
            self.write(record, header)
            with self.assertRaises(ValueError):
                update_varaico(self.vcf, self.db)
            self.assertEqual(self.db.read_bytes(), before)
        self.db.unlink()
        self.db.write_text("autres données")
        import sqlite3

        with self.assertRaises((ValueError, sqlite3.Error)):
            update_varaico(self.vcf, self.db)
        self.assertEqual(self.db.read_text(), "autres données")

    def test_backlink_alone_preserves_every_score_and_strength(self):
        v = "22-19724087-C-T"
        cfg = self.root / "manifest.json"
        cfg.write_text(
            json.dumps({"assembly": "GRCh38", "release": "test", "varaico_db": self.db.name})
        )
        reports = []
        for alt in ("A", "T"):
            self.write(entry(19724087, alt))
            update_varaico(self.vcf, self.db)
            engine = Classifier(resources=cfg)
            try:
                reports.append(_classify(engine, {"variant": v}))
            finally:
                engine.close()
        before, after = reports
        self.assertFalse(before["varaico"]["indexed"])
        self.assertTrue(after["varaico"]["indexed"])
        for a, b in zip(before["disease_reports"], after["disease_reports"], strict=True):
            self.assertEqual(a["score"], b["score"])
            for left, right in zip(a["criteria"], b["criteria"], strict=True):
                for key in ("code", "status", "points", "strength"):
                    self.assertEqual(left[key], right[key])
                if right["code"] == "PS4" and right["status"] != "not_applicable":
                    self.assertIn("varaico", right)
                if right["code"] == "PM2":
                    self.assertNotIn("varaico", right)

    def test_refresh_backlinks_preserves_independent_primary_evidence(self):
        self.write(entry(19724087, "T"))
        update_varaico(self.vcf, self.db)
        cfg = self.root / "manifest.json"
        cfg.write_text(
            json.dumps({"assembly": "GRCh38", "release": "test", "varaico_db": self.db.name})
        )
        engine = Classifier(resources=cfg)
        self.addCleanup(engine.close)
        reports = engine.classify(Variant.parse("13-20189481-A-G"), {})["disease_reports"]
        target = next(
            r
            for r in reports
            if r["context"]["inheritance"] == "AR" and r["context"]["disease"] == "MONDO:0019497"
        )
        ps4 = next(row for row in target["criteria"] if row["code"] == "PS4")
        self.assertFalse(target["varaico"]["indexed"])
        self.assertNotIn("varaico", ps4)
        self.assertEqual(ps4["strength"], "strong")
        self.assertTrue(ps4["reviewed_publications"][0]["used"])

    def test_real_primary_paper_only_in_exact_indication(self):
        engine = Classifier()
        self.addCleanup(engine.close)
        for allele in ("13-20189481-A-G", "13-20189473-C-T"):
            r = _classify(engine, {"variant": allele})
            self.assertTrue(r["varaico"]["indexed"])
            retained = []
            for sub in r["disease_reports"]:
                ps4 = next(row for row in sub["criteria"] if row["code"] == "PS4")
                if ps4["status"] == "applied":
                    retained.append((sub["context"]["disease"], sub["context"]["inheritance"]))
                    self.assertEqual(ps4["points"], 4)
                    self.assertEqual(ps4["strength"], "strong")
                    self.assertTrue(ps4["reviewed_publications"][0]["used"])
                    self.assertEqual(ps4["reviewed_publications"][0]["pmid"], "31160754")
                    self.assertEqual(len(ps4["evidence_ids"]), 1)
                    self.assertEqual(sub["status"], "review_required")
            self.assertEqual(retained, [("MONDO:0019497", "AR")])
