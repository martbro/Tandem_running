import gzip
import unittest
from pathlib import Path
from unittest.mock import patch

from acmg_snv.criteria import fill_records
from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from acmg_snv.web import _classify


class AtlasTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = Classifier()
        cls.addClassCleanup(cls.engine.close)
        cls.atlas = cls.engine.pm1_atlas

    def test_from_coordinates_on_both_strands(self):
        for allele, disease, mode, strength, points in (
            ("21-34886874-C-A", "MONDO:0011071", "AD", "strong", 4),
            ("21-34880706-G-A", "MONDO:0011071", "AD", "supporting", 1),
            ("22-19724120-T-A", "MONDO:0009276", "AR", "moderate", 2),
        ):
            with (
                self.subTest(allele=allele),
                patch("socket.socket.connect", side_effect=AssertionError("network")),
            ):
                reports = _classify(self.engine, {"variant": allele})["disease_reports"]
                target = next(
                    r
                    for r in reports
                    if r["context"]["disease"] == disease
                    and r["context"]["inheritance"] == mode
                )
                row = next(c for c in target["criteria"] if c["code"] == "PM1")
                self.assertEqual(
                    (row.get("origin"), row["strength"], row["points"]),
                    ("pm1_atlas", strength, points),
                )
                others = [r for r in reports if r is not target]
                self.assertTrue(
                    all(
                        c["points"] is None
                        for r in others
                        for c in r["criteria"]
                        if c["code"] == "PM1"
                    )
                )

    def test_known_region_absence(self):
        for allele, gene, disease, status in (
            ("13-20189481-A-G", "GJB2", "MONDO:0019497", "not_applicable"),
            ("22-19724087-C-T", "GP1BB", "MONDO:0009276", "not_met"),
        ):
            ctx = {"gene": gene, "disease": disease, "inheritance": "AR"}
            report = self.engine.classify(Variant.parse(allele), ctx)
            row = next(c for c in report["criteria"] if c["code"] == "PM1")
            self.assertEqual(row["status"], status)
            self.assertIsNone(row["points"])

    def test_inconsistent_or_dependent_inputs(self):
        variant = Variant.parse("22-19724120-T-A")
        ctx = {
            "gene": "GP1BB",
            "disease": "MONDO:0009276",
            "inheritance": "AR",
            "transcript": "NM_000407.5",
        }
        report = self.engine.classify(variant, ctx)
        for change, competing in (
            ({"hgvsp": "p.Cys93Arg"}, None),
            ({"transcript": "NM_000407.4"}, None),
            ({"all_consequences": "missense_variant&splice_region_variant"}, None),
            ({}, "PM5"),
            ({}, "PP2"),
            ({}, "PVS1"),
        ):
            with self.subTest(change=change, competing=competing):
                ann = dict(
                    consequence="missense_variant",
                    hgvsp="p.Cys93Ser",
                    transcript=ctx["transcript"],
                )
                ann.update(change)
                rows = fill_records({})
                if competing:
                    rows[competing]["status"] = "applied"
                self.atlas.evaluate(report, ann, rows, lambda c, s: True)
                self.assertEqual(rows["PM1"]["status"], "not_evaluable")

    def test_distribution_and_leave_one_out(self):
        db = self.atlas.db
        self.assertEqual(db.execute("PRAGMA quick_check").fetchone()[0], "ok")
        self.assertFalse(
            db.execute(
                "SELECT 1 FROM feature WHERE kind='DISULFID' AND start<>end LIMIT 1"
            ).fetchone()
        )
        data = Path(__file__).resolve().parents[1] / "catalogue"
        with gzip.open(data / "genes-maladies/genes_maladies.tsv.gz", "rt") as source:
            import csv

            genes = {r["gene"] for r in csv.DictReader(source, delimiter="\t")}
        self.assertEqual(genes, {r[0] for r in db.execute("SELECT symbol FROM gene")})
        sample = db.execute("""SELECT c.gene,c.tx,c.pos,c.allele,c.significance,m.seq
            FROM clinical c JOIN mane m ON m.tx=c.tx WHERE EXISTS (
            SELECT 1 FROM mapping mp JOIN feature f ON f.uniprot=mp.uniprot AND mp.gene=f.gene
            WHERE mp.tx=c.tx AND c.pos BETWEEN f.start AND f.end) LIMIT 1""").fetchone()
        gene, tx, pos, key, group, seq = sample
        ann = {
            "protein_reference": seq[pos - 1],
            "protein_position": pos,
            "protein_alternate": "A" if seq[pos - 1] != "A" else "G",
        }
        info = self.atlas.observations(ann, {"gene": gene, "transcript": tx}, key)
        self.assertTrue(info["features"])
        for f in info["features"]:
            expected = db.execute(
                "SELECT count(*) FROM clinical WHERE tx=? AND pos BETWEEN ? AND ? AND significance=? AND allele<>?",
                (tx, f["start"], f["end"], group, key),
            ).fetchone()[0]
            self.assertEqual(
                f["clinvar"]["region_plp" if group == "P" else "region_blb"], expected
            )
