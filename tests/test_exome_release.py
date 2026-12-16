"""Offline v4.1.1 migration, VEP attribution and secondary review."""

import hashlib
import io
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from acmg_snv.engine import Classifier
from acmg_snv.exome_compare import paired
from acmg_snv.exome_gnomad import LATEST, manifest, plan, sources
from acmg_snv.exome_population import Population, install, inventory, reused
from acmg_snv.exome_rank import alternatives, secondary_order, summary
from acmg_snv.exome_rank import ranked_cases
from acmg_snv.exome_review import interval, references, rescue
from acmg_snv.exome_vep import apply, extra
from acmg_snv.exome_web import page
from test_exome_priority import event
from test_exome_resources import COLS, HEADER, INFO, ROW, SITE, write

VEP = (
    "Allele|Consequence|SYMBOL|MANE_SELECT|Feature|CANONICAL|HGVSp|LoF|"
    "LoF_filter|LoF_flags"
).split("|")
CHANGE = "G|missense_variant|GJB2|NM_004004.6|ENST1|YES|p.Met34Thr|||"
PRED = "revel_max=0.85;vep=" + CHANGE
ANNOTATION = dict(
    gene="GJB2", transcript="NM_004004.6", consequence="missense_variant",
    hgvsp="p.M34T",
)


class Release(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.src = self.root / "source" / "exomes"
        self.src.mkdir(parents=True)
        self.path = self.src / "gnomad.exomes.v4.1.1.sites.chr13.vcf.bgz"
        write(self.path)

    def test_preflight(self):
        data = manifest(LATEST)
        self.assertEqual(len(data), 24)
        self.assertEqual(sum(int(r["bytes"]) for r in data.values()),
                         199241266182)
        Path(str(self.path) + ".tbi").touch()
        paths = sources([self.src.parent])
        self.assertEqual(paths, [self.path])
        self.assertIn("X", plan(paths, True, False)["missing"])
        with self.assertRaisesRegex(ValueError, "24 VCF"):
            plan(paths, False, True)
        with self.assertRaisesRegex(ValueError, "Taille"):
            plan(paths, False, False)
        with self.assertRaisesRegex(ValueError, "deux fois"):
            sources([self.src, self.path])

    def test_versions(self):
        old = self.src / self.path.name.replace("4.1.1", "4.1")
        write(old)
        with self.assertRaisesRegex(ValueError, "versions"):
            sources([self.src])
        install(old, self.root, extract=True)
        write(self.path, INFO.replace("AC=2", "AC=4"))
        install(self.path, self.root, extract=True)
        with closing(Population(self.root)) as pop:
            self.assertEqual(pop.lookup(SITE)["ac"], 2)
            self.assertIn("pending", pop.status)
        with patch("acmg_snv.exome_population.CHROMOSOMES", {"13"}):
            db = self.root / "gnomad-v4.1.1" / "gnomad-13.sqlite"
            with closing(sqlite3.connect(db)) as conn, conn:
                conn.execute("UPDATE source SET extract=0")
            with closing(Population(self.root)) as pop:
                self.assertEqual(pop.lookup(SITE)["ac"], 4)
                self.assertIn("4.1.1", pop.lookup(SITE)["source"])

    def test_integrity(self):
        row = dict(bytes=self.path.stat().st_size, md5="bad")
        with patch("acmg_snv.exome_population.manifest", return_value={
            "13": row
        }):
            with self.assertRaisesRegex(ValueError, "Somme"):
                install(self.path, self.root)
            row["md5"] = hashlib.md5(
                self.path.read_bytes(), usedforsecurity=False
            ).hexdigest()
            install(self.path, self.root)
            known = inventory(self.root)["files"]
            self.assertTrue(reused(self.root, self.path, known, False))
            self.assertFalse(known["13"]["extract"])

    def test_old_shard(self):
        old = self.src / self.path.name.replace("4.1.1", "4.1")
        write(old)
        install(old, self.root, extract=True)
        db = self.root / "gnomad-13.sqlite"
        with closing(sqlite3.connect(db)) as conn, conn:
            conn.execute("ALTER TABLE site DROP COLUMN vep")
        with closing(Population(self.root)) as pop:
            self.assertEqual(pop.lookup(SITE)["ac"], 2)

    def test_offline(self):
        write(self.path, INFO.replace("AC_grpmax=1", "AC_grpmax=200"))
        install(self.path, self.root, extract=True)
        data = io.StringIO(HEADER + COLS + "\n" + ROW + ".\n")
        settings = {"directory": self.root, "compare_population": True}
        with (
            patch("socket.socket.connect", side_effect=AssertionError),
            closing(sqlite3.connect(":memory:")) as db,
            closing(Classifier()) as engine,
        ):
            paired(db, engine, data, settings, self.root)
            row = summary(db, next(ranked_cases(db)))
            self.assertIn("4.1.1", row["gnomad_source"])
            content = page(db, [], {"export_pairs": True})["tsv"]
            self.assertIn("pair_rank", content)
        text = (self.root / "charge_revue.json").read_text()
        report = json.loads(text)
        self.assertNotIn("chr13:", text)
        self.assertFalse(report["complete"])
        self.assertEqual(report["without_index"]["50"]["frequent"], 1)


class AdditionalEvidence(unittest.TestCase):
    def test_concordance(self):
        info = json.loads(extra(VEP, PRED, "A", "G"))
        info["source"] = "gnomAD"
        row = ANNOTATION.copy()
        apply(row, info)
        self.assertEqual(row["revel"], 0.85)
        apply(row, dict(info, revel=["GJB2", "NM_004004.6", 0.1, ""]))
        self.assertEqual(row["revel"], 0.85)
        for override in [
            dict(transcript="NM_004004.5"), dict(hgvsp="p.M34L"),
            dict(gene="OTHER"), dict(projection_conflict=True),
        ]:
            changed = ANNOTATION | override
            apply(changed, info)
            self.assertNotIn("revel", changed)
        mixed = PRED + "," + CHANGE.replace("GJB2", "OTHER")
        self.assertIsNone(extra(VEP, mixed, "A", "G"))
        self.assertIsNone(extra(VEP, PRED, "A", "T"))
        self.assertIsNone(extra(VEP, PRED, "AA", "G"))

    def test_loftee(self):
        data = "vep=G|stop_gained|GJB2|NM_004004.6|ENST1|YES||LC|END_TRUNC|"
        info = json.loads(extra(VEP, data, "A", "G"))
        info["source"] = "gnomAD"
        row = dict(ANNOTATION, consequence="stop_gained")
        apply(row, info)
        self.assertEqual(row["loftee"]["filters"], "END_TRUNC")
        self.assertNotIn("lof", row)

    def test_rescue(self):
        starts = {"downstream_in_frame_atg_residues": [12, 16]}
        self.assertEqual(interval(starts, "start_lost", 32), (1, 11))
        with closing(Classifier()) as engine:
            db = engine.pm1_atlas.db
            meta = dict(
                transcript="NM_004004.6", terms=["stop_gained"],
                first_lost_residue=20, protein_length=226,
            )
            row = dict(ANNOTATION, consequence="stop_gained",
                       transcript_geometry=meta)
            self.assertEqual(rescue(db, row, row)["span"], (20, 226))
            row["projection_conflict"] = True
            self.assertFalse(rescue(db, row, row))

    def test_review_only(self):
        article = dict(pmid="123", used=False)
        item = dict(allele="chr2:2:A:G", classification="LP", url="example")
        papers, comparisons = references([
            dict(code="PS4", reviewed_publications=[article, article]),
            dict(code="PS1", comparator_candidates=[item, item]),
        ])
        self.assertEqual(papers, ["PS4 PMID 123 (à revoir)"])
        self.assertEqual(len(comparisons), 1)

    def test_alternatives(self):
        group = [
            dict(event(i, "0/1", weight=n), gene="G", tie=0)
            for i, n in [(1, 0), (2, 1), (3, 1)]
        ]
        rows = sorted(alternatives([group]), key=secondary_order)
        self.assertEqual([r["pair_support"] for r in rows], [2, 1, 1])
        self.assertEqual(rows[0]["allele"], "chr1:2:A:G")
        self.assertEqual(rows[0]["partner"], "chr1:3:A:G")
