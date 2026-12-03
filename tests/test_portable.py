import hashlib
import json
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from acmg_snv.kit import verify_files, verify_resources, verify_tracks
from acmg_snv.offline_sources import read_resources


class PortableTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_manifest_location_and_explicit_override(self):
        packaged = self.root / "tandem-resources.json"
        external = self.root / "alternate.json"
        for manifest in (packaged, external):
            manifest.write_text(json.dumps({"assembly": "GRCh38", "release": manifest.name,
                                            "clinvar_db": "local.sqlite"}), encoding="utf-8")
        with patch.dict(os.environ, {"TANDEM_PORTABLE_ROOT": str(self.root), "TANDEM_RESOURCES": ""}):
            self.assertEqual(read_resources()["release"], packaged.name)
            self.assertEqual(read_resources(external)["release"], external.name)
            self.assertEqual(read_resources()["clinvar_db"], str(self.root / "local.sqlite"))

    def test_corrupt_portable_file(self):
        item = self.root / "item"
        item.write_bytes(b"changed")
        inventory = {"platform": "test", "revision": "demo", "links": {},
                     "files": {"item": hashlib.sha256(b"original").hexdigest()}}
        (self.root / "kit.json").write_text(json.dumps(inventory), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "item"):
            verify_files(self.root)

    def test_wrong_sqlite_and_missing_track_index(self):
        path = self.root / "local.sqlite"
        with closing(sqlite3.connect(path)) as db:
            db.execute("CREATE TABLE unrelated(id)")
        with self.assertRaisesRegex(ValueError, "clinvar_db"):
            verify_resources({"clinvar_db": str(path)})
        (self.root / "sites.22.gz").touch()
        with self.assertRaisesRegex(ValueError, "index"):
            verify_tracks(str(self.root / "sites.{chrom}.gz"), "tabix")
