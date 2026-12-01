"""Check expert review through the classify command's JSON interface."""

import io
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from acmg_snv.cli import main


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class CliOverrideTests(unittest.TestCase):
    def classify(self, changes):
        out, err = io.StringIO(), io.StringIO()
        with patch("sys.stdin", io.StringIO(json.dumps(changes))):
            with redirect_stdout(out), redirect_stderr(err):
                code = main([
                    "classify", "--variant", "chr1:123:A:G", "--inheritance", "AD",
                    "--annotation", str(EXAMPLES / "annotation_a_coller.json"),
                    "--overrides", "-",
                ])
        return code, out.getvalue(), err.getvalue()

    def test_manual_removal_reaches_classifier(self):
        code, output, error = self.classify([
            {"code": "PP3", "action": "remove", "reason": "Prédiction revue."},
        ])
        self.assertEqual(code, 0, error)
        report = json.loads(output)
        self.assertEqual(report["score"], 2)
        pp3 = next(row for row in report["criteria"] if row["code"] == "PP3")
        self.assertEqual(pp3["origin"], "manual")
        self.assertEqual(pp3["previous"]["status"], "applied")

    def test_object_gives_an_actionable_error(self):
        code, _, error = self.classify({"code": "PP3"})
        self.assertEqual(code, 2)
        self.assertIn("liste JSON", error)
