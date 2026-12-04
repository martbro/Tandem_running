import csv
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from acmg_snv.cli import _input, main
from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from acmg_snv.review_queue import calibrate, ranked, write_queue
from acmg_snv.screening import collagen_sites, load_replications, screening


class RegionalScreening(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        engine = Classifier()
        cls.addClassCleanup(engine.close)
        cls.engine = engine
        cls.records = {}
        for gene, key in (
            ("PAH", "12-102894918-C-T"),
            ("COL4A4", "2-227077911-C-A"),
            ("GP1BB", "22-19724120-T-A"),
            ("GJB2", "13-20189481-A-G"),
        ):
            with patch("socket.socket.connect", side_effect=AssertionError("network")):
                cls.records[gene] = engine.classify(Variant.parse(key), {})

    def indication(self, gene, disease, mode):
        return next(
            r
            for r in self.records[gene]["disease_reports"]
            if r["context"]["disease"] == disease
            and r["context"]["inheritance"] == mode
        )

    def test_examples_scores_and_indication(self):
        for gene, disease, mode, level, points, additional, tie in [
            ("GP1BB", "MONDO:0009276", "AR", "expert", 2, 0, False),
            ("GJB2", "MONDO:0019497", "AR", "none", 0, 0, False),
            ("PAH", "MONDO:0009861", "AR", "regional_counts", 0, 0, True),
            ("COL4A4", "MONDO:0008762", "AR", "motif", 1, 1, False),
            ("COL4A4", "MONDO:0007709", "AD", "none", 0, 0, False),
        ]:
            with self.subTest(gene=gene, disease=disease):
                r = self.indication(gene, disease, mode)
                s = r["screening"]
                self.assertEqual(
                    (s["level"], s["points"], s["additional"], s["tie_break"]),
                    (level, points, additional, tie),
                )
                self.assertEqual(r["score"], s["baseline"])
                self.assertEqual(r["score"], {"GJB2": 11, "GP1BB": 2}.get(gene))
                pm1 = next(row for row in r["criteria"] if row["code"] == "PM1")
                self.assertEqual(pm1["points"], 2 if gene == "GP1BB" else None)

    def test_allele_and_collagen_boundary(self):
        r = self.indication("COL4A4", "MONDO:0008762", "AR")
        bad = dict(r, variant={"key": "chr2:227077911:C:G"})
        self.assertNotEqual(screening(bad, {})["level"], "motif")
        for (_, allele), site in collagen_sites().items():
            if site["tx"] == "NM_000092.5" and site["pos"] == "633":
                boundary = self.engine.classify(
                    Variant.parse(allele),
                    {"gene": "COL4A4", "disease": "MONDO:0008762", "inheritance": "AR"},
                )
                self.assertEqual(boundary["screening"]["level"], "boundary")
                break
        else:
            self.fail("Gly633 absente")
        self.assertFalse(
            any(
                s["tx"] == "NM_000092.5" and s["pos"] == "631"
                for s in collagen_sites().values()
            )
        )

    def test_replicated_and_domain_only(self):
        r = self.indication("PAH", "MONDO:0009861", "AR")
        row = {
            "gene": "PAH",
            "transcript": "NM_000277.3",
            "protein": "NP_000268.1",
            "disease": "MONDO:0009861",
            "inheritance": "AR",
            "start": 50,
            "end": 60,
            "reviewer": "test",
            "release": "synthetic",
            "cohort_sources": ["synthetic-a", "synthetic-b"],
            "independence_reviewed": True,
        }
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "replication.json"
            file.write_text(json.dumps([row]))
            policy = load_replications(file, self.engine.pm1_atlas)
            self.assertEqual(screening(r, policy)["level"], "replicated")
            file.write_text(json.dumps([dict(row, cohort_sources=["a", "a"])]))
            with self.assertRaises(ValueError):
                load_replications(file, self.engine.pm1_atlas)
        feature = r["pm1_atlas"]["features"][0]
        weak = dict(feature, clinvar=dict(feature["clinvar"], region_plp=0))
        candidate = dict(r, pm1_atlas=dict(r["pm1_atlas"], features=[weak]))
        self.assertEqual(screening(candidate, {})["level"], "none")

    def test_rank_budget_calibration_and_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.jsonl"
            lines = [json.dumps(r) + "\n" for r in self.records.values()]
            path.write_text("".join(lines + lines), encoding="utf-8")
            for stream in (lines + lines, list(reversed(lines))):
                queue = list(ranked(stream))
                self.assertEqual(
                    [r["gene"] for r in queue], ["GJB2", "GP1BB", "COL4A4", "PAH"]
                )
                self.assertEqual([r["baseline_rank"] for r in queue], [1, 2, 4, 3])
                out = io.StringIO()
                write_queue(iter(queue), out, None, 2, 1)
                self.assertEqual(
                    [
                        r["gene"]
                        for r in csv.DictReader(
                            io.StringIO(out.getvalue()), delimiter="\t"
                        )
                    ],
                    ["GJB2", "GP1BB", "COL4A4"],
                )
            manifest = Path(tmp) / "cases.json"
            manifest.write_text(
                json.dumps(
                    [
                        {
                            "case": "synthetic",
                            "assay": "exome",
                            "report": path.name,
                            "causal": ["2-227077911-C-A", "13-20189481-A-G"],
                        }
                    ]
                )
            )
            r = calibrate(manifest, _input, [1, 3], 2)["results"]["exome"]
            self.assertEqual(
                (
                    r[0]["ranked_solved_at_k"],
                    r[1]["ranked_solved_at_k"],
                    r[1]["baseline_solved_at_k"],
                ),
                (0, 1, 0),
            )
            self.assertEqual(
                (r[0]["additional_solved"], r[1]["p90_additional_reviews"]), (1, 2)
            )

    def test_counts_mode_is_replayable(self):
        r = self.indication("PAH", "MONDO:0009861", "AR")
        for mode, extra, tie in (
            ("point", 1, False),
            ("tie", 0, True),
            ("off", 0, False),
        ):
            (row,) = ranked([json.dumps(r)], mode)
            self.assertEqual((row["additional"], bool(row["tie_break"])), (extra, tie))
            self.assertEqual(row["rank_score"], screening(r, {}, mode)["rank_score"])
        self.assertIsNone(r["score"])

    def test_vcf_patient_and_multiallelic(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "variants.vcf"
            path.write_text(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
                "2\t227077911\t.\tC\tG,A\t.\tPASS\t.\tGT\t0|2\t1/1\n"
            )
            output = Path(tmp) / "out.vcf"
            self.assertEqual(
                main(["vcf", str(path), "-o", str(output), "--sample", "A"]), 0
            )
            self.assertIn("TANDEM_TRIAGE=", output.read_text())
            with open(str(output) + ".jsonl", encoding="utf-8") as stream:
                self.assertEqual(
                    [r["allele"] for r in ranked(stream)], ["chr2:227077911:C:A"]
                )
            self.assertEqual(main(["vcf", str(path), "-o", str(output)]), 0)
            with (
                open(str(output) + ".jsonl", encoding="utf-8") as stream,
                self.assertRaisesRegex(ValueError, "multi-échantillons"),
            ):
                list(ranked(stream))
