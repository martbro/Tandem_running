"""Public pilot, local replay, validation and paired ranking tests."""

import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from catalogue.benchmark import genebe, prospective, ranking
from catalogue.benchmark.cohorts import clinical, sample
from catalogue.benchmark.common import (
    allele,
    fingerprint,
    keys,
    pilot,
    save,
    snapshot,
)
from catalogue.benchmark.criteria import audit, decode
from catalogue.benchmark.metrics import evaluate, kappa, mcnemar, paired
from catalogue.benchmark.public import public_keys
from catalogue.benchmark.report import report, scoped
from catalogue.benchmark.tandem import resolve

A, B, C = "chr1:1:A:T", "chr1:2:C:G", "chr1:3:A:C"


def call(key, prediction):
    return dict(
        genebe.payload(key),
        acmg_classification=prediction,
        acmg_criteria="PM2_Supporting,PP5_Strong",
        acmg_score=4,
    )


class Metrics(TestCase):
    def test_denominators(self):
        refs = [
            dict(key=A, truth="P/LP"),
            dict(key=B, truth="B"),
            dict(key=C, truth="LP"),
        ]
        calls = {
            A: dict(prediction=None),
            B: dict(prediction="P"),
            C: dict(prediction="VUS"),
        }
        result = evaluate(refs, calls)
        self.assertEqual(result["coverage"]["hits"], 2)
        self.assertEqual(result["vus"], 1)
        self.assertEqual(result["positive_recall"]["n"], 2)
        self.assertEqual(result["called_pathogenic"], 1)
        self.assertEqual(result["exact"]["n"], 2)
        self.assertEqual(result["matrix"]["P/LP"]["NA"], 1)
        self.assertEqual(result["kappa_n"], 2)

    def test_paired(self):
        self.assertEqual(kappa([("P", "P"), ("B", "B")]), 1)
        self.assertIsNone(kappa([("P", "P")]))
        self.assertAlmostEqual(mcnemar(5, 0), 0.0625)
        self.assertEqual(paired([(True, False)])["first_only"], 1)

    def test_criteria(self):
        expert = decode(["PM1", "PVS1_Very Strong", "PS2_Very", "BA1"])
        self.assertEqual(expert["BA1"], "standalone")
        self.assertEqual(expert["PS2"], "unknown")
        refs = [dict(key=A, met=expert, negative=["PM5"])]
        result = audit(refs, {A: dict(criteria=decode(["PVS1", "PM5", "PS2"]))})
        self.assertEqual(result["PM5"]["against_negative"], 1)
        self.assertEqual(result["PS2"]["comparable"], 0)
        self.assertEqual(result["PVS1"]["same_strength"], 1)

    def test_clinical(self):
        info = (
            "GENEINFO=G:1;CLNSIG=Likely_benign;ORIGIN=1;"
            "CLNREVSTAT=reviewed_by_expert_panel"
        )
        row = clinical("2026", allele(A), "1", info)
        self.assertEqual(row["truth"], "LB")
        somatic = info.replace("ORIGIN=1", "ORIGIN=2")
        self.assertIsNone(clinical("2026", allele(A), "1", somatic))
        self.assertEqual(sample([row, row], set(), 10), [])
        self.assertEqual(sample([row], {A}, 10), [])

    def test_multiple_indications(self):
        r = dict(
            context=dict(gene="G", disease="D", inheritance="AD"),
            classification="LP",
            status="provisional",
            annotation=None,
            score=7,
            criteria=[],
        )
        other = dict(
            r,
            classification=None,
            provisional_classification="P",
            context=dict(r["context"], disease="OTHER"),
        )
        x = resolve(dict(disease_reports=[r, other]))
        self.assertIsNone(x["prediction"])
        ref = dict(gene="G", mode="AD", disease="d", met={})
        self.assertEqual(scoped(ref, x)["prediction"], "LP")
        self.assertIsNone(scoped(dict(ref, mode="AR"), x)["criteria"])


class Workflow(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def test_public_only(self):
        refs = list(pilot())
        self.assertEqual(len(public_keys(refs)), 462)
        refs[0]["key"] = A
        with self.assertRaises(ValueError):
            public_keys(refs)
        self.assertEqual(set(genebe.payload(A)), {"chr", "pos", "ref", "alt"})

    @patch("catalogue.benchmark.genebe.request")
    def test_replay(self, request):
        request.return_value = dict(variants=[call(B, "Benign"), call(A, "P")])
        doc = genebe.collect([A, B, C], self.folder)
        request.side_effect = AssertionError
        other = genebe.collect([A, B, C], self.folder, offline=True)
        self.assertEqual(doc["calls"], other["calls"])
        self.assertEqual(doc["calls"][B]["prediction"], "B")
        self.assertEqual(doc["calls"][C]["status"], "missing")
        self.assertEqual(doc["calls"][B]["criteria"]["PP5"], "strong")
        self.assertEqual(request.call_count, 1)

    def test_wrong_alleles(self):
        for rows in ([call(B, "B")], [call(A, "P"), call(A, "P")], []):
            with self.assertRaises(ValueError):
                genebe.indexed(dict(variants=rows), [A])

    def test_report(self):
        refs = [dict(key=A, truth="P", gene="G")]
        first = snapshot("Tandem", keys(refs), {A: genebe.convert(None)})
        second = snapshot("GeneBe", [A], {A: genebe.convert(call(A, "LP"))})
        out = self.folder / "report"
        data = report(out, refs, first, second)
        self.assertEqual(data["paired"]["second_only"], 1)
        self.assertEqual(data["second"]["with_assertion"], 1)
        self.assertTrue((out / "discordances.tsv").exists())
        self.assertIn("GeneBe", (out / "rapport.html").read_text("utf-8"))
        second["build"] = "hg19"
        with self.assertRaises(ValueError):
            report(self.folder / "new", refs, first, second)

    def test_seal(self):
        refs = [dict(key=A, truth="VUS", gene="G")]
        save(self.folder / "references.json", refs)
        for tool in ("GeneBe", "Tandem"):
            save(
                self.folder / (tool.lower() + ".json"),
                snapshot(tool, [A], {A: genebe.convert(call(A, "LP"))}),
            )
        prospective.seal(self.folder)
        path = self.folder / "new.gz"
        with gzip.open(path, "wt") as f:
            f.write("##fileformat=VCFv4.2\n##source=ClinVar\n")
            f.write("##reference=GRCh38\n##fileDate=2099-01-01\n#CHROM\n")
            f.write(
                "1\t1\t10\tA\tT\t.\t.\tGENEINFO=G:1;CLNSIG=Pathogenic;"
                "ORIGIN=1;CLNREVSTAT=reviewed_by_expert_panel\n"
            )
        self.assertEqual(
            prospective.followup(self.folder, path)[0]["truth"], "P"
        )
        (self.folder / "tandem.json").write_text(json.dumps({}))
        with self.assertRaises(ValueError):
            prospective.followup(self.folder, path)


class Exomes(TestCase):
    def test_units(self):
        study = dict(
            groups=dict(bg={A: "0/1"}, spikes={B: "0/1", C: "1/1"}),
            cases=[dict(key=k, base="bg") for k in (B, C)],
        )
        vals = {k: dict(score=i) for i, k in enumerate([B, A, C])}
        gb = snapshot("GeneBe", [A, B, C], vals)
        self.assertEqual(ranking.ranks(study, gb), {B: 2, C: 1})
        vals[B]["score"] = None
        with self.assertRaises(ValueError):
            ranking.ranks(study, gb)
        t = snapshot(
            "Tandem rank",
            [A, B, C],
            {A: dict(bg=[1]), B: dict(spikes=None), C: dict(spikes=[2])},
            study=fingerprint(study),
        )
        self.assertEqual(ranking.ranks(study, t), {B: None, C: 1})
        self.assertIsNone(ranking.measures([None, 1])["k95"])
        self.assertEqual(ranking.measures([1] * 19 + [None])["k95"], 1)

    def test_tied_scores(self):
        study = dict(
            groups=dict(bg={A: "0/1"}, spikes={B: "0/1"}),
            cases=[dict(key=B, base="bg")],
        )
        calls = {A: dict(score=5), B: dict(score=5)}
        gb = snapshot("GeneBe", [A, B], calls)
        bounds = {}
        ranking.ranks(study, gb, bounds)
        self.assertEqual(bounds[B], [1, 2])

    @patch("catalogue.benchmark.genebe.request")
    def test_shared_exomes(self, request):
        request.return_value = dict(variants=[call(B, "B")])
        source = snapshot(
            "GeneBe",
            [A],
            {A: genebe.convert(call(A, "P"))},
            url=genebe.SMALL,
            batches=[],
        )
        with TemporaryDirectory() as path:
            new = genebe.reuse([A, B], Path(path), source)
        self.assertEqual(new["calls"][A]["prediction"], "P")
        request.assert_called_once_with([B], genebe.SMALL)

    def test_multiallelic(self):
        from catalogue.benchmark.exomes import background

        with TemporaryDirectory() as path:
            vcf = Path(path) / "test.vcf"
            vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                "1\t1\t.\tA\tG,T\t.\tPASS\t.\tGT\t1/2\n"
            )
            rows, _ = background(vcf)
        self.assertEqual(rows, {A: "0/1", "chr1:1:A:G": "0/1"})


class Regression(TestCase):
    def test_public_pilot_offline(self):
        from catalogue.benchmark.tandem import classify

        refs = list(pilot())
        with patch("socket.socket.connect", side_effect=AssertionError):
            calls = classify(keys(refs))["calls"]
        results = evaluate(refs, calls)
        self.assertEqual(len(calls), 462)
        self.assertEqual(results["called_pathogenic"], 0)
        self.assertEqual(results["missed_as_benign"], 0)
