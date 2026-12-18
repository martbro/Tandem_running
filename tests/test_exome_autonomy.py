"""Public SSD setup, review cut, masked run and negative controls."""

import gzip
import hashlib
import io
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

from acmg_snv import exome_setup as setup
from acmg_snv.exome_indicators import describe
from acmg_snv.exome_rank import mark_ties
from acmg_snv.exome_web import visible
from catalogue.benchmark import review, ssd
from catalogue.benchmark.common import read, snapshot

from test_exome_ssd import KEY, manifest


def sample(folder):
    alpha = folder / setup.ALPHA
    alpha.write_bytes(gzip.compress(
        b"chr13\t20189481\tA\tG\thg38\tP29033\tENST\tM34T\t0.8\tP\n"
    ))
    (folder / "clinvar.vcf.gz").write_bytes(gzip.compress(
        b"##reference=GRCh38\n13\t20189481\t1\tA\tG\t.\t.\tCLNSIG=Pathogenic\n"
    ))
    (folder / "genes_to_phenotype.txt").write_text(
        "gene_symbol\thpo_id\tdisease_id\nGJB2\tHP:1\tOMIM:1\n",
        encoding="ascii",
    )
    return hashlib.sha256(alpha.read_bytes()).hexdigest()


class Install(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.args = SimpleNamespace(
            directory=self.root, sources=self.root, offline=True
        )
        self.enterContext(redirect_stdout(io.StringIO()))
        no_network = patch("socket.socket.connect", side_effect=AssertionError)
        self.enterContext(no_network)

    def test_existing(self):
        with patch.object(setup, "ALPHA_SHA", sample(self.root)):
            setup.prepare(self.args)
        self.assertFalse(setup.missing(self.root))
        (self.root / setup.ALPHA).unlink()
        self.args.offline = False
        setup.prepare(self.args)

    def test_corrupt(self):
        with self.assertRaisesRegex(ValueError, "hors ligne"):
            setup.prepare(self.args)
        sample(self.root)
        with self.assertRaisesRegex(ValueError, "Empreinte"):
            setup.prepare(self.args)
        self.assertFalse(list(self.root.glob("*.sqlite")))

    def test_transfer(self):
        path = self.root / "clinvar.vcf.gz"
        for headers in ({}, {"Content-Length": "3"}):
            source = io.BytesIO(b"abc")
            source.headers = headers
            with self.assertRaisesRegex(ValueError, "1 Go"):
                setup.transfer(source, path, setup.LIMIT - 2)
            self.assertFalse(path.exists())
        source = io.BytesIO(b"a")
        source.headers = {"Content-Length": "2"}
        with self.assertRaisesRegex(ValueError, "incomplet"):
            setup.transfer(source, path, 0)
        self.assertFalse(path.exists())

    def test_download(self):
        cache = self.root / "cache"
        cache.mkdir()
        self.args.sources = cache
        self.args.offline = False
        digest = sample(self.root)

        def fetch(url, timeout):
            name = next(k for k, v in setup.URLS.items() if v == url)
            body = (self.root / name).read_bytes()
            source = io.BytesIO(body)
            source.headers = {"Content-Length": str(len(body))}
            return source

        with (
            patch("urllib.request.urlopen", side_effect=fetch) as mocked,
            patch.object(setup, "ALPHA_SHA", digest),
        ):
            setup.prepare(self.args)
        self.assertEqual(mocked.call_count, 3)
        self.assertFalse(setup.missing(self.root))

    def test_mask(self):
        with patch.object(setup, "ALPHA_SHA", sample(self.root)):
            setup.prepare(self.args)
        expected = manifest(self.root)
        with (
            patch("acmg_snv.exome_gnomad.manifest", return_value=expected),
            patch("acmg_snv.exome_population.manifest", return_value=expected),
        ):
            self.args.source = self.root
            self.args.indexed = self.args.check = False
            ssd.install(self.args)
            self.args.indexed = True
            ssd.install(self.args)
            self.check_outputs()

    def check_outputs(self):
        base = "chr22:19724087:C:T"
        refs = dict(
            cases=[dict(key=KEY, gene="GJB2", base="HG004", truth="P/LP")],
            groups=dict(HG004={base: "0/1"}, spikes={KEY: "0/1"}),
            collisions=0,
        )
        calls = {k: dict(score=0) for k in (base, KEY)}
        other = snapshot("GeneBe", calls, calls)
        stage = self.root / "external"
        stage.mkdir()
        data = ssd.paired(refs, other, self.root, stage, {})
        for name, known in (("masque", False), ("avec", True)):
            logs = read(stage / f"{name}.json")["meta"]["logs"]
            self.assertTrue(logs["spikes"]["details"][KEY]["clinvar"])
            for log in logs.values():
                self.assertEqual(log["public_index"], known)
                self.assertTrue(log["alpha_index"])
        self.assertEqual(data["masked"]["P/LP"]["n"], 1)
        self.assertTrue((stage / "masque/manques.tsv").exists())
        ssd.landing(self.root, {"external": ssd.summary(data)})


class Cut(TestCase):
    def test_research_slot(self):
        rows = [
            dict(rank=k, category="primary", priority=1, score=None,
                 tie=int(k < 49), allele=str(k), gene="", disease="", mode="")
            for k in range(1, 53)
        ]
        rows[49]["exploratory"] = True
        self.assertEqual(mark_ties(rows), 2)
        tied = [r["rank"] for r in rows if visible(r, "ties")]
        self.assertEqual(tied, [49, 51, 52])
        self.assertEqual(rows[-1]["tie_first"], 49)
        self.assertEqual(rows[-1]["tie_last"], 52)

    def test_bounds(self):
        entries = [
            dict(A="50", A_min="48", A_max="52"),
            dict(A="51", A_min="48", A_max="52"),
            dict(A="", categories="research"),
            dict(A="53", A_min="53", A_max="53"),
        ]
        self.assertEqual(review.limits(entries), dict(
            n=4, hits=1, guaranteed=0, possible=2,
            missed=dict(ex_aequo=1, recherche=1, au_dela=1),
        ))

    def test_no_points(self):
        rows = [
            dict(code=c, status="not_evaluable", reason="Revue.")
            for c in ("PP3", "PM2", "BA1", "BS1")
        ]
        ann = dict(consequence="missense_variant")
        site = dict(group="nfe", group_ac=2, group_an=12000)
        describe(dict(criteria=rows, annotation=ann), site, 0.9)
        self.assertIn("AlphaMissense", rows[0]["reason"])
        self.assertIn("50 000", rows[1]["reason"])
        for row in rows:
            self.assertEqual(row["status"], "not_evaluable")
            self.assertNotIn("points", row)
