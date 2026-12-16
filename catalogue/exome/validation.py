"""One-time GIAB setup and offline, paired missense evaluation."""

import csv
import hashlib
import json
import shutil
import sqlite3
import tempfile
import urllib.request
from contextlib import closing
from pathlib import Path

from acmg_snv import __version__
from acmg_snv.exome import analyze
from acmg_snv.exome_compare import coverage
from acmg_snv.exome_gnomad import LATEST, release
from acmg_snv.exome_input import Allele
from acmg_snv.exome_population import inventory
from acmg_snv.exome_vep import apply
from acmg_snv.model import Variant
from catalogue.exome.audit_missense import audit
from catalogue.exome.benchmark import background, intervals
from catalogue.exome.compare_missense import NAMES, read_labels, trial
from catalogue.exome.masked import Blind, MaskedResources, write_vcf

DATA = Path(__file__).parent
TARGETS = DATA / "missense-0.13.0.json"
SHA = "711e7694d0518c73276543b442c261bfdaaec77628ad0260acb70de291c69303"


NEW = DATA / "missense-0.14.0.json"
NEW_SHA = "d27c4e20571d65c87464e9a283365d9b338e40cc9cec34476d09f2d73e231910"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sources():
    with (DATA / "giab.tsv").open(encoding="ascii") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        return {r["fond"]: r for r in rows if r["fond"] in NAMES}


def checked(path, expected):
    if not path.is_file() or digest(path) != expected:
        raise ValueError(f"Fichier absent ou empreinte incorrecte, {path}")
    return path


def download(args):
    folder = Path(args.directory) / "giab"
    folder.mkdir(exist_ok=True, parents=True)
    for name, row in sources().items():
        target = folder / (name + ".vcf.gz")
        if not target.exists():
            print(f"Téléchargement de {name}", flush=True)
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                stage = Path(tmp) / target.name
                with (
                    urllib.request.urlopen(row["url"], timeout=180) as src,
                    stage.open("wb") as out,
                ):
                    shutil.copyfileobj(src, out)
                checked(stage, row["sha256"]).replace(target)
        print(checked(target, row["sha256"]), flush=True)


class Standard(MaskedResources):
    """Keep installed optional splice predictions out of both arms."""

    def __init__(self, *args):
        super().__init__(*args)
        if self.splice:
            self.splice.close()
            self.splice = None


class Control(Standard):
    hide_frequency = True


class Masked(Blind):
    def classify(self, variant, *args, **kwargs):
        result = super().classify(variant)
        for report in result["disease_reports"]:
            apply(report["annotation"], kwargs.get("local_site"))
        return result


def inputs(folder, giab, labels):
    index = intervals()
    for name, source in sources().items():
        path = checked(giab / (name + ".vcf.gz"), source["sha256"])
        background(path, index, folder / f"{name}.vcf")
    cases = {}
    for gene, a, b in labels:
        for key in (a, b):
            v = Variant.parse(key)
            variant = Allele(v.chrom, v.pos, v.ref, v.alt)
            cases[key] = (variant, "0/1", gene, [], [])
    write_vcf(folder, cases)


def annotate(folder, out, directory, provider, expected):
    stats = {}
    with closing(Masked()) as engine:
        if engine.resources or engine.evidence.db:
            raise ValueError("Évaluation masquée sans manifeste requise.")
        for name in (*NAMES, "spikes"):
            print(f"{out.name} · {name}", flush=True)
            with (
                (folder / f"{name}.vcf").open() as stream,
                closing(sqlite3.connect(out / f"{name}.db")) as db,
            ):
                run = analyze(
                    db, engine, stream, {"directory": directory},
                    provider=provider,
                )
            if run["gnomad"] != expected:
                raise ValueError("Index modifiés pendant le calcul.")
            stats[name] = run.get("gnomad_hits", 0)
    return stats


def resources(directory, partial):
    status = inventory(directory)
    if not partial and (
        status["release"] != release(LATEST) or not coverage(status)
    ):
        raise ValueError("Les 24 index complets gnomAD v4.1.1 sont requis.")
    if partial and status["files"]:
        raise ValueError("Le témoin seul exige un dossier sans index gnomAD.")
    return {
        "gnomad": status,
        "alpha_sha256": digest(directory / "alpha.sqlite"),
        "targets_sha256": SHA,
        "giab": {k: v["sha256"] for k, v in sources().items()},
        "version": __version__,
    }


def compare(args, directory, folder):
    old = args.series == "013"
    path, sha = (TARGETS, SHA) if old else (NEW, NEW_SHA)
    labels = read_labels(checked(path, sha))
    result = resources(directory, args.no_gnomad)
    result.update(targets_sha256=sha, series=args.series)
    giab = Path(args.giab) if args.giab else directory / "giab"
    inputs(folder, giab, labels)
    runs = {"without": Control}
    if not args.no_gnomad:
        runs["with"] = Standard
    for name, provider in runs.items():
        out = folder / name
        out.mkdir()
        counts = annotate(folder, out, directory, provider, result["gnomad"])
        result[name] = trial(out, labels)
        if not old:
            result[name]["window_test"] = trial(out, labels, True)
        result[name]["gnomad_hits"] = counts
        if args.audit:
            result[name]["missed"] = list(audit(out, labels))
    if digest(directory / "alpha.sqlite") != result["alpha_sha256"]:
        raise ValueError("AlphaMissense modifié pendant le calcul.")
    return result


def run(args):
    output = Path(args.output)
    if output.exists():
        raise ValueError("Choisir un nouveau fichier de résultats.")
    output.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        result = compare(args, Path(args.directory), Path(tmp))
        with output.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    print(output)
