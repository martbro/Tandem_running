"""Portable exome commands."""

import gzip
import json
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

from .exome_compare import paired
from .exome_hpo import install as install_hpo
from .exome_data import default_folder, setup
from .exome_population import build as build_population
from .exome_predict import install as install_alpha
from .exome_rank import (
    details,
    export_pairs,
    mark_ties,
    ranked_cases,
    summary,
    tabular,
    unpack,
)
from .exome_splice import install as install_splice
from .exome_shortlist import supplement


def annotated(db, rows):
    pairs = {}
    for row in rows:
        if row["partner"]:
            for v in details(db, row):
                key = tuple(v[k] for k in ("allele", "gene", "disease", "mode"))
                pairs[key] = v
    for *key, blob in db.execute(
        "SELECT allele,gene,disease,mode,payload FROM candidates"
    ):
        yield pairs.get(tuple(key)) or unpack(blob)


def export(db, path, stats, options):
    rows = list(ranked_cases(db))
    export_pairs(db, path)
    n, m = options["top"], options["extra"]
    stats["tied_outside"] = mark_ties(rows, n + m)
    short = [
        r for r in rows if r["category"] == "primary" and r["rank"] <= n + m
    ]
    extra = supplement(db, rows, n + m)
    stats["missense_extra"] = len(extra)
    stats["exploratory"] = sum(bool(r.get("exploratory")) for r in rows)
    exports = [("revue", short), ("complet", rows), ("faux_sens", extra)]
    for name, entries in exports:
        with (path / f"{name}.tsv").open(
            "w", encoding="utf-8-sig", newline=""
        ) as out:
            tabular(out, (summary(db, r) for r in entries))
    with gzip.open(path / "criteres.jsonl.gz", "wt", encoding="utf-8") as out:
        for variant in annotated(db, rows):
            out.write(json.dumps(variant, ensure_ascii=False) + "\n")
    stats["primary"] = sum(r["category"] == "primary" for r in rows)
    stats["top"] = min(n, len(short))
    stats["additional"] = len(short) - stats["top"]
    with (path / "bilan.json").open("w", encoding="utf-8") as f:
        json.dump(stats, f, indent=2, ensure_ascii=False)


def run(args):
    from .cli import _classifier, _input

    out = Path(args.output)
    if out.exists():
        raise ValueError(f"Le dossier de sortie existe déjà ({out}).")
    settings = vars(args).copy()
    if args.ped:
        settings["ped"] = Path(args.ped).read_text(encoding="utf-8-sig")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        with (
            _classifier(args) as engine,
            _input(args.input) as stream,
            closing(sqlite3.connect(Path(tmp) / "temp.db")) as db,
        ):
            stats = paired(db, engine, stream, settings, stage)
            export(db, stage, stats, settings)
        stage.rename(out)
    print(json.dumps(stats, ensure_ascii=False))


def population_installers(sub):
    splice = sub.add_parser("index-splice", help="Importer SpliceAI GRCh38")
    splice.add_argument("inputs", nargs="+", help="VCF de scores")
    splice.add_argument("--directory", default=default_folder())
    splice.set_defaults(run=install_splice)
    pop = sub.add_parser(
        "index-population", help="Indexer les VCF locaux gnomAD"
    )
    pop.add_argument("inputs", nargs="*", help="VCF v4.1 ou v4.1.1, dossier")
    pop.add_argument("--check", action="store_true", help="Noms et tailles")
    pop.add_argument("--require-all", action="store_true", help="Exiger 24 VCF")
    pop.add_argument("--directory", default=default_folder())
    choice = pop.add_mutually_exclusive_group()
    choice.add_argument("--replace", action="store_true")
    choice.add_argument(
        "--resume", action="store_true", help="Reprendre l’import"
    )
    pop.add_argument("--extract", action="store_true", help="Extraits partiels")
    pop.set_defaults(run=build_population)


def installers(sub):
    from .exome_setup import register

    register(sub)
    population_installers(sub)
    hpo = sub.add_parser("index-hpo", help="Préparer la similarité HPO")
    hpo.add_argument("--directory", default=default_folder())
    hpo.add_argument("--ontology", help="Fichier hp.obo local")
    hpo.set_defaults(run=install_hpo)
    install = sub.add_parser("setup-exome", help="Préparer ClinVar et HPO")
    install.add_argument("--directory", default=default_folder())
    install.add_argument("--hpo", help="genes_to_phenotype.txt local")
    install.add_argument("--clinvar", help="clinvar.vcf.gz GRCh38 local")
    install.set_defaults(run=setup)
    alpha = sub.add_parser("index-alpha", help="Indexer AlphaMissense hg38")
    alpha.add_argument("input")
    alpha.add_argument("--directory", default=default_folder())
    alpha.set_defaults(run=lambda x: install_alpha(x.input, x.directory))


def validation(sub):
    def execute(args):
        from catalogue.exome.validation import download, run

        return download(args) if args.prepare_giab else run(args)

    setup = sub.add_parser("setup-validation", help="Préparer HG004 et HG006")
    setup.add_argument("--directory", default=default_folder())
    setup.set_defaults(run=execute, prepare_giab=True)
    cmd = sub.add_parser("validate-missense", help="Tester les faux-sens")
    cmd.add_argument("--directory", default=default_folder())
    cmd.add_argument("--giab", help="Dossier contenant HG004 et HG006")
    cmd.add_argument("-o", "--output", required=True)
    cmd.add_argument("--audit", action="store_true", help="Cibles manquées")
    cmd.add_argument("--series", choices=("013", "014"), default="014")
    cmd.add_argument("--no-gnomad", action="store_true", help="Témoin seul")
    cmd.set_defaults(run=execute, prepare_giab=False)


def commands(sub, resources, nonnegative):
    from catalogue.benchmark.ssd import register

    register(sub)
    installers(sub)
    validation(sub)
    cmd = sub.add_parser("exome", help="Trier les hypothèses du proposant")
    resources(cmd)
    cmd.add_argument("input", help="VCF GRCh38 mono ou multi-échantillon")
    cmd.add_argument("-o", "--output", required=True, help="Nouveau dossier")
    cmd.add_argument("--directory", default=default_folder())
    for key in ("sample", "father", "mother", "ped", "internal"):
        cmd.add_argument("--" + key)
    for key in ("hpo", "panel", "secondary"):
        cmd.add_argument(
            "--" + key, default="", help="Liste séparée par virgules"
        )
    thresholds(cmd, nonnegative)
    cmd.set_defaults(run=run)


def thresholds(cmd, nonnegative):
    for key, value in (
        ("min-dp", 10),
        ("min-gq", 20),
        ("top", 20),
        ("extra", 30),
    ):
        cmd.add_argument("--" + key, type=nonnegative, default=value)
    cmd.add_argument("--mosaic", type=float, default=0.2)
    cmd.add_argument(
        "--compare-population",
        action="store_true",
        help="Mesurer le changement de rang dû à l’index gnomAD",
    )
