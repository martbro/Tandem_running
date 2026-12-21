"""Offline Windows workflow. No download or remote annotation step."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from acmg_snv import __version__
from acmg_snv.exome_compare import coverage
from acmg_snv.exome_data import default_folder
from acmg_snv.exome_gnomad import DEFAULT, LATEST, identity, sources
from acmg_snv.exome_population import build, shards
from acmg_snv.exome_setup import missing
from catalogue.exome.validation import digest

from . import exomes, panel_audit, review, tandem
from .common import fingerprint, keys, read, save
from .public import pinned
from .report import report, tsv, validate

SERIES = ("pilot", "external", "exome", "clingen", "clinvar")


def register(commands):
    cmd = commands.add_parser(
        "benchmark-ssd", help="Comparer avec et sans gnomAD"
    )
    cmd.add_argument("--source", type=Path, default=DEFAULT)
    cmd.add_argument("--directory", type=Path, default=default_folder())
    cmd.add_argument("--bench", type=Path, default=Path("D:/bench"))
    cmd.add_argument("-o", "--output", type=Path)
    cmd.add_argument("--indexed", action="store_true", help="Index déjà prêts")
    cmd.add_argument(
        "--check", action="store_true", help="Contrôle sans import"
    )
    cmd.add_argument("--series", choices=SERIES, nargs="+", default=SERIES)
    cmd.set_defaults(run=run)


def inputs(folder, name):
    refs = read(folder / name / "references.json")
    if pinned(refs) != name:
        raise ValueError(f"Cohorte différente pour {name}.")
    other = read(folder / name / "genebe.json")
    metrics = Path(__file__).with_name("results") / (name + ".json")
    if fingerprint(other) != read(metrics)["sources"][1]["sha256"]:
        raise ValueError(f"Instantané GeneBe différent pour {name}.")
    validate(
        other, exomes.variants(refs) if isinstance(refs, dict) else keys(refs)
    )
    return refs, other


def install(args):
    if missing(args.directory):
        print("Index facultatifs manquants. Voir Installer-ressources.cmd.")
    if not args.indexed:
        paths = sources([args.source])
        if identity(paths[0])[0] != LATEST:
            raise ValueError("VCF gnomAD exomes v4.1.1 requis.")
        build(
            argparse.Namespace(
                inputs=paths,
                directory=args.directory,
                check=args.check,
                extract=False,
                require_all=True,
                resume=True,
                replace=False,
            )
        )
        if args.check:
            return
    status = shards(args.directory, LATEST)
    if not coverage(status):
        raise ValueError("Index incomplets ou extraits. Import complet requis.")
    print("Index gnomAD v4.1.1 complets.", flush=True)


def resources(directory):
    indexes = {
        f: digest(directory / f) if (directory / f).is_file() else None
        for f in ("research.sqlite", "alpha.sqlite", "splice.sqlite")
    }
    indexes["gnomad"] = shards(directory, LATEST)
    return indexes


def paired(refs, other, directory, stage, cache):
    def predict(off):
        if isinstance(refs, dict):
            return exomes.local(refs, directory, off, cache)
        return tandem.classify(keys(refs), directory, off)

    before = predict(True)
    after = predict(False)
    before["meta"]["label"] = "Tandem sans index gnomAD local"
    after["meta"]["label"] = "Tandem avec index gnomAD local"
    save(stage / "sans.json", before)
    save(stage / "avec.json", after)
    change = report(stage / "effet", refs, before, after)
    comparison = report(stage / "genebe", refs, after, other)
    if isinstance(refs, list):
        return clinical(stage, refs, before, after, comparison, change)
    audit = review.audit(stage / "genebe", after)
    if not (directory / "research.sqlite").exists():
        return dict(change, audit=audit)
    return dict(change, audit=audit, masked=mask(
        stage, refs, directory, cache, after
    ))


def clinical(stage, refs, before, after, comparison, change):
    criteria_table(stage, before, after)
    review.experts(stage, comparison)
    stats = review.clinical(change["second"])
    if refs and all("met" in r for r in refs):
        stats["clingen"] = panel_audit.compare(refs, after)
    return dict(change, audit=stats)


def mask(stage, refs, directory, cache, after):
    print("Contrôle sans les assertions ClinVar locales", flush=True)
    masked = exomes.local(refs, directory, False, cache, masked=True)
    masked["meta"]["label"] = "Tandem avec gnomAD, ClinVar local masqué"
    save(stage / "masque.json", masked)
    report(stage / "masque", refs, masked, after)
    return review.audit(stage / "masque", masked)


def counts(data):
    meta = data["sources"][1]["resources"]
    if "logs" in meta:
        return {k: v.get("gnomad_hits", 0) for k, v in meta["logs"].items()}
    return meta["hits"]


def summary(data):
    extra = {k: data[k] for k in ("audit", "masked") if k in data}
    return measures(data) | extra


def measures(data):
    if "ranks" in data:
        groups = data["ranks"]["P/LP"]
        return {k: groups[k]["recall"] for k in ("first", "second")}
    return {
        k: {
            m: data[k][m]
            for m in (
                "coverage",
                "positive_recall",
                "benign_recall",
                "proposed",
            )
        }
        for k in ("first", "second")
    }


def run(args):
    output = args.output or args.bench / "ssd"
    studies = {n: inputs(args.bench, n) for n in args.series}
    if not args.check and output.exists():
        raise ValueError(f"Choisir une nouvelle sortie avec -o, {output}")
    install(args)
    if args.check:
        return
    hashes = resources(args.directory)
    cache, results = {}, {}
    output.mkdir(parents=True)
    for name, (refs, other) in studies.items():
        print(f"Comparaison {name}", flush=True)
        with TemporaryDirectory(dir=output) as tmp:
            stage = Path(tmp) / "rapport"
            stage.mkdir()
            data = paired(refs, other, args.directory, stage, cache)
            results[name] = dict(summary(data), gnomad_hits=counts(data))
            stage.rename(output / name)
    if hashes != resources(args.directory):
        raise ValueError("Index modifiés pendant le calcul. Refaire le test.")
    data = dict(version=__version__, resources=hashes, series=results)
    save(output / "bilan.json", data)
    landing(output, results)


def landing(output, results):
    body = [
        "<!doctype html><html lang=fr><meta charset=utf-8>",
        "<title>Tandem · gnomAD</title><h1>Comparaisons hors ligne</h1>",
        "<p>A et B désignent respectivement la première et la deuxième "
        "colonne dans chaque rapport. Le témoin masqué conserve gnomAD et "
        "retire les assertions ClinVar locales pour tous les allèles. "
        "Les rangs sont des priorités de revue, sans portée diagnostique.</p>",
    ]
    for name in results:
        body.extend(links(output, name, results[name]))
    body.append('<p><a href="bilan.json">Mesures et index</a></p></html>')
    path = output / "bilan.html"
    path.write_text("\n".join(body), encoding="utf-8")
    print(f"Rapports disponibles dans {path}", flush=True)


def links(output, name, data):
    yield (
        f"<h2>{name}</h2>"
        f'<a href="{name}/effet/rapport.html">Tandem sans / avec '
        f'index gnomAD</a> · <a href="{name}/genebe/rapport.html">'
        "Tandem avec index / GeneBe</a>"
    )
    yield review.display(name, data)
    if (output / name / "criteres.tsv").exists():
        yield f'<a href="{name}/criteres.tsv">Critères par contexte</a>'
    if (output / name / "experts.tsv").exists():
        yield f' · <a href="{name}/experts.tsv">Accord avec ClinGen</a>'


def criteria_table(stage, before, after):
    docs = [before["meta"]["by_context"], after["meta"]["by_context"]]
    codes = sorted(set(docs[0]) | set(docs[1]))
    rows = []
    for code in codes:
        a, b = [d.get(code, {}) for d in docs]
        for state in sorted(set(a) | set(b)):
            left, right = a.get(state, 0), b.get(state, 0)
            rows.append([code, state, left, right, right - left])
    tsv(
        stage / "criteres.tsv",
        "critere statut sans_index avec_index delta",
        rows,
    )
