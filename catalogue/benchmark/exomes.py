"""Public GIAB coding backgrounds and one SNV at a time, no HPO or pairs."""

import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from acmg_snv.annotations import readonly_db
from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_input import alleles, parse_options
from catalogue.exome.pair_trial import choose
from catalogue.exome.replay import site
from catalogue.exome.validation import (
    NAMES,
    NEW,
    NEW_SHA,
    checked,
    inputs,
    read_labels,
    resources,
    write_vcf,
)

from .common import allele, fingerprint, snapshot


def background(path):
    variants = {}
    occupied = set()
    with path.open() as stream:
        for a, calls, *_ in alleles(stream, parse_options({}), Counter()):
            occupied.add(site(a.key))
            if a.kind == "SNV":
                variants[a.key] = "1/1" if calls[0]["copies"] == 2 else "0/1"
    return variants, occupied


def build(giab):
    pairs = read_labels(checked(NEW, NEW_SHA))
    groups, occupied = {}, {}
    with TemporaryDirectory() as work:
        inputs(Path(work), giab, pairs)
        for name in NAMES:
            path = Path(work) / f"{name}.vcf"
            groups[name], occupied[name] = background(path)
    cases = []
    for gene, a, b in pairs:
        name = choose([a, b], occupied)
        if name:
            for k, truth in [(a, "P/LP"), (b, "B/LB")]:
                cases.append(dict(key=k, gene=gene, truth=truth, base=name))
    groups["spikes"] = {r["key"]: "0/1" for r in cases}
    return dict(
        cases=cases, groups=groups, collisions=len(pairs) - len(cases) // 2
    )


def variants(study):
    return sorted(set().union(*study["groups"].values()), key=fingerprint)


def score(db):
    result = {}
    query = """SELECT allele,priority,tie,base FROM candidates
               WHERE category='primary'"""
    for key, priority, tie, base in db.execute(query):
        rank = [priority, tie, base or 0]
        if key not in result or rank > result[key]:
            result[key] = rank
    return result


def details(db, directory, calls):
    info = {}
    for key, category in db.execute("SELECT allele,category FROM candidates"):
        info.setdefault(key, set()).add(category)
    path = directory / "research.sqlite"
    known = {}
    if path.exists():
        with closing(readonly_db(path)) as lookup:
            sql = "SELECT 1 FROM cv WHERE allele=?"
            known = {
                k: bool(lookup.execute(sql, (k,)).fetchone()) for k in calls
            }
    return {
        k: dict(clinvar=known.get(k), categories=sorted(info.get(k, [])))
        for k in calls
    }


def analyze_group(engine, calls, directory, expected, targets=False):
    with TemporaryDirectory() as work:
        path = Path(work)
        rows = {k: (allele(k), gt, None, [], []) for k, gt in calls.items()}
        write_vcf(path, rows)
        with (
            (path / "spikes.vcf").open() as stream,
            closing(sqlite3.connect(path / "scores.db")) as db,
        ):
            stats = analyze(db, engine, stream, dict(directory=directory))
            if stats["gnomad"] != expected:
                raise ValueError("Index gnomAD modifiés pendant le calcul.")
            if targets:
                stats["details"] = details(db, directory, calls)
            return score(db), stats


def local(study, directory, no_gnomad):
    meta = resources(directory, no_gnomad)
    meta.update(
        targets_sha256=fingerprint(study["cases"]), study=fingerprint(study)
    )
    results, logs = {}, {}
    with closing(Classifier()) as engine:
        if engine.resources:
            raise ValueError("Manifeste privé interdit.")
        for name, calls in study["groups"].items():
            print(name, flush=True)
            result, logs[name] = analyze_group(
                engine, calls, directory, meta["gnomad"], name == "spikes"
            )
            for key in calls:
                results.setdefault(key, {})[name] = result.get(key)
    return snapshot("Tandem rank", variants(study), results, logs=logs, **meta)


def verified(study):
    expected = (
        "85039aa048bf9b9eeec3b29d211b8abdb5264044da8226c03640eaccc2365e02"
    )
    if fingerprint(study) != expected:
        raise ValueError("Seuls les fonds publics et cibles figés sont admis.")
    return variants(study)
