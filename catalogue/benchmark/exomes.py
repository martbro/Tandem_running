"""Public GIAB coding backgrounds and one SNV at a time, no HPO or pairs."""

import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from acmg_snv import __version__
from acmg_snv.annotations import readonly_db
from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_compare import coverage
from acmg_snv.exome_data import Research
from acmg_snv.exome_gnomad import LATEST, release
from acmg_snv.exome_input import alleles, parse_options
from acmg_snv.exome_population import inventory
from acmg_snv.exome_rank import unpack
from acmg_snv.exome_research import eligible
from catalogue.exome.pair_trial import choose
from catalogue.exome.replay import site
from catalogue.exome.validation import (
    NAMES,
    NEW,
    NEW_SHA,
    checked,
    digest,
    inputs,
    read_labels,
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


def signals(row, category):
    fields = (
        "gene disease mode transcript effect protein priority weights "
        "tie score status"
    )
    detail = {k: row.get(k) for k in fields.split()}
    obs = row["observations"]
    ann = row.get("annotation") or {}
    return dict(
        detail, category=category, gnomad_pass=bool(obs.get("gnomad")),
        alpha_available=any(
            v is not None for v in (obs.get("alpha"), ann.get("alphamissense"))
        ),
        spliceai_available=ann.get("spliceai") is not None,
        revel_available=ann.get("revel") is not None,
        criteria={
            r["code"]: r["strength"] for r in row["criteria"]
            if r["status"] == "applied"
        },
    )


def details(db, directory, calls):
    info, selected = {}, {}
    sql = """SELECT allele,category,payload FROM candidates
             ORDER BY category='primary' DESC,priority DESC,tie DESC,
             COALESCE(base,0) DESC,gene,disease,mode"""
    for key, category, payload in db.execute(sql):
        info.setdefault(key, set()).add(category)
        if key not in selected:
            selected[key] = signals(unpack(payload), category)
    path = directory / "research.sqlite"
    known = {}
    if path.exists():
        with closing(readonly_db(path)) as lookup:
            sql = "SELECT 1 FROM cv WHERE allele=?"
            known = {
                k: bool(lookup.execute(sql, (k,)).fetchone()) for k in calls
            }
    return {
        k: dict(
            clinvar=known.get(k), categories=sorted(info.get(k, [])),
            selected=selected.get(k),
        )
        for k in calls
    }


def provider_for(off, masked):
    class Control(Research):
        def __init__(self, *args):
            super().__init__(*args)
            if off:
                self.hide_frequency = True
                self.population.lookup = lambda a: None
            if masked and self.db:
                self.db.close()
                self.db = None

    return Control


def analyze_group(engine, calls, directory, expected, targets, provider):
    with TemporaryDirectory() as work:
        path = Path(work)
        rows = {k: (allele(k), gt, None, [], []) for k, gt in calls.items()}
        write_vcf(path, rows)
        with (
            (path / "spikes.vcf").open() as stream,
            closing(sqlite3.connect(path / "scores.db")) as db,
        ):
            stats = analyze(
                db, engine, stream, dict(directory=directory), provider=provider
            )
            if stats["gnomad"] != expected:
                raise ValueError("Index gnomAD modifiés pendant le calcul.")
            stats["exploratory"] = eligible(db, unpack)
            if targets:
                stats["details"] = details(db, directory, calls)
            return score(db), stats


def metadata(study, directory, off):
    status = inventory(directory)
    if not off and (
        status["release"] != release(LATEST) or not coverage(status)
    ):
        raise ValueError("Les 24 index complets gnomAD v4.1.1 sont requis.")
    alpha = directory / "alpha.sqlite"
    return dict(
        gnomad=status,
        population_disabled=off,
        alpha_sha256=digest(alpha) if alpha.is_file() else None,
        version=__version__,
        targets_sha256=fingerprint(study["cases"]),
        study=fingerprint(study),
    )


def local(study, directory, no_gnomad, cache=None, *, masked=False):
    meta = metadata(study, directory, no_gnomad)
    if masked:
        meta["clinvar_masked"] = True
    cache = {} if cache is None else cache
    results, logs = {}, {}
    provider = provider_for(no_gnomad, masked)
    with closing(Classifier()) as engine:
        if engine.resources:
            raise ValueError("Manifeste privé interdit.")
        for name, calls in study["groups"].items():
            print(name, flush=True)
            key = fingerprint([
                name, calls, no_gnomad, masked, meta["gnomad"], str(directory)
            ])
            if key not in cache:
                cache[key] = analyze_group(
                    engine, calls, directory, meta["gnomad"],
                    name == "spikes", provider,
                )
            result, logs[name] = cache[key]
            for code in calls:
                results.setdefault(code, {})[name] = result.get(code)
    return snapshot("Tandem rank", variants(study), results, logs=logs, **meta)


def verified(study):
    expected = (
        "85039aa048bf9b9eeec3b29d211b8abdb5264044da8226c03640eaccc2365e02"
    )
    if fingerprint(study) != expected:
        raise ValueError("Seuls les fonds publics et cibles figés sont admis.")
    return variants(study)
