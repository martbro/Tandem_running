"""Run unmodified local variant classification without passing the labels."""

from contextlib import closing

from acmg_snv import __version__
from acmg_snv.engine import Classifier
from acmg_snv.exome_population import Population, annotation
from acmg_snv.model import Variant

from .common import allele, snapshot


def decision(report):
    ctx = report["context"]
    applied = {
        r["code"]: r["strength"]
        for r in report["criteria"]
        if r["status"] == "applied"
    }
    return dict(
        prediction=report["classification"],
        status=report["status"],
        provisional=report.get("provisional_classification"),
        criteria=applied,
        score=report["score"],
        gene=ctx.get("gene"),
        transcript=ctx.get("transcript"),
        disease=ctx.get("disease"),
        mode=ctx.get("inheritance"),
        effect=(report["annotation"] or {}).get("consequence"),
    )


def resolve(report):
    if "disease_reports" not in report:
        return decision(report)
    choices = list(map(decision, report["disease_reports"]))
    result = dict(status="multiple_contexts", contexts=choices)
    for field in ("prediction", "criteria", "transcript", "gene", "effect"):
        first = choices[0][field]
        same = all(r[field] == first for r in choices)
        result[field] = first if same else None
    return result


def predict(engine, key, pop):
    if allele(key).kind != "SNV":
        return dict(status="screening_only", prediction=None, criteria=None)
    v = Variant.parse(key)
    site = pop.lookup(v) if pop else None
    return resolve(
        engine.classify(
            v,
            {},
            local_population=annotation(site),
            local_site=site,
        )
    )


def classify(variants, directory=None):
    pop = Population(directory) if directory else None
    try:
        with closing(Classifier()) as engine:
            if engine.resources:
                raise ValueError("Lancer sans manifeste de ressources privé.")
            calls = {k: predict(engine, k, pop) for k in variants}
            return snapshot(
                "Tandem",
                variants,
                calls,
                version=__version__,
                gnomad=pop.status if pop else None,
            )
    finally:
        if pop:
            pop.close()
