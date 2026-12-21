"""Run unmodified local variant classification without passing the labels."""

from collections import Counter
from contextlib import closing

from acmg_snv import __version__
from acmg_snv.exome_local import InstalledClassifier
from acmg_snv.model import Variant

from .common import allele, snapshot


def decision(report):
    ctx = report["context"]
    pvs = next((r for r in report["criteria"] if r["code"] == "PVS1"), {})
    applied = {
        r["code"]: r["strength"]
        for r in report["criteria"]
        if r["status"] == "applied"
    }
    return dict(
        prediction=report["classification"],
        splice_state=pvs.get("splice_prediction", {}).get("state"),
        status=report["status"],
        provisional=report.get("provisional_classification"),
        criteria=applied,
        panel_suspended={
            r["code"]: r["proposed_strength"] for r in report["criteria"]
            if r.get("panel_suspended") and r["status"] == "not_evaluable"
        },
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


def tally(raw, counts):
    for report in raw.get("disease_reports", [raw]):
        for row in report["criteria"]:
            counter = counts.setdefault(row["code"], Counter())
            counter[row["status"]] += 1
            if row.get("proposed_strength"):
                counter["proposed"] += 1


def predict(engine, key, counts):
    if allele(key).kind != "SNV":
        return dict(status="screening_only", prediction=None, criteria=None)
    raw = engine.classify(Variant.parse(key), {})
    tally(raw, counts)
    result = resolve(raw)
    if "local_index" in raw:
        result["gnomad_hit"] = raw["local_index"]["matched"]
    return result


def classify(variants, directory=None, without_population=False):
    engine = InstalledClassifier(
        directory, without_population=without_population
    )
    with closing(engine):
        if engine.resources:
            raise ValueError("Lancer sans manifeste de ressources privé.")
        counts = {}
        calls = {k: predict(engine, k, counts) for k in variants}
        data = engine.installed
        status = (
            data.population.status if data and not without_population else None
        )
        return snapshot(
            "Tandem",
            variants,
            calls,
            version=__version__,
            by_context=counts,
            gnomad=status,
            hits=sum(bool(r.get("gnomad_hit")) for r in calls.values()),
        )
