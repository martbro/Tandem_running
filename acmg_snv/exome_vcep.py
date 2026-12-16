"""Missense prediction branches pinned to a single released CSpec rule set."""

from .rule_results import number
from .exome_panel import panel_predictions


def matches(report, ann, policy):
    scope = policy["scope"]
    ctx = report["context"]
    if ctx.get("inheritance") != scope["inheritance"]:
        return False
    if ann.get("gene") != scope["gene"] or ctx.get("gene") != scope["gene"]:
        return False
    if ann.get("projection_conflict"):
        return False
    guides = [g for g in report["vcep"]["guidance"] if g["exact"]]
    if len(guides) != 1 or guides[0].get("detail_sha256") != policy["sha256"]:
        return False
    return all(guides[0].get(k) == v for k, v in scope.items())


def qualifying(score, test):
    if score > test.get("upper", 1):
        return False
    if test["operator"] == ">":
        return score > test["threshold"]
    return test["operator"] == ">=" and score >= test["threshold"]


def apply_pp3(report, ann, rows, allowed, policy):
    if not matches(report, ann, policy):
        return
    if "predictors" in policy:
        return panel_predictions(ann, policy, rows, allowed)
    apply_single(ann, rows, allowed, policy)


def apply_single(ann, rows, allowed, policy):
    row = rows["PP3"]
    if row["status"] != "not_evaluable" or ann.get("revel_applicable") is False:
        return
    if any(rows[c]["status"] == "applied" for c in ("PVS1", "BP4")):
        return
    score = number(ann.get("revel"), 0, 1)
    if score is None:
        return
    row["source"] = policy["url"]
    row["reason"] = f"REVEL {score:g} hors des plages PP3 implémentées."
    for test in policy["PP3"]:
        if qualifying(score, test):
            if allowed("PP3", test["strength"]):
                source = ann.get("revel_source") or ann.get("source")
                source = source or "Annotation fournie"
                row.update(
                    status="applied",
                    strength=test["strength"],
                    reason=reason(score, test),
                    origin="precomputed",
                    source=f"{policy['url']} | {source}",
                    evidence_ids=[f"REVEL:{ann['key']}"],
                )
            return


def reason(score, test):
    limit = f"{test['operator']} {test['threshold']:g}"
    if "upper" in test:
        limit += f" et ≤ {test['upper']:g}"
    return f"Faux-sens, REVEL {score:g}, seuil {limit}."
