"""Partial ClinGen missense profiles with per-predictor applicability."""

import operator

from .rule_results import number

OPS = {">=": operator.ge, "<=": operator.le, ">": operator.gt, "<": operator.lt}
LABELS = {
    "revel": "REVEL", "alphamissense": "AlphaMissense",
    "cadd_phred": "CADD PHRED", "spliceai": "SpliceAI",
}


def value(ann, name):
    if ann.get(name + "_applicable") is False:
        return None
    return number(ann.get(name), 0, 99 if name == "cadd_phred" else 1)


def alpha_score(ann, observations):
    if ann.get("alphamissense_applicable") is False:
        return None
    if ann.get("alphamissense") is not None:
        return value(ann, "alphamissense")
    return number(observations.get("alpha"), 0, 1)


def check(ann, name, test):
    score = value(ann, name)
    op, limit, *upper = test
    if score is None or not OPS[op](score, limit):
        return
    if upper and score > upper[0]:
        return
    reason = f"{LABELS[name]} {score:g} {op} {limit:g}"
    if upper:
        reason += f" et ≤ {upper[0]:g}"
    return reason


def splice_guard(ann, gene):
    score = value(ann, "spliceai")
    if score is None or score > (0.20 if gene == "RUNX1" else 0.1):
        return False
    if gene == "PAH" and score >= 0.1:
        return False
    if ann.get("spliceai_complete") is False:
        return False
    if ann.get("splice_effect_predicted"):
        return False
    if ann.get("spliceai_source") == "VEP INFO/CSQ":
        return ann.get("spliceai_complete") is True
    return True


def result(ann, policy, test, passed):
    sources = [policy["url"]]
    for name in passed:
        source = ann.get(name + "_source") or ann.get("source")
        sources.append(source or "Annotation fournie")
    reason = "Faux-sens · " + " · ".join(passed.values())
    if test["minimum"] < len(test["tests"]):
        reason += f" · {test['minimum']} prédicteurs requis sur 3."
    return dict(
        status="applied", origin="precomputed", strength=test["strength"],
        source=" | ".join(dict.fromkeys(sources)), reason=reason,
        evidence_ids=[f"{LABELS[k]}:{ann['key']}" for k in passed],
    )


def evaluate(ann, policy, code, row, allowed):
    if row["status"] != "not_evaluable":
        return
    tests = policy["predictors"][code]
    if not tests:
        return
    row["source"] = policy["url"]
    row["reason"] = "Seuils non atteints ou mesures incomplètes pour ce panel."
    for test in tests:
        passed = {
            k: text for k, spec in test["tests"].items()
            if (text := check(ann, k, spec))
        }
        if len(passed) < test["minimum"]:
            continue
        if code == "BP4":
            if not splice_guard(ann, ann["gene"]):
                row["reason"] = "Effet d’épissage à exclure avant BP4."
                return
            passed.setdefault("spliceai", f"SpliceAI {ann['spliceai']:g}")
        if allowed(code, test["strength"]):
            row.update(result(ann, policy, test, passed))
        return


def panel_predictions(ann, policy, rows, allowed):
    if any(rows[c]["status"] == "applied" for c in ("PP3", "BP4", "PVS1")):
        return
    if (ann.get("lof") or {}).get("rna_confirmed"):
        return
    evaluate(ann, policy, "PP3", rows["PP3"], allowed)
    if rows["PP3"]["status"] != "applied":
        evaluate(ann, policy, "BP4", rows["BP4"], allowed)
