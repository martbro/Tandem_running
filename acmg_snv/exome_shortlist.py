"""Bounded secondary review, independent of clinical evidence weights."""

from .exome_panel import alpha_score, value
from .exome_rank import unpack
from .exome_windows import explain
from .rule_prediction import missense_tool

EXCLUDE = {"BP4", "BS3", "BA1", "BS1", "BP1", "PVS1"}


def measurements(row):
    ann = row["annotation"]
    ctx = row["context"]
    alpha = alpha_score(ann, row["observations"])
    model = missense_tool(ann, dict(ctx, missense_predictor="revel"))
    revel = value(ann, "revel") if model else None
    return alpha, revel


def support(alpha, revel, region):
    a = alpha if alpha is not None else -1
    r = revel if revel is not None else -1
    if (a >= 0.564 and 0 <= r <= 0.29) or (r >= 0.644 and 0 <= a <= 0.169):
        return 0
    if a >= 0.792 or r >= 0.773:
        return 3
    if a >= 0.564 or r >= 0.644:
        return 2
    if region and (a > 0.34 or r > 0.29):
        return 1
    return 0


def eligible(row, applied):
    if "missense_variant" not in row["effect"].split("&"):
        return False
    if row["quality"] or row["annotation"].get("projection_conflict"):
        return False
    if applied & EXCLUDE or row["priority"] < 0:
        return False
    weights = row["weights"]
    blocked = (
        "fréquent", "FAF_AD", "FAF_AR", "FAF_XLD", "FAF_XLR", "assertion"
    )
    return not any(weights.get(k, 0) < 0 for k in blocked)


def predictions(row, window_test):
    alpha, revel = measurements(row)
    window = None
    if window_test and alpha is None:
        window = row["observations"].get("alpha_window")
    if window and window["score"] >= 0.792:
        alpha = window["score"]
    return alpha, revel, window


def evidence(row, window_test=False):
    applied = {c["code"] for c in row["criteria"] if c["status"] == "applied"}
    if not eligible(row, applied):
        return
    alpha, revel, window = predictions(row, window_test)
    region = row["observations"].get("missense_reason") or ""
    level = support(alpha, revel, region)
    if not level and "PS3" not in applied:
        return
    reasons = ["PS3 retenu"] if "PS3" in applied else []
    if alpha is not None:
        reasons.append(explain(window) or f"AlphaMissense {alpha:g}")
    if revel is not None:
        reasons.append(f"REVEL {revel:g}")
    if region:
        reasons.append(region)
    key = (
        -int("PS3" in applied), -level, -int(bool(region)),
        -row["priority"], -max(alpha or 0, revel or 0),
        row["allele"], row["gene"], row["disease"], row["mode"],
    )
    return key, " · ".join(reasons)


def candidates(db, window_test=False):
    query = "SELECT payload FROM candidates WHERE category='primary'"
    for (blob,) in db.execute(query):
        row = unpack(blob)
        hit = evidence(row, window_test)
        if hit:
            key, reason = hit
            yield key, dict(
                allele=row["allele"], gene=row["gene"], mode=row["mode"],
                disease=row["disease"], partner="", phase="", bonus=0,
                priority=row["priority"], tie=row["tie"], score=row["score"],
                category="missense", review_reason=reason,
            )


def select(items, main, cut=50, limit=10):
    seen = {
        a for r in main if r["category"] == "primary" and r["rank"] <= cut
        for a in (r["allele"], r["partner"])
    }
    result = []
    for _, row in sorted(items, key=lambda x: x[0]):
        if row["allele"] in seen:
            continue
        if len(result) >= limit:
            break
        seen.add(row["allele"])
        result.append(dict(row, rank=len(result) + 1))
    return result


def supplement(db, main, cut=50):
    return select(candidates(db), main, cut)
