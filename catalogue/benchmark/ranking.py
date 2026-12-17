"""One vote per distinct coding SNV, with a predeclared tie rule."""

from bisect import bisect_left
from math import ceil, isfinite

from acmg_snv.exome_research import positions, selection, shifted

from .common import fingerprint
from .metrics import paired, rate

BUDGETS = (10, 20, 50, 60, 100)


def order(snapshot, name, key):
    record = snapshot["calls"][key]
    if snapshot["tool"] == "Tandem rank":
        score = record[name]
        if score is None:
            return
    else:
        value = record.get("score")
        if not isinstance(value, (int, float)) or not isfinite(value):
            raise ValueError(f"Score GeneBe absent pour {key}")
        score = [value]
    return (*(-x for x in score), fingerprint(key))


def ranks(study, snapshot, bounds=None):
    if snapshot["tool"] == "Tandem rank":
        if fingerprint(study) != snapshot["meta"]["study"]:
            raise ValueError("Changement de fonds ou de cibles.")
    backgrounds = {}
    for name, calls in study["groups"].items():
        if name != "spikes":
            scores = (order(snapshot, name, k) for k in calls)
            backgrounds[name] = sorted(s for s in scores if s is not None)
    logs = snapshot.get("meta", {}).get("logs", {})
    return {
        r["key"]: locate(snapshot, logs, r, backgrounds[r["base"]], bounds)
        for r in study["cases"]
    }


def locate(snapshot, logs, row, base, bounds):
    key = row["key"]
    score = order(snapshot, "spikes", key)
    pool = logs.get(row["base"], {}).get("exploratory", {}).copy()
    spike = logs.get("spikes", {}).get("exploratory", {}).get(key)
    if spike:
        pool[key] = spike
    chosen = selection(pool)
    slots = positions(len(base) + int(bool(score)), len(chosen))
    if key in chosen:
        rank = slots[chosen.index(key)]
        if bounds is not None:
            bounds[key] = [rank, rank]
        return rank
    if not score:
        return None
    if bounds is not None:
        bounds[key] = [
            shifted(1 + bisect_left(base, (*score[:-1], end)), slots)
            for end in ("", "~")
        ]
    return shifted(1 + bisect_left(base, score), slots)


def success(rank, k):
    return rank is not None and rank <= k


def measures(values):
    n = len(values)
    ranks = sorted(r for r in values if r)
    k = ceil(0.95 * n)
    return dict(
        n=n,
        unranked=n - len(ranks),
        k95=ranks[k - 1] if 0 < k <= len(ranks) else None,
        recall={
            str(i): rate(sum(success(r, i) for r in values), n) for i in BUDGETS
        },
    )


def performance(cases, left, right):
    result = {}
    for truth in sorted({r["truth"] for r in cases}):
        keys = [r["key"] for r in cases if r["truth"] == truth]
        section = {"first": measures([left[k] for k in keys])}
        if right:
            section["second"] = measures([right[k] for k in keys])
            section["paired"] = {
                str(i): paired(
                    (success(left[k], i), success(right[k], i)) for k in keys
                )
                for i in BUDGETS
            }
        result[truth] = section
    return result
