"""Conservative frequency weights for review only, never ACMG criteria."""

from .rule_results import number

# Experimental cutoffs on the lower confidence bound, not raw AF.
LIMITS = {
    "AD": (0.001, -1),
    "XLD": (0.001, -1),
    "AR": (0.005, -0.5),
    "XLR": (0.005, -0.5),
}


def protected(report, data):
    ctx = report["context"]
    if ctx.get("ba1_exception") or ctx.get("high_penetrance") is False:
        return True
    if (report.get("score") or 0) > 0:
        return True
    if any(
        c.get("status") == "applied"
        and (c["code"].startswith("P") or c["code"] in {"BA1", "BS1"})
        for c in report["criteria"]
    ):
        return True
    if any(
        "hearing-loss-frequency-exception" in c.get("evidence_ids", [])
        for c in report["criteria"]
    ):
        return True
    labels = [r[1] for r in data["public"]]
    labels.append((data.get("internal") or {}).get("class") or "")
    return any(
        s in {"P", "LP"} or "pathogenic" in (s or "").lower() for s in labels
    )


def qualified(site):
    faf = number(site.get("faf"), 0, 1)
    an = site.get("faf_an")
    if faf is None or type(an) is not int or an < 10_000:
        return False
    return bool(site.get("faf_group"))


def adjustment(report, data, common):
    if protected(report, data):
        return {}
    if common:
        return {"fréquent": -4}
    mode = report["context"].get("inheritance")
    site = data.get("gnomad") or {}
    if mode not in LIMITS or not qualified(site):
        return {}
    limit, weight = LIMITS[mode]
    if site["faf"] >= limit:
        return {"FAF_" + mode: weight}
    return {}


def frequency_note(mode, weights, site):
    if "FAF_" + mode not in weights:
        return ""
    limit, weight = LIMITS[mode]
    return (
        f"Tri {mode} {weight:+g}, FAF95 gnomAD {site['faf']:.5g} "
        f"≥ {limit:g}, groupe {site['faf_group']}, AN {site['faf_an']}. "
        "Seuil exploratoire, aucun point ACMG."
    )
