"""Research ranking signals. Never write approximate points into ACMG rows."""

from .exome_missense import tie as missense_tie
from .exome_panel import alpha_score
from .exome_frequency import adjustment
from .exome_lof import LOSS, review

LENGTH = {"inframe_insertion", "inframe_deletion", "stop_lost"}


def origin(calls, options):
    child, father, mother = calls
    if not child or not child["called"] or not child["copies"]:
        return "inconnu"
    for call in calls:
        if not call or not call["called"]:
            return "inconnu"
        for key in ("dp", "gq"):
            if call.get(key) is None or call[key] < options["min_" + key]:
                return "inconnu"
    if father["copies"] and mother["copies"]:
        return "biparental"
    if father["copies"]:
        return "paternel"
    if mother["copies"]:
        return "maternel"
    return "de novo possible"


def history(data):
    labels = {item[1] for item in data["public"]}
    local = data["internal"] or {}
    if local.get("class"):
        labels.add(local["class"])
    p = {
        "P",
        "LP",
        "Pathogenic",
        "Likely_pathogenic",
        "Pathogenic/Likely_pathogenic",
    }
    b = {"B", "LB", "Benign", "Likely_benign", "Benign/Likely_benign"}
    if labels and labels <= p:
        return 2
    if labels and labels <= b:
        return -3
    return 0


def impact(context, ann, terms, applied):
    if ann.get("projection_conflict"):
        return "", 0, ""
    if terms & LOSS and "PVS1" not in applied:
        points, message = review(context, ann, terms)
        return "PVS1", points, message
    if terms & LENGTH and "PM4" not in applied:
        return "PM4", 1, "Longueur protéique à vérifier"
    return "", 0, ""


def prediction(ann, data, terms, applied, hints):
    if (applied | hints.keys()) & {"PP3", "BP4", "PVS1"}:
        return
    if ann.get("projection_conflict"):
        return
    score = ann.get("spliceai")
    if (
        score is not None
        and score >= 0.2
        and ann.get("spliceai_applicable") is not False
    ):
        hints["PP3"] = (1, f"SpliceAI {score}, épissage à vérifier")
        return
    alpha = alpha_score(ann, data)
    if alpha and alpha >= 0.792 and "missense_variant" in terms:
        hints["PP3"] = (1, f"AlphaMissense {alpha}, indice exploratoire")


def signals(r, state, data, hits):
    ctx, ann = r["context"], r.get("annotation") or {}
    applied = {x["code"] for x in r["criteria"] if x["status"] == "applied"}
    applied.update(
        c["code"] for c in r["criteria"] if c.get("proposed_strength")
    )
    terms = set(ann.get("consequence", "").split("&"))
    code, weight, text = impact(ctx, ann, terms, applied)
    hints = {code: (weight, text)} if code else {}
    prediction(ann, data, terms, applied, hints)
    if state == "de novo possible" and not applied & {"PM6", "PS2"}:
        hints["PM6"] = (2, "Absent des génotypes parentaux, à confirmer")
    if hits and "PP4" not in applied:
        weight = data.get("hpo_weight", 0.5)
        label = "exact" if weight == 0.5 else "par ancêtre informatif"
        hints["PP4"] = (weight, f"Recoupement HPO {label} au niveau du gène")
    for row in r["criteria"]:
        candidates = row.get("comparator_candidates", [])
        expert = any(not c.get("review_only") for c in candidates)
        if expert and not applied & {"PS1", "PM5"}:
            hints[row["code"]] = (1, "Comparateur du panel à vérifier")
            break
    return regional_hint(hints, r.get("screening") or {})


def regional_hint(hints, regional):
    if regional.get("additional"):
        hints["PM1"] = (regional["additional"], regional["reason"])
    return hints


def evidence(r, hints):
    result = []
    for c in r["criteria"]:
        row = dict(c)
        if c["code"] in hints:
            row["triage"], row["lead"] = hints[c["code"]]
        result.append(row)
    return result


def frequent(r, data):
    local_af = (data.get("internal") or {}).get("af")
    if data["common"] or (local_af is not None and local_af >= 0.01):
        return True
    site = data.get("gnomad") or {}
    for prefix, total in (("group_", 10000), ("", 50000)):
        an = site.get(prefix + "an") or 0
        if an >= total and site[prefix + "ac"] / an >= 0.01:
            return True
    ann = r.get("annotation") or {}
    an = ann.get("population_an") or 0
    ac = ann.get("population_ac") or 0
    return (
        ann.get("population_pass") is True and an >= 10000 and ac / an >= 0.01
    )


def bonuses(r, hints, data, calls, warnings, options):
    ctx = r["context"]
    region = r.get("screening") or {}
    history_score = history(data)
    scores = {k: n for k, (n, _) in hints.items()}
    if not r.get("score") and history_score:
        scores["assertion"] = history_score
    scores.update(adjustment(r, data, frequent(r, data)))
    if warnings:
        scores["qualité"] = -2
    effect = (r.get("annotation") or {}).get("consequence", "")
    if (
        ctx.get("inheritance") == "AR"
        and calls[0].get("copies") == 2
        and effect != "synonymous_variant"
    ):
        scores["homozygote"] = 1
    if ctx.get("gene") in options["panel"]:
        scores["panel"] = 1
    return scores, bool(region.get("tie_break"))


def tie_break(ann, regional, data):
    # Do not let chromosome order decide between different coding impacts.
    terms = set(ann.get("consequence", "").split("&"))
    if terms & LOSS:
        return 4
    if terms & {"missense_variant"}:
        am = alpha_score(ann, data)
        return 2 + (am if am is not None else 0.5) + 0.25 * regional
    if terms & LENGTH:
        return 2
    return int(regional)


def description(ctx, ann):
    return {
        "gene": ctx.get("gene") or ann.get("gene") or "",
        "disease": ctx.get("disease") or "",
        "mode": ctx.get("inheritance") or "",
        "transcript": ctx.get("transcript") or ann.get("transcript") or "",
        "effect": ann.get("consequence", ""),
        "protein": ann.get("hgvsp", ""),
    }


def assessment(r, calls, state, warnings, data, hits, options):
    ctx, ann = r["context"], r.get("annotation") or {}
    hints = signals(r, state, data, hits)
    scores, tie = bonuses(r, hints, data, calls, warnings, options)
    base, extra = r.get("score"), missense_tie(r, data)
    return dict(
        **description(ctx, ann),
        score=base,
        classification=r.get("classification"),
        provisional=r.get("provisional_classification"),
        status=r["status"],
        priority=(base or 0) + sum(scores.values()),
        tie=tie_break(ann, tie, data) + extra,
        missense_tie=extra,
        weights=scores,
        hpo=hits,
        alerts=r.get("alerts", []),
        criteria=evidence(r, hints),
        region=r.get("screening"),
        context=ctx,
        reference_checked=r.get("reference_checked", False),
        annotation=ann,
        profile=r.get("profile"),
        literature=(r.get("varaico") or {}).get("links", []),
    )
