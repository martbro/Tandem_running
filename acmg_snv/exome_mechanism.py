"""Versioned gene, disease, inheritance and transcript specific mechanisms."""

import json
from functools import lru_cache
from pathlib import Path

SOURCE = Path(__file__).with_name("data") / "mechanisms.json"


@lru_cache(maxsize=1)
def profiles():
    return {
        (p["gene"], p["disease"], p["inheritance"], p["transcript"]): p
        for p in json.loads(SOURCE.read_text(encoding="utf-8"))
    }


def profile(report, ann):
    ctx = report["context"]
    guides = [g for g in report["vcep"]["guidance"] if g["exact"]]
    if len(guides) != 1 or ann.get("projection_conflict"):
        return
    guide = guides[0]
    gene, tx = ctx.get("gene"), ctx.get("transcript")
    if (gene, tx) != (ann.get("gene"), ann.get("transcript")):
        return
    scope = gene, guide["disease"], ctx.get("inheritance"), tx
    spec = profiles().get(scope)
    if not spec or guide.get("detail_sha256") != spec["sha256"]:
        return
    if ctx.get("vcep_specification") not in (None, "", spec["key"]):
        return
    if guide["inheritance"] != spec.get("catalog_mode", spec["inheritance"]):
        return
    if "protein_length" in spec and report["vcep"].get("profile"):
        return
    fields = ("key", "rule_set", "gene")
    if all(guide.get(k) == spec[k] for k in fields):
        return spec


def mechanism(report, ann):
    spec = profile(report, ann)
    if not spec:
        return
    ctx = report["context"]
    card = report["gene_catalog"]
    observed = ctx.get("mechanism")
    expected = spec["mechanism"]
    known = {observed, card.get("suggested", {}).get("mechanism")}
    if known - {None, "", expected}:
        report["alerts"].append(
            f"Mécanisme discordant avec {spec['key']}. Revue requise."
        )
        return
    report["mechanism_profile"] = dict(spec)
    if not observed:
        ctx["mechanism"] = expected
        card["applied"]["mechanism"] = expected
        card["suggested"].pop("mechanism", None)
    card["notes"].append(
        f"{expected} · {spec['key']} · {spec['criterion']} · {spec['source']}"
    )
    return spec


def mechanism_note(report):
    ctx = report["context"]
    profile = report.get("mechanism_profile")
    if profile:
        return (
            f"{profile['mechanism']} · {profile['key']} · "
            f"{profile['criterion']} · {profile['source']}"
        )
    card = report.get("gene_catalog") or {}
    if ctx.get("mechanism"):
        catalog = "mechanism" in card.get("applied", {})
        label = "Catalogue" if catalog else "Contexte"
        return f"{ctx['mechanism']} · {label}"
    proposed = card.get("suggested", {}).get("mechanism")
    if proposed:
        return f"{proposed} à vérifier · non appliqué"
    return ""


def panel_review(reports):
    notes = []
    for report in reports:
        spec = report.get("mechanism_profile")
        if not spec:
            continue
        label = " · ".join(spec[k] for k in (
            "gene", "disease", "inheritance", "mechanism", "key"
        ))
        for row in report.get("criteria", []):
            if row.get("proposed_strength"):
                label += f" · {row['code']} suspendu"
                if "discordant" in row["reason"]:
                    label += ", avis discordant à revoir"
        notes.append(label)
    return sorted(set(notes))
