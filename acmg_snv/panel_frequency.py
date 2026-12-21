"""Partial, version-pinned CSpec rules for local gnomAD exome SNVs."""

import json
import operator
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from .exome_discordance import review
from .exome_gnomad import LATEST, release
from .exome_panel import panel_predictions
from .expert_repo import expert_records
from .panel_coverage import check, unobserved
from .rule_results import number
from .rule_prediction import splice_effect_predicted

PATH = Path(__file__).with_name("data") / "frequency-specifications.json"
GROUPS = {"afr", "amr", "eas", "nfe", "sas"}
OPS = {">=": operator.ge, ">": operator.gt, "<": operator.lt, "<=": operator.le}


@lru_cache(maxsize=1)
def policies():
    return json.loads(PATH.read_text(encoding="utf-8"))


def match(report, ann):
    ctx, resolution = report["context"], report["vcep"]
    gene = ctx.get("gene")
    spec = policies().get(gene)
    if not spec or resolution.get("profile") or not report["reference_checked"]:
        return
    if ann.get("projection_conflict") or ann.get("gene") != gene:
        return
    if ctx.get("inheritance") != spec["mode"]:
        return
    if ctx.get("vcep_specification") not in (None, "", spec["key"]):
        return
    exact = [g for g in resolution["guidance"] if g["exact"]]
    if len(exact) != 1 or exact[0]["gene"] != gene:
        return
    guide = exact[0]
    if any(guide[k] != spec[k] for k in ("key", "rule_set", "disease")):
        return
    if guide.get("detail_sha256") != spec["sha256"]:
        return
    if guide["inheritance"] == spec["catalog_mode"]:
        return dict(spec, url=guide["source"], gene=gene)


def observations(site, spec):
    ac, an = site["group_ac"], site["group_an"]
    if type(ac) is not int or type(an) is not int or not 0 < ac <= an:
        return {}
    if site["group"] not in GROUPS or an < spec["minimum_an"]:
        return {}
    freq = Fraction(ac, an)
    values = {"AF": (freq, f"{site['group']} AC/AN {ac}/{an}")}
    faf, total = number(site["faf"], 0, 1), site["faf_an"]
    if faf is None or site["faf_group"] not in GROUPS:
        return values
    if type(total) is not int or total < spec["minimum_an"]:
        return values
    if Fraction(str(faf)) <= freq:
        text = f"{site['faf_group']} AN {total}"
        values["FAF95"] = (Fraction(str(faf)), text)
    return values


def totals(site, spec):
    ac, an = site.get("ac"), site.get("an")
    if type(ac) is not int or type(an) is not int:
        return {}
    if not 0 < ac <= an or an < spec["minimum_an"]:
        return {}
    if ac < site["group_ac"] or an < site["group_an"]:
        return {}
    detail = f"AC/AN global {ac}/{an}"
    return {"AF_total": (Fraction(ac, an), detail), "AC_total": (ac, detail)}


def threshold(test, spec, values):
    metric, op, limit, strength = test
    if metric not in values:
        return None, f"{metric} ou groupe éligible indisponible."
    value, detail = values[metric]
    reason = (
        f"{spec['key']} · {metric} {float(value):.8g}, {detail}. "
        f"Seuil {op} {limit:.8g}."
    )
    if not OPS[op](value, Fraction(str(limit))):
        return False, reason + " Seuil non atteint."
    return strength, reason


def compare(code, spec, site, values):
    strength, reason = threshold(spec["tests"][code], spec, values)
    if code == "BS1" and strength is False and "bs1_supporting" in spec:
        strength, reason = threshold(spec["bs1_supporting"], spec, values)
    if not strength:
        return strength, reason
    if code != "PM2":
        if site["group_ac"] < spec["minimum_ac"]:
            return None, reason + " Moins de cinq allèles observés."
        return strength, reason
    if spec["gene"] in ("RUNX1", "DICER1"):
        if spec["gene"] == "DICER1" and site["ac"] > 1:
            return None, reason + " Vérifier les comptes par sous-population."
        ok, note = check(spec["gene"], site)
        reason += " " + note
        if not ok:
            return None, reason
        if spec["gene"] == "RUNX1":
            return None, reason + " RUNX1 observé, revue manuelle requise."
    if site.get("hom"):
        reason += f" Homozygotes à revoir ({site['hom']})."
    return strength, reason


def assign(spec, site, rows, allowed):
    values = observations(site, spec)
    values.update(totals(site, spec) if values else {})
    source = f"{spec['url']} | {site['source']}"
    winner = None
    for code in ("BA1", "BS1", "PM2"):
        row = rows[code]
        if row["status"] != "not_evaluable":
            continue
        if winner:
            row.update(
                status="not_applicable", source=source,
                reason=f"Seuil prioritaire atteint pour {winner}.",
            )
            continue
        strength, reason = compare(code, spec, site, values)
        row.update(reason=reason, source=source, origin="frequency_panel")
        if strength is False:
            row["status"] = "not_met"
        elif strength and allowed(code, strength):
            row.update(
                status="applied", strength=strength,
                evidence_ids=[f"gnomAD:{site['key']}:frequency"],
            )
            winner = code


def qualified(site, report, ann, rows):
    if not site or site.get("extract") is not False:
        return False
    if site.get("source") != release(LATEST):
        return False
    if site.get("key") != report["variant"]["key"]:
        return False
    if ann.get("population_source") != site["source"]:
        return False
    if not site.get("no_pass") and ann.get("population_pass") is not True:
        return False
    if report["context"].get("high_penetrance") is False:
        return False
    if report["context"].get("ba1_exception"):
        return False
    if report["context"].get("vcep_population_confirmed") is False:
        return False
    return all(
        rows[k]["status"] == "not_evaluable"
        for k in ("BA1", "BS1", "PM2")
    )


def prediction(spec, ann, rows, allowed):
    if ann.get("consequence") != "missense_variant" or "predictors" not in spec:
        return
    if ann.get("revel") is None or ann.get("revel_applicable") is False:
        return
    if splice_effect_predicted(ann):
        return
    before = {k: rows[k]["status"] for k in ("PP3", "BP4")}
    panel_predictions(ann, spec, rows, allowed)
    for code, previous in before.items():
        if previous == "not_evaluable" and rows[code]["status"] == "applied":
            rows[code]["origin"] = "frequency_panel"


def evaluate_panel(report, ann, rows, allowed, site, db):
    spec = match(report, ann)
    if not spec:
        return
    if qualified(site, report, ann, rows):
        if site.get("no_pass"):
            unobserved(spec, site, rows["PM2"], allowed)
        else:
            assign(spec, site, rows, allowed)
    prediction(spec, ann, rows, allowed)
    aliases = report["gene_catalog"].get("disease_aliases", ())
    records = expert_records(db, ann, report["context"], aliases)
    guard(report, rows, records)


def conflict(code, record):
    rejected = {x.strip().split("_")[0] for x in record["reported_not_met"]}
    if code in rejected:
        return "critère explicitement écarté"
    met = {x.strip().split("_")[0] for x in record["reported_met"]}
    label = record["classification"].casefold()
    if code == "PM2" and code not in met and label in {
        "benign", "likely benign", "likely_benign",
    }:
        return "classification B/LB opposée à une preuve pathogène"
    if code.startswith("B") and label in {
        "pathogenic", "likely pathogenic", "likely_pathogenic",
    }:
        return "classification P/LP opposée à une preuve bénigne"


def force_warning(row, record):
    defaults = {"PM2": "moderate", "PP3": "supporting", "BP4": "supporting"}
    if row["code"] not in defaults:
        return
    for label in record["reported_met"]:
        code, _, level = label.strip().partition("_")
        if code != row["code"]:
            continue
        strength = level.casefold() or defaults[code]
        if strength != row["strength"]:
            row["reason"] += (
                f" Force publiée différente ({strength}, {record['date']})."
                " Vérifier la version du référentiel avant validation."
            )
            row["strength_review"] = True


def guard(report, rows, records):
    for row in rows.values():
        if row.get("origin") != "frequency_panel" or row["status"] != "applied":
            continue
        for record in records:
            force_warning(row, record)
            reason = conflict(row["code"], record)
            if reason:
                row["panel_suspended"] = True
                why = (
                    f"Proposition {row['strength']} suspendue. "
                    f"ClinGen · {reason} ({record['date']}). "
                    f"{record['source']}"
                )
                review(row, why)
                report["alerts"].append(f"{row['code']} · {why}")
                break
