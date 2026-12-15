"""Version-pinned missense thresholds and scoped observations in PMID 31160754."""

import math
import operator

from .criteria import note
from .precompute import study_facts
from .exome_vcep import apply_pp3

GUIDE = "https://cspec.genome.network/cspec/ui/svi/doc/GN005?version=2.0"


def evaluate_precomputed(report, ann, rows, allowed, db, policies):
    ctx = report["context"]
    exact = {m["key"] for m in report["vcep"]["matches"] if m["exact"]}
    key = ctx.get("vcep_specification")
    if not key and len(exact) == 1:
        key = next(iter(exact))
    if key not in exact or key not in policies:
        return
    if ann.get("consequence") != "missense_variant":
        return
    policy = policies[key]
    if "scope" in policy:
        return apply_pp3(report, ann, rows, allowed, policy)
    digests = {g.get("detail_sha256") for g in report["vcep"]["guidance"]
               if g["key"] == key and g["exact"]}
    if digests != {policy["sha256"]}:
        return
    facts = None
    if db is not None and key == "GN005@2.0":
        facts = study_facts(db, ann, ctx, key)
    apply_revel(ann, rows, allowed, facts, policy)
    if facts:
        report["precomputed_variables"] = facts
        study_population(rows, allowed, facts)
        study_family(report, rows, allowed, facts)


def study_population(rows, allowed, facts):
    record(rows, "PS3", None, allowed, facts["functional_review"] + " Le panel ne retient pas ces essais.",
           facts["population"]["source"], "published-functional-review", status="not_applied")
    pop = facts["population"]
    population_reason = (f"gnomAD, groupe {pop['group']} : AC={pop['ac']}, AN={pop['an']}, "
                         f"fréquence filtrante publiée {pop['faf']:.2%}. ")
    if pop["faf"] > 0.00007:
        if rows["PM2"]["status"] == "applied":
            note(rows["PM2"], population_reason + "Fréquence incompatible avec PM2. " + pop["source"])
        record(rows, "PM2", None, allowed, population_reason +
               "La fréquence dépasse le seuil récessif de rareté (0,007 %).", pop["source"], "published-frequency")
    if pop["ba1_exception"]:
        for code in ("BA1", "BS1"):
            if rows[code]["status"] == "applied":
                note(rows[code], "Exception populationnelle documentée pour cet allèle : " + pop["source"])
            record(rows, code, None, allowed, population_reason +
                   "Le panel documente pour cet allèle une pénétrance incomplète et des preuves pathogènes "
                   "contradictoires. La fréquence élevée seule ne justifie pas une conclusion bénigne.",
                   pop["source"], "hearing-loss-frequency-exception", status="not_applied")


def study_family(report, rows, allowed, facts):
    ctx = report["context"]
    publication = facts["study_url"]
    if (rows["PS4"]["status"] == "applied" and
            rows["PS4"]["evidence_ids"] != [facts["ps4_evidence_id"]]):
        report["alerts"].append("PP1/PM3 : vérifier le recoupement des cas avec la preuve PS4 fournie.")
        return
    siblings = facts["affected_siblings_min"]
    if (siblings >= 3 and facts["relatives_excluded_from_ps4"] and not ctx.get("segregation_evidence")):
        record(rows, "PP1", "strong", allowed,
               f"Au moins {siblings} frères ou sœurs atteints portent le même génotype biallélique que le proposant "
               "(table S2). GN005 v2.0 requiert 3 apparentés atteints en récessif. Les apparentés sont exclus de PS4.",
               publication, "PMID:31160754:S2:siblings")
    if (facts["compound_heterozygotes"] > 0 and facts["ps4_sample"] == "homozygous_probands"
            and facts["study_pm3_cap"] == "moderate" and not ctx.get("phase")):
        record(rows, "PM3", "moderate", allowed,
               f"{facts['compound_heterozygotes']} proposants hétérozygotes composites (table S2). "
               "La phase est parfois présumée. Le panel limite PM3 à modéré dans cette étude compte tenu "
               "de la fréquence élevée. PS4 utilise uniquement les homozygotes.",
               publication, "PMID:31160754:S2:compound")


def record(rows, code, strength, allowed, reason, source, evidence_id, status="not_met", guide=GUIDE):
    row = rows[code]
    if row["status"] != "not_evaluable" or (strength and not allowed(code, strength)):
        return
    row.update(status="applied" if strength else status, strength=strength, origin="precomputed",
               reason=reason, source=f"{source} | {guide}", evidence_ids=[evidence_id])


COMPARISONS = {">=": operator.ge, "<=": operator.le, ">": operator.gt, "<": operator.lt}


def apply_revel(ann, rows, allowed, facts, policy):
    if ann.get("revel_applicable") is False:
        return
    score = ann.get("revel")
    if score is None and facts:
        score = facts["revel"]
        source = facts["study_url"]
    else:
        source = ann.get("revel_source") or ann.get("source") or "Annotation fournie"
    if type(score) not in (int, float) or not math.isfinite(score) or not 0 <= score <= 1:
        return
    if facts and (score >= 0.7, score <= 0.15) != (facts["revel"] >= 0.7, facts["revel"] <= 0.15):
        for code in ("PP3", "BP4"):
            if rows[code]["status"] == "not_evaluable":
                rows[code]["reason"] = f"REVEL discordant : annotation {score:g}, publication {facts['revel']:g}. Vérifier la version et le transcrit."
                rows[code]["source"] = f"{source} | {facts['study_url']}"
        return
    if facts and score == facts["revel"] and facts["study_url"] not in source:
        source += " | " + facts["study_url"]
    if rows["PVS1"]["status"] == "applied":
        return
    splice = ann.get("spliceai")
    for code in ("PP3", "BP4"):
        if rows[code]["status"] != "not_evaluable":
            continue
        tests = policy[code]
        reason = f"Branche faux-sens : REVEL {score:g}. "
        for test in tests:  # Highest applicable strength first.
            if not COMPARISONS[test["operator"]](score, test["threshold"]):
                continue
            if "spliceai_max" in test and (type(splice) not in (int, float) or not 0 <= splice <= test["spliceai_max"]):
                reason += f"SpliceAI ≤ {test['spliceai_max']} également requis."
                break
            if code == "BP4" and type(splice) in (int, float) and splice >= 0.2:
                reason += "Vérifier l’effet d’épissage avant de retenir BP4."
                break
            message = reason + f"Seuil REVEL {test['operator']} {test['threshold']}."
            if "spliceai_max" in test:
                message += f" SpliceAI {splice:g} ({ann.get('spliceai_source') or 'annotation locale'})."
            record(rows, code, test["strength"], allowed, message, source, f"REVEL:{ann['key']}", guide=policy["url"])
            break
        else:
            reason += "Aucun seuil REVEL atteint. Vérifier les autres branches de la spécification."
        if rows[code]["status"] == "not_evaluable":
            rows[code].update(reason=reason, source=f"{source} | {policy['url']}")
