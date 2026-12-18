"""Show local observations after scoring, without overriding panel rules."""

from .rule_results import number


def frequency(code, site):
    ac, an = site.get("group_ac"), site.get("group_an")
    label = site.get("group")
    if not label or ac is None or not an:
        return "Site PASS sans effectif de groupe exploitable."
    text = f"Site PASS · {label} {ac}/{an} (AF {ac / an:.5g}). "
    if code == "PM2":
        if an < 50_000:
            return text + "AN du groupe inférieur à 50 000 (cadre générique)."
        if ac:
            return text + "Vérifier seuil de rareté, groupe et transmission."
        return text + "Absence dans les populations pertinentes à vérifier."
    if code == "BA1":
        return text + "Vérifier groupe, exceptions et seuil applicable."
    return text + "Vérifier groupe et seuil propre à la maladie."


def describe(report, site=None, alpha=None):
    """Enrich unresolved rows only. Keep the decision and source intact."""
    ann = report.get("annotation") or {}
    for row in report.get("criteria", []):
        if row["status"] != "not_evaluable":
            continue
        code = row["code"]
        if row.get("origin") == "frequency_panel":
            continue
        if site and code in {"BA1", "BS1", "PM2"}:
            why = frequency(code, site)
            source = site.get("source", "gnomAD")
        elif code in {"PP3", "BP4"} and usable(ann, alpha):
            why = f"AlphaMissense {alpha:g}. Prédicteur à valider."
            source = "AlphaMissense hg38"
        else:
            continue
        row["reason"] += f" {source} · {why} Aucun point ajouté."


def usable(ann, alpha):
    return (
        number(alpha, 0, 1) is not None
        and not ann.get("projection_conflict")
        and ann.get("alphamissense_applicable") is not False
        and "missense_variant" in (ann.get("consequence") or "").split("&")
    )
