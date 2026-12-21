"""Flag discrepancies with archived panels. Never import their points."""

from .criteria import note
from .expert_repo import expert_records
from .panel_loss import explain

DEFAULT = {
    "PVS1": "very_strong", "PM1": "moderate",
    "PS1": "strong", "PM5": "moderate",
}


def codes(entry):
    for value in entry:
        code, _, level = value.strip().partition("_")
        if code in DEFAULT:
            yield code, level.lower().replace(" ", "_") or DEFAULT[code]


def discordant(item, code, strength):
    if any(c == code for c, _ in codes(item["reported_not_met"])):
        return True
    if any(c == code and s != strength for c, s in codes(item["reported_met"])):
        return True
    return False


def review(row, why):
    row["proposed_strength"] = row["strength"]
    note(row, why, "not_evaluable")
    row["strength"] = None


def check(rows, spec, records):
    for code in DEFAULT:
        row = rows[code]
        if row["status"] != "applied" or row.get("origin") != "precomputed":
            continue
        if spec["source"] not in row["source"]:
            continue
        for item in records:
            if discordant(item, code, row["strength"]):
                if code == "PVS1":
                    row["panel_suspended"] = True
                review(row, (
                    f"Proposition {row['strength']} suspendue. "
                    f"Avis ClinGen discordant du {item['date']} · "
                    f"{item['source']}."
                ))
                break


def reconcile(db, report, ann, rows, spec):
    explain(rows["PVS1"], ann)
    if not spec:
        return
    aliases = report["gene_catalog"].get("disease_aliases", ())
    records = expert_records(db, ann, report["context"], aliases)
    check(rows, spec, records)
    for code, blocked in [
        ("PVS1", ("PS3", "PP3", "PM4")),
        ("PM1", ("PM5", "PP2", "PVS1")),
        ("PS1", ("PM5", "PVS1")), ("PM5", ("PS1", "PVS1")),
    ]:
        row = rows[code]
        if row["status"] != "applied" or row.get("origin") != "precomputed":
            continue
        if any(rows[c]["status"] == "applied" for c in blocked):
            review(row, "Indépendance des critères à confirmer.")
