"""Bounded review without assuming a gene–disease link or awarding points."""

from .exome_frequency import qualified
from .exome_lof import LOSS
from .exome_score import frequent, history

SLOTS = (20, 35, 50)
BLOCK = {"BA1", "BS1", "BS3", "BP4"}
EFFECTS = LOSS | {"missense_variant", "inframe_deletion", "inframe_insertion"}


def discordant(data):
    labels = [r[1] for r in data["public"]]
    labels.append((data.get("internal") or {}).get("class"))
    for label in labels:
        text = (label or "").lower()
        if text in {"b", "lb"} or "benign" in text or "conflict" in text:
            return True
    return False


def blocked(row):
    ann = row.get("annotation") or {}
    if row["quality"] or not row["reference_checked"] or not row["transcript"]:
        return True
    if ann.get("projection_conflict") or row["disease"]:
        return True
    if row["classification"] in ("B", "LB") or row["provisional"] in (
        "B",
        "LB",
    ):
        return True
    if any(
        c["code"] in BLOCK and c["status"] == "applied" for c in row["criteria"]
    ):
        return True
    data = row["observations"]
    if frequent(row, data) or discordant(data):
        return True
    site = data.get("gnomad") or {}
    return qualified(site) and site["faf"] >= 0.005


def reason(row):
    terms = set(row["effect"].split("&"))
    if not terms & EFFECTS or blocked(row):
        return
    if history(row["observations"]) == 2:
        return "Assertion P/LP à vérifier"
    hints = row["weights"]
    if hints.get("PP3", 0) > 0 or hints.get("PVS1", 0) > 0:
        if row["origin"] == "de novo possible":
            return "De novo possible et effet prédit"
        if row["call"].get("copies") == 2:
            return "Deux copies et effet prédit"


def eligible(db, unpack):
    query = """SELECT payload FROM candidates c WHERE category='research'
               AND NOT EXISTS (SELECT 1 FROM candidates d
               WHERE d.allele=c.allele AND d.category!='research')"""
    result = {}
    for (blob,) in db.execute(query):
        row = unpack(blob)
        why = reason(row)
        if not why:
            continue
        key = row["allele"]
        rating = (
            int(history(row["observations"]) == 2),
            row["priority"],
            row["tie"],
        )
        if key not in result or rating > result[key][0]:
            result[key] = (rating, why, row["gene"], row["mode"], row["score"])
    return result


def selection(items):
    def order(key):
        return (*(-n for n in items[key][0]), key)

    return sorted(items, key=order)[: len(SLOTS)]


def positions(size, n):
    return [min(slot, size + i) for i, slot in enumerate(SLOTS[:n], 1)]


def shifted(rank, slots):
    if rank is not None:
        for slot in slots:
            if rank >= slot:
                rank += 1
    return rank


def insert(rows, items):
    chosen = selection(items)
    if not chosen:
        return rows
    main = [r for r in rows if r["category"] == "primary"]
    others = [
        r
        for r in rows
        if r["category"] != "primary" and r["allele"] not in chosen
    ]
    for key, slot in zip(chosen, positions(len(main), len(chosen))):
        source = next(r for r in rows if r["allele"] == key)
        main.insert(slot - 1, promoted(source, items[key]))
    for rank, row in enumerate(main, 1):
        row["rank"] = rank
    for i, r in enumerate(
        (v for v in others if v["category"] == "research"), 1
    ):
        r["rank"] = i
    return main + others


def promoted(source, item):
    (_, priority, tie), why, gene, mode, score = item
    message = f"Recherche · {why}. Association gène–maladie à établir."
    return dict(
        source,
        category="primary",
        gene=gene,
        mode=mode,
        review_reason=message,
        exploratory=True,
        score=score,
        priority=priority,
        tie=tie,
    )
