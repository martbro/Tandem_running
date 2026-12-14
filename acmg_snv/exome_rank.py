"""Generate review hypotheses without combining different indications."""

import csv
import json
import zlib
from collections import defaultdict
from itertools import combinations

COLUMNS = (
    "rank",
    "category",
    "gene",
    "disease",
    "mode",
    "allele",
    "partner",
    "phase",
    "transcript",
    "effect",
    "protein",
    "gt",
    "dp",
    "gq",
    "vaf",
    "quality",
    "score",
    "classification",
    "provisional",
    "priority",
    "weights",
    "hpo",
    "origin",
    "status",
    "partner_gt",
    "partner_effect",
    "partner_protein",
    "partner_score",
    "partner_classification",
    "tie",
    "gnomad_ac",
    "gnomad_an",
    "gnomad_group",
    "gnomad_group_ac",
    "gnomad_group_an",
    "gnomad_faf",
    "gnomad_faf_group",
    "gnomad_faf_an",
    "gnomad_hom",
    "exon",
    "stop_residue",
    "junction_distance",
    "nmd",
    "protein_fraction_lost",
    "exon_skip",
    "spliceai",
    "spliceai_donor_loss",
    "spliceai_source",
)


def unpack(blob):
    return json.loads(zlib.decompress(blob))


def phase(a, b):
    parents = {a["origin"], b["origin"]}
    if parents in ({"maternel"}, {"paternel"}):
        return "cis"
    left, right = a["call"], b["call"]
    block = left.get("ps")
    if (
        block not in {None, ".", ""}
        and block == right.get("ps")
        and "|" in left["gt"]
        and "|" in right["gt"]
    ):
        one = left["gt"].split("|").index(str(left["index"]))
        two = right["gt"].split("|").index(str(right["index"]))
        return "cis" if one == two else "trans phasé"
    if parents == {"maternel", "paternel"}:
        return "trans parental compatible"
    return "inconnue"


def pair_options(group):
    best = None
    for a, b in combinations(group, 2):
        state = phase(a, b)
        if state == "cis" or a["allele"] == b["allele"]:
            continue
        if a["allele"].split(":")[:2] == b["allele"].split(":")[:2]:
            ca, cb = a["call"], b["call"]
            if ca["gt"] != cb["gt"] or ca["index"] == cb["index"]:
                continue
            state = "deux ALT du même génotype"
        bonus = 2 if state != "inconnue" else 1
        score = max(a["priority"], b["priority"]) + bonus
        key = (score, min(a["priority"], b["priority"]))
        if best is None or key > best[0]:
            best = key, a, b, state, bonus
    return best


def recessive_groups(db):
    sql = """SELECT payload FROM candidates
        WHERE mode='AR' AND category='primary' AND heterozygous=1
        AND priority>=0 ORDER BY priority DESC,allele"""
    groups = defaultdict(list)
    for (blob,) in db.execute(sql):
        r = unpack(blob)
        if r["quality"] or r["effect"] == "synonymous_variant":
            continue
        group = groups[r["gene"], r["disease"], r["transcript"]]
        group.append(r)
    return groups


def grouped_pairs(groups):
    result = {}
    for group in groups:
        pair = pair_options(group)
        if pair:
            _, a, b, state, bonus = pair
            key = a["allele"], a["gene"], a["disease"], "AR"
            result[key] = (b, state, bonus)
    return result


def make_row(item, grouped):
    allele, gene, disease, mode, score, tie, base, cat = item
    partner, phase_label, bonus = grouped.get(item[:4], ({}, "", 0))
    return {
        "allele": allele,
        "gene": gene,
        "disease": disease,
        "mode": mode,
        "priority": score + bonus,
        "tie": tie,
        "score": base,
        "category": cat,
        "partner": partner.get("allele", ""),
        "phase": phase_label,
        "bonus": bonus,
    }


def order(row):
    return (
        -row["priority"],
        -row["tie"],
        -(row["score"] or 0),
        row["allele"],
        row["gene"],
        row["disease"],
        row["mode"],
    )


def ranked_cases(db):
    grouped = grouped_pairs(recessive_groups(db).values())
    sql = """SELECT allele,gene,disease,mode,priority,tie,base,category
             FROM candidates"""
    rows = []
    for item in db.execute(sql):
        rows.append(make_row(item, grouped))
        if rows[-1]["partner"]:
            rows.append(make_row(item, {}))
    yield from distinct(sorted(rows, key=order))


def distinct(rows):
    seen = set()
    counts = defaultdict(int)
    for r in rows:
        key = r["category"], r["allele"]
        if key in seen or (r["category"], r["partner"]) in seen:
            continue
        seen.add(key)
        if r["partner"]:
            seen.add((r["category"], r["partner"]))
        counts[r["category"]] += 1
        r["rank"] = counts[r["category"]]
        yield r


def record(db, row, allele):
    sql = """SELECT payload FROM candidates
        WHERE allele=? AND gene=? AND disease=? AND mode=?"""
    key = allele, row["gene"], row["disease"], row["mode"]
    return unpack(db.execute(sql, key).fetchone()[0])


def details(db, row):
    first = record(db, row, row["allele"])
    variants = [first]
    if row["partner"]:
        second = record(db, row, row["partner"])
        variants.append(second)
        for v in variants:
            pm3 = next(c for c in v["criteria"] if c["code"] == "PM3")
            pm3["lead"] = "Second allèle candidat, phase " + row["phase"]
            pm3["triage"] = row["bonus"]
    return variants


def projection_fields(first):
    ann = first.get("annotation", {})
    meta = ann.get("transcript_geometry", {})
    fields = meta.get("computed_lof", {})
    return {
        "exon": meta.get("exon_number"),
        "stop_residue": meta.get(
            "stop_residue", meta.get("first_lost_residue")
        ),
        "junction_distance": meta.get("last_junction_distance"),
        "nmd": fields.get("nmd_region"),
        "protein_fraction_lost": fields.get("protein_fraction_lost"),
        "exon_skip": meta.get("exon_skip_prediction"),
        "spliceai": ann.get("spliceai"),
        "spliceai_donor_loss": ann.get("spliceai_donor_loss"),
        "spliceai_source": ann.get("spliceai_source"),
    }


def summary(db, row):
    first = record(db, row, row["allele"])
    entry = {**first, **first["call"], **row}
    entry.update(projection_fields(first))
    site = first["observations"].get("gnomad") or {}
    entry.update({"gnomad_" + k: v for k, v in site.items()})
    if row["bonus"]:
        entry["weights"]["paire"] = row["bonus"]
        other = record(db, row, row["partner"])
        entry["partner_gt"] = other["call"]["gt"]
        for key in ("effect", "protein", "score", "classification"):
            entry["partner_" + key] = other.get(key)
    return {key: entry.get(key) for key in COLUMNS}


def tabular(out, rows):
    writer = csv.DictWriter(
        out, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    for r in rows:
        writer.writerow({k: display(v) for k, v in r.items()})


def display(value):
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, list):
        return ", ".join(value)
    if isinstance(value, str) and value.startswith(("=", "+", "-", "@")):
        return "'" + value
    return value
