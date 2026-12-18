"""Generate review hypotheses without combining different indications."""

import csv
import json
import zlib
from collections import defaultdict
from itertools import combinations, groupby

from .exome_review import review_fields
from .exome_research import eligible, insert

COLUMNS = (
    "rank",
    "category",
    "gene",
    "disease",
    "mode",
    "allele",
    "partner",
    "phase",
    "pair_support",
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
    "review_reason",
    "exploratory",
    "alphamissense",
    "mechanism_note",
    "panel_review",
    "window_note",
    "cadd_phred",
    "missense_tie",
    "missense_reason",
    "rmc_oe",
    "rmc_p",
    "uniprot_regions",
    "frequency_note",
    "pvs1_review",
    "comparators",
    "reviewed_publications",
    "varaico",
    "revel",
    "revel_source",
    "gnomad_source",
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
    "tie_first",
    "tie_last",
    "boundary_tie",
)


def unpack(blob):
    return json.loads(zlib.decompress(blob))


def phase(a, b):
    parents = {a["origin"], b["origin"]}
    same = parents in ({"maternel"}, {"paternel"})
    opposite = parents == {"maternel", "paternel"}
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
        if (one == two and opposite) or (one != two and same):
            return "discordante"
        return "cis" if one == two else "trans phasé"
    if same:
        return "cis"
    if opposite:
        return "trans parental compatible"
    return "inconnue"


def pairing(a, b):
    if a["allele"].split(":")[0] != b["allele"].split(":")[0]:
        return
    state = phase(a, b)
    if state in {"cis", "discordante"} or a["allele"] == b["allele"]:
        return
    if a["allele"].split(":")[:2] != b["allele"].split(":")[:2]:
        return state
    ca, cb = a["call"], b["call"]
    if (
        ca.get("multi_record") is not None
        and ca["multi_record"] == cb.get("multi_record")
        and ca["gt"] == cb["gt"]
        and ca["index"] != cb["index"]
    ):
        return "deux ALT du même génotype"


def supported(r):
    # A shared phenotype, panel or family is not two molecular signals.
    if (r.get("score") or 0) > 0:
        return True
    keys = ("PVS1", "PM4", "PM1", "PP3", "PM5", "PS1", "assertion")
    return any(r.get("weights", {}).get(k, 0) > 0 for k in keys)


def pair_bonus(state):
    return 1 + int(state != "inconnue")


def pair_options(group):
    best = None
    for a, b in combinations(group, 2):
        state = pairing(a, b)
        if not state:
            continue
        bonus = pair_bonus(state)
        score = max(a["priority"], b["priority"]) + bonus
        key = (
            score,
            state != "inconnue",
            sum(map(supported, (a, b))),
            min(a["priority"], b["priority"]),
        )
        if best is None or key > best[0]:
            best = key, a, b, state, bonus
    return best


def eligible_partner(r):
    if r.get("priority", 0) < r.get("weights", {}).get("FAF_AR", 0):
        return False
    if r["quality"] or not r["transcript"] or not r["disease"]:
        return False
    if r["effect"] != "synonymous_variant":
        return True
    ann = r.get("annotation") or {}
    return (
        (ann.get("spliceai") or 0) >= 0.2
        and ann.get("spliceai_applicable") is not False
        and not ann.get("projection_conflict")
    )


def recessive_groups(db, keys=()):
    sql = """SELECT payload FROM candidates
        WHERE mode='AR' AND category='primary' AND heterozygous=1
        AND priority>=-0.5"""
    if keys:
        marks = ",".join("?" for _ in keys)
        sql += f""" AND gene IN (SELECT gene FROM candidates
                    WHERE allele IN ({marks}))"""
    groups = defaultdict(list)
    for (blob,) in db.execute(sql + " ORDER BY priority DESC,allele", keys):
        r = unpack(blob)
        if not eligible_partner(r):
            continue
        group = groups[r["gene"], r["disease"], r["transcript"]]
        group.append(r)
    return groups


def combination(a, b, state):
    return {
        "allele": a["allele"],
        "partner": b["allele"],
        "gene": a["gene"],
        "disease": a["disease"],
        "transcript": a["transcript"],
        "phase": state or "discordante",
        "pair_support": sum(map(supported, (a, b))),
        "bonus": pair_bonus(state) if state else 0,
        "priority_a": a["priority"],
        "priority_b": b["priority"],
        "tie_sum": a["tie"] + b["tie"],
    }


def secondary_order(row):
    a, b = row["priority_a"], row["priority_b"]
    return (
        not row["bonus"],
        -row["pair_support"],
        -row["bonus"],
        -min(a, b),
        -max(a, b),
        -row["tie_sum"],
        row["gene"], row["disease"], row["transcript"],
        *sorted((row["allele"], row["partner"])),
    )


def alternatives(groups, keys=()):
    for group in groups:
        for a, b in combinations(group, 2):
            if keys and a["allele"] not in keys and b["allele"] not in keys:
                continue
            state = pairing(a, b)
            if state or phase(a, b) == "discordante":
                yield combination(a, b, state)


def review_pairs(db, keys=()):
    groups = recessive_groups(db, keys).values()
    pairs = sorted(alternatives(groups, keys), key=secondary_order)
    for i, row in enumerate(pairs, 1):
        row["pair_rank"] = i if row["bonus"] and not keys else None
        yield row


def export_pairs(db, path):
    with (path / "paires_ar.tsv").open(
        "w", encoding="utf-8-sig", newline=""
    ) as out:
        write_pairs(db, out)


def write_pairs(db, out):
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    fields = (
        "pair_rank",
        "priority_a",
        "priority_b",
        "allele",
        "partner",
        "gene",
        "disease",
        "transcript",
        "phase",
        "pair_support",
        "bonus",
    )
    writer.writerow(fields)
    for row in review_pairs(db):
        writer.writerow(display(row[key]) for key in fields)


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


def mark_ties(rows, cut=50):
    """Describe tied retained hypotheses, excluding fixed research slots."""
    main = (
        r for r in rows
        if r["category"] == "primary" and not r.get("exploratory")
    )
    outside = 0
    for _, group in groupby(main, key=lambda row: order(row)[:3]):
        tied = list(group)
        if len(tied) < 2:
            continue
        first, last = tied[0]["rank"], tied[-1]["rank"]
        crossing = first <= cut < last
        for row in tied:
            row.update(tie_first=first, tie_last=last, boundary_tie=crossing)
            if crossing:
                outside += row["rank"] > cut
    return outside


def ranked_cases(db):
    grouped = grouped_pairs(recessive_groups(db).values())
    sql = """SELECT allele,gene,disease,mode,priority,tie,base,category
             FROM candidates"""
    rows = []
    for item in db.execute(sql):
        rows.append(make_row(item, grouped))
        if rows[-1]["partner"]:
            rows.append(make_row(item, {}))
    ranked = list(distinct(sorted(rows, key=order)))
    yield from insert(ranked, eligible(db, unpack))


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
        support = sum(map(supported, variants))
        for v in variants:
            pm3 = next(c for c in v["criteria"] if c["code"] == "PM3")
            pm3["lead"] = (
                f"Paire AR, phase {row['phase']}. Indice individuel pour "
                f"{support}/2 allèles. Bonus de tri unique +{row['bonus']}, "
                "sans attribution automatique de PM3."
            )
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
    entry.update(review_fields(first))
    obs = first["observations"].get("missense") or {}
    entry["missense_reason"] = first["observations"].get("missense_reason")
    entry["rmc_oe"] = obs.get("rmc", {}).get("oe")
    entry["rmc_p"] = obs.get("rmc", {}).get("p")
    entry["uniprot_regions"] = [
        f"{f['accession']} {f['kind']} {f['start']}-{f['end']}"
        for f in obs.get("features", [])
    ]
    site = first["observations"].get("gnomad") or {}
    entry.update({"gnomad_" + k: v for k, v in site.items()})
    if row["bonus"]:
        entry["weights"]["paire"] = row["bonus"]
        other = record(db, row, row["partner"])
        entry["pair_support"] = sum(map(supported, (first, other)))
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
