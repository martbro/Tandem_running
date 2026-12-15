"""Restrict additional gnomAD VEP observations to concordant MANE SNVs."""

import json
import re

from .rule_comparison import protein
from .track_cache import mane_revel


def extra(columns, info, ref, alt):
    if not columns or len(ref) != 1 or len(alt) != 1:
        return
    if not any(k in info for k in ("revel_max=", "|HC|", "|LC|")):
        return
    fields = dict(
        x.split("=", 1) for x in info.split(";")
        if x.startswith(("vep=", "revel_max="))
    )
    entries = [
        dict(zip(columns, row.split("|")))
        for row in fields.get("vep", "").split(",")
    ]
    data = {}
    prediction = mane_revel(fields, columns, alt)
    if prediction:
        change = substitution(entries, alt, prediction)
        if change:
            data["revel"] = [*prediction, change]
    calls = loss_calls(entries, alt)
    if calls:
        data["loftee"] = calls
    if data:
        return json.dumps(data, separators=(",", ":"))


def substitution(entries, alt, prediction):
    gene, tx, _ = prediction
    changes = {
        protein({"hgvsp": r.get("HGVSp")})
        for r in entries
        if r.get("Allele") == alt and r.get("SYMBOL") == gene
        and tx in (r.get("MANE_SELECT"), r.get("Feature"))
        and "missense_variant" in r.get("Consequence", "").split("&")
    }
    if len(changes) == 1:
        return changes.pop()


def loss_calls(entries, alt):
    calls = set()
    for r in entries:
        if r.get("Allele") != alt or r.get("LoF") not in {"HC", "LC"}:
            continue
        tx = r.get("MANE_SELECT", "")
        if not re.fullmatch(r"NM_\d+\.\d+", tx) or not r.get("SYMBOL"):
            continue
        calls.add((
            r["SYMBOL"], tx, r["Consequence"], r["LoF"],
            r.get("LoF_filter", ""), r.get("LoF_flags", ""),
        ))
    return sorted(calls)


def apply(row, site):
    if not site or row.get("projection_conflict"):
        return
    scope = [row.get("gene"), row.get("transcript")]
    consequence = row.get("consequence")
    for gene, tx, terms, call, filters, flags in site.get("loftee", []):
        if [gene, tx] == scope and consequence in terms.split("&"):
            row["loftee"] = dict(
                call=call, filters=filters, flags=flags, source=site["source"]
            )
    pred = site.get("revel")
    if not pred or "revel" in row or consequence != "missense_variant":
        return
    if scope == pred[:2] and protein(row) == tuple(pred[3]):
        row["revel"] = pred[2]
        row["revel_source"] = site["source"] + " / MANE univoque"
