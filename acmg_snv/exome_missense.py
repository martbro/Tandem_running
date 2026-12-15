"""Non-clinical missense review on sequence-verified MANE coordinates."""

import gzip
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .rule_comparison import protein

SITES = {"ACT_SITE", "BINDING", "SITE"}


@lru_cache(maxsize=1)
def regions():
    path = Path(__file__).with_name("data") / "rmc-v2.1.1.json.gz"
    result = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as src:
        for tx, a, b, oe, p in json.load(src)["regions"]:
            result[tx].append((a, b, oe, p))
    return result


def segment(tx, pos):
    matches = [r for r in regions().get(tx, ()) if r[0] <= pos <= r[1]]
    if len(matches) == 1:
        a, b, oe, p = matches[0]
        return dict(start=a, end=b, oe=oe, p=p)
    return {}


def features(db, gene, tx, pos):
    sql = """SELECT f.uniprot,f.kind,f.start,f.end,f.note
             FROM mapping m JOIN feature f
             ON f.gene=m.gene AND f.uniprot=m.uniprot
             WHERE m.gene=? AND m.tx=? AND ? BETWEEN f.start AND f.end
             ORDER BY f.uniprot,f.kind,f.start,f.end"""
    return [
        dict(accession=acc, kind=kind, start=a, end=b, note=note)
        for acc, kind, a, b, note in db.execute(sql, (gene, tx, pos))
        if kind in SITES or kind in {"DOMAIN", "DNA_BIND", "ZN_FING"}
    ]


def observations(db, ann, ctx):
    if ann.get("consequence") != "missense_variant" or ann.get(
        "projection_conflict"
    ):
        return
    gene, tx = ann.get("gene"), ann.get("transcript")
    aa = protein(ann)
    if not aa or ctx.get("gene") != gene or ctx.get("transcript") != tx:
        return
    ref, pos, _ = aa
    row = db.execute(
        "SELECT protein,substr(seq,?,1) FROM mane WHERE gene=? AND tx=?",
        (pos, gene, tx),
    ).fetchone()
    if not row or row[1] != ref:
        return
    prefix = (ann.get("hgvsp") or "").split(":")[0]
    if prefix.startswith("NP_") and prefix != row[0]:
        return
    local = segment(tx, pos)
    sites = features(db, gene, tx, pos)
    if sites or local:
        return dict(position=pos, rmc=local, features=sites)


def support(obs, ctx):
    if not obs:
        return ""
    local = obs["rmc"]
    if local and local["oe"] <= 0.4 and local["p"] <= 0.001:
        return "Contrainte régionale gnomAD v2.1.1"
    for f in obs["features"]:
        if f["kind"] in SITES and f["start"] == f["end"]:
            return "Site fonctionnel UniProt"
    valid = ctx.get("gene_disease_validity") in {"strong", "definitive"}
    if valid and ctx.get("mechanism") in {"GOF", "DN"} and obs["features"]:
        return "Région UniProt et mécanisme " + ctx["mechanism"]
    return ""


def tie(report, data):
    if (report.get("screening") or {}).get("tie_break"):
        return 0
    blocked = {"PM1", "PM5", "PP2", "BP1", "BP4", "PVS1"}
    for row in report["criteria"]:
        if row["code"] in blocked and row["status"] == "applied":
            return 0
        if row["code"] == "PM1" and row["status"] == "not_applicable":
            return 0
    return 0.125 if data.get("missense_reason") else 0
