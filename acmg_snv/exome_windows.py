"""Conserved 17-residue motifs for exploratory AlphaMissense ranking."""

import gzip
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .rule_results import number

TABLE = Path(__file__).with_name("data") / "mane-windows.tsv.gz"


@lru_cache(maxsize=1)
def windows():
    result = defaultdict(list)
    with gzip.open(TABLE, "rt", encoding="ascii") as stream:
        for line in stream:
            gene, tx, acc, a, b, delta = line.split()
            result[gene, tx, acc].append((int(a), int(b), int(delta)))
    return result


def conserved(ann, aa, item):
    if ann.get("consequence") != "missense_variant":
        return
    if ann.get("projection_conflict") or ann.get("alphamissense") is not None:
        return
    if ann.get("alphamissense_applicable") is False:
        return
    acc, protein, raw = item
    value = number(raw, 0, 1)
    if value is None:
        return
    ref, pos, alt = aa
    key = ann.get("gene"), ann.get("transcript"), acc
    for a, b, delta in windows().get(key, ()):
        if a <= pos <= b and protein == f"{ref}{pos + delta}{alt}":
            return dict(
                score=value, accession=acc, substitution=protein,
                transcript=key[1], position=pos,
            )


def explain(hit):
    if not hit:
        return ""
    return (
        f"AlphaMissense {hit['score']:g} · {hit['accession']} "
        f"{hit['substitution']} · motif unique de 17 résidus identique "
        f"à {hit['transcript']} en {hit['position']} · autre correspondance"
    )
