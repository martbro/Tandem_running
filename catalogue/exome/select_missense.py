"""Freeze disjoint missense SNV controls before inspecting ranks."""

import argparse
import hashlib
import json
import sys
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.engine import Classifier
from acmg_snv.model import Variant
from catalogue.exome.expert_trial import select


CLINVAR = "cfdad8dd8215e51d385a34184fd20699dc840924182c14224bdf66d572e295e6"


def digest(key):
    return hashlib.sha256(key.encode()).digest()


def candidates(engine, gene, items):
    for key in sorted(items, key=digest):
        if items[key].kind != "SNV":
            continue
        allele = Variant.parse(key.replace(":", "-"))
        for ann in engine.panel_mane.lookup(allele):
            if ann["gene"] == gene and ann["consequence"] == "missense_variant":
                yield key, ann["transcript"]


def matched(engine, gene, group):
    controls = {}
    for key, tx in candidates(engine, gene, group["control"]):
        controls.setdefault(tx, key)
    for key, tx in candidates(engine, gene, group["positive"]):
        if tx in controls and key.split(":")[:2] != controls[tx].split(":")[:2]:
            return gene, key, controls[tx]


def choose(args):
    with args.clinvar.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if sha != CLINVAR:
        raise ValueError("Instantané ClinVar inattendu.")
    groups = select(args.clinvar, args.packets, args.pairs, args.expert)
    for gene, _, _ in json.loads(args.previous.read_text()):
        groups.pop(gene, None)
    if args.exclude:
        for gene, _, _ in json.loads(args.exclude.read_text()):
            groups.pop(gene, None)
    pairs = []
    with closing(Classifier()) as engine:
        for gene in sorted(groups, key=digest):
            group = groups[gene]
            if not group["positive"] or not group["control"]:
                continue
            row = matched(engine, gene, group)
            if row:
                pairs.append(row)
            if len(pairs) == 300:
                break
    return pairs


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("clinvar", "packets", "expert", "previous"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--pairs", type=Path, nargs=2, required=True)
    p.add_argument("--exclude", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    pairs = choose(args)
    with args.output.open("x", encoding="ascii", newline="") as stream:
        stream.write(json.dumps(pairs, indent=2) + "\n")
    print(len(pairs))
