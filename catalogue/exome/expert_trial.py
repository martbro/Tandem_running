"""Frozen ranking check on unseen genes with matched ClinVar controls."""

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_input import Allele
from catalogue.exome.benchmark import coding, intervals
from catalogue.exome.evaluate import metrics
from catalogue.exome.masked import cache, write_vcf
from catalogue.exome.pair_cases import exclusions
from catalogue.exome.pair_trial import choose, inject
from catalogue.exome.replay import backgrounds, distinct, order, targets, verify

CLASSES = {
    "Pathogenic": "positive",
    "Likely_pathogenic": "positive",
    "Benign": "control",
    "Likely_benign": "control",
}


EXPERT = "reviewed_by_expert_panel"
MULTIPLE = "criteria_provided,_multiple_submitters,_no_conflicts"


def parse(line, index, review=EXPERT):
    if f"CLNREVSTAT={review};" not in line:
        return
    chrom, pos, _, ref, alt, _, filt, info = line.rstrip().split("\t", 7)
    if not chrom.isdigit() or filt not in (".", "PASS"):
        return
    a = Allele(chrom, int(pos), ref, alt)
    if a.kind == "other" or not coding(index, chrom, a.pos):
        return
    data = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
    label = CLASSES.get(data.get("CLNSIG"))
    gene = data.get("GENEINFO", "")
    if (
        not label
        or not gene
        or "|" in gene
        or not int(data.get("ORIGIN", 0)) & 1
    ):
        return
    if data["CLNREVSTAT"] == review:
        return a, gene.split(":")[0], label


def excluded(packets, folders):
    keys, genes, _ = exclusions(packets)
    for folder in folders:
        pairs = json.loads((folder / "pairs.json").read_text())
        for a, b, gene, *_ in pairs:
            keys.update([a, b])
            genes.add(gene)
    return keys, genes


def select(vcf, packets, folders, previous=None):
    keys, genes = excluded(packets, folders)
    if previous:
        for gene, a, b in json.loads(previous.read_text()):
            keys.update([a, b])
            genes.add(gene)
    index = intervals()
    groups = defaultdict(lambda: defaultdict(dict))
    with gzip.open(vcf, "rt", encoding="utf-8") as src:
        for line in src:
            item = parse(line, index, MULTIPLE if previous else EXPERT)
            if item:
                a, gene, label = item
                if a.key not in keys and gene not in genes:
                    groups[gene][label][a.key] = a
    return groups


def matches(groups):
    def stable(a):
        return hashlib.sha256(a.key.encode()).digest()

    for gene, rows in sorted(groups.items()):
        positives = sorted(rows["positive"].values(), key=stable)
        controls = sorted(rows["control"].values(), key=stable)
        for a, b in zip(positives[:5], controls[:5]):
            if a.key != b.key:
                yield gene, a, b


def selection(args):
    groups = select(args.clinvar, args.packets, args.pairs, args.holdout)
    if not args.holdout:
        yield from matches(groups)
        return
    # Cap at one pair per unseen gene. Choose without using the ranks.
    first = {}
    for gene, a, b in matches(groups):
        first.setdefault(gene, (gene, a, b))
    order = sorted(first, key=lambda g: hashlib.sha256(g.encode()).digest())
    for gene in order[:500]:
        yield first[gene]


def prepare(args):
    with closing(readonly_db(args.directory / "research.sqlite")) as db:
        sha = db.execute(
            "SELECT sha256 FROM source WHERE name='clinvar'"
        ).fetchone()
    with args.clinvar.open("rb") as src:
        if not sha or hashlib.file_digest(src, "sha256").hexdigest() != sha[0]:
            raise ValueError("Instantané ClinVar différent de l’index.")
    if (args.folder / "spikes.db").exists():
        raise ValueError("Utiliser un dossier neuf.")
    rows, labels = {}, []
    for gene, a, b in selection(args):
        labels.append([gene, a.key, b.key])
        for item in (a, b):
            rows[item.key] = (item, "0/1", gene, [], [])
    if not labels:
        raise ValueError("Aucun appariement.")
    (args.folder / "controls.json").write_text(json.dumps(labels))
    write_vcf(args.folder, rows)
    cache(args.folder / "spikes.vcf", args.folder, args.directory)


def rank(base, spikes, key, gene):
    for row in distinct(sorted(inject(base, spikes, [key]), key=order)):
        if row["gene"] == gene and key in (row["allele"], row["partner"]):
            return row["rank"]


def run(args):
    verify(args.folder, args.names, args.directory)
    labels = json.loads((args.folder / "controls.json").read_text())
    base, occupied = backgrounds(args.folder, args.names)
    spikes = targets(args.folder)
    genes, positive, control = set(), [], []
    for gene, a, b in labels:
        name = choose([a, b], occupied)
        if name:
            genes.add(gene)
            positive.append(rank(base[name], spikes, a, gene))
            control.append(rank(base[name], spikes, b, gene))
    return {
        "genes": len(genes),
        "collision": len(labels) - len(positive),
        "positive": metrics(positive),
        "control": metrics(control),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("names", nargs="+")
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--clinvar", type=Path, required=True)
    p.add_argument("--packets", type=Path, required=True)
    p.add_argument("--pairs", type=Path, nargs=2, required=True)
    p.add_argument("--holdout", type=Path, help="Previous controls.json")
    args = p.parse_args()
    prepare(args)
    print(json.dumps(run(args), indent=2))
