"""Hold out coding two-allele diagnoses from public Phenopackets."""

import argparse
import json
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from catalogue.exome.masked import cache, cases, intervals, parse, write_vcf


def exclusions(archive):
    keys, genes, papers = set(), set(), set()
    for a, _, gene, refs, _ in cases(archive):
        keys.add(a.key)
        genes.add(gene)
        papers.update(refs)
    return keys, genes, papers


def candidate(item, index):
    if item.get("interpretationStatus") != "CAUSATIVE":
        return
    call = item.get("variantInterpretation", {})
    if call.get("acmgPathogenicityClassification") not in {
        "PATHOGENIC",
        "LIKELY_PATHOGENIC",
    }:
        return
    desc = call.get("variationDescriptor") or {}
    parsed = parse(desc, index)
    gene = desc.get("geneContext", {}).get("symbol")
    if parsed and parsed[1] == "0/1" and gene:
        return parsed[0], gene


def diagnosis(packet, index):
    rows = packet.get("interpretations", [])
    if len(rows) != 1 or rows[0].get("progressStatus") != "SOLVED":
        return
    items = rows[0].get("diagnosis", {}).get("genomicInterpretations", [])
    if len(items) != 2:
        return
    a, b = [candidate(i, index) for i in items]
    if not a or not b or a[1] != b[1]:
        return
    if a[0].chrom != b[0].chrom or a[0].pos == b[0].pos:
        return
    refs = packet.get("metaData", {}).get("externalReferences", [])
    pubs = {r["id"] for r in refs if r.get("id", "").startswith("PMID:")}
    terms = {
        x["type"]["id"]
        for x in packet.get("phenotypicFeatures", [])
        if not x.get("excluded") and x.get("type", {}).get("id")
    }
    if pubs:
        return a[0], b[0], a[1], pubs, sorted(terms)


def split(path, dev, replication):
    used, genes, papers = exclusions(path)
    initial = {r.split()[0] for r in dev.read_text().splitlines()}
    used.update(initial)
    if replication:
        genes = {g for a, _, g, _, _ in cases(path) if a.key in initial}
        for a, b, gene, pubs, _ in heldout(path, dev):
            used.update([a.key, b.key])
            genes.add(gene)
            papers.update(pubs)
    return used, genes, papers


def heldout(path, dev, replication=False):
    used, genes, papers = split(path, dev, replication)
    index = intervals()
    with zipfile.ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            if not name.endswith(".json"):
                continue
            row = diagnosis(json.loads(archive.read(name)), index)
            if not row:
                continue
            a, b, gene, pubs, terms = row
            if genes & {gene} or papers & pubs or used & {a.key, b.key}:
                continue
            used.update([a.key, b.key])
            yield a, b, gene, pubs, terms


def prepare(folder, path, dev, resources, replication=False):
    if (folder / "spikes.db").exists():
        raise ValueError("Cache de cibles déjà présent.")
    folder.mkdir(exist_ok=True, parents=True)
    labels, rows = [], {}
    for a, b, gene, pubs, terms in heldout(path, dev, replication):
        labels.append([*sorted([a.key, b.key]), gene, sorted(pubs), terms])
        for v in (a, b):
            rows[v.key] = (v, "0/1", gene, pubs, terms)
    if not labels:
        raise ValueError("Aucune paire après exclusions.")
    print("Paires distinctes", len(labels), flush=True)
    (folder / "pairs.json").write_text(json.dumps(labels))
    write_vcf(folder, rows)
    cache(folder / "spikes.vcf", folder, resources)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--packets", type=Path, required=True)
    p.add_argument("--dev", type=Path, required=True)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--replication", action="store_true")
    args = p.parse_args()
    prepare(
        args.folder, args.packets, args.dev, args.directory, args.replication
    )
