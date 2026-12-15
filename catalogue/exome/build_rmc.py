"""Reconcile gnomAD regional missense constraint with versioned MANE."""

import argparse
import csv
import gzip
import hashlib
import json
import sys
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db
from acmg_snv.rule_comparison import amino_acid

RMC = "a2785f7873e87c68213ebe1c7e39a9d49431f92753f598955455fe4bfcceb0fe"
G19 = "4a32eacfeadfe3e401605a7d3f93e0301ddd2c52f90a46bc25e2db285c9e96be"


def proteins(path):
    seqs = {}
    with gzip.open(path, "rt", encoding="ascii") as handle:
        for line in handle:
            if line.startswith(">"):
                tx = line[1:].split("|")[0].split(".")[0]
                if tx in seqs:
                    raise ValueError(f"Transcrit ambigu {tx}.")
                seqs[tx] = ""
            else:
                seqs[tx] += line.strip()
    return seqs


def mapping(db, sequences):
    result = {}
    sql = "SELECT gene,tx,ensembl_tx,seq FROM mane WHERE ensembl_tx IS NOT NULL"
    for gene, tx, ensembl, seq in db.execute(sql):
        stable = ensembl.split(".")[0]
        if seq and sequences.get(stable) == seq:
            result[gene, stable] = (tx, seq)
    return result


def boundary(label, sequence):
    if not label[3:].isdigit():
        return
    pos = int(label[3:])
    if 1 <= pos <= len(sequence) and sequence[pos - 1] == amino_acid(label[:3]):
        return pos


def regions(path, index):
    with path.open(encoding="utf-8") as src:
        for r in csv.DictReader(src, delimiter="\t"):
            item = index.get((r["gene_name"], r["transcript"]))
            if not item:
                continue
            tx, seq = item
            start = boundary(r["start_aa"], seq)
            end = boundary(r["stop_aa"], seq)
            if start and end and start <= end:
                yield [tx, start, end, float(r["oe"]), float(r["p_value"])]


def build(path, fasta, output):
    for source, expected in [(path, RMC), (fasta, G19)]:
        with source.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != expected:
                raise ValueError(f"Source inattendue {source}")
    atlas = ROOT / "acmg_snv/data/pm1-atlas.sqlite"
    with closing(readonly_db(atlas)) as db:
        index = mapping(db, proteins(fasta))
    rows = sorted(regions(path, index))
    if not rows:
        raise ValueError("Aucune correspondance MANE.")
    doc = dict(regions=rows, rmc=RMC, gencode19=G19)
    output.write_bytes(gzip.compress(json.dumps(doc).encode(), mtime=0))
    print(len(rows), len({r[0] for r in rows}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rmc", type=Path)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.rmc, args.fasta, args.output)
