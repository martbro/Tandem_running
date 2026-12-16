"""Generate one-to-one local matches between MANE and reviewed UniProt."""

import argparse
import gzip
import hashlib
import re
import sqlite3
from collections import defaultdict
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / "acmg_snv" / "data"
SHA = "97e06262e2679f9541d1b10245f480f1cd82e00a79e2c99db032e6669dd5b48d"


def sequences(path):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA:
            raise ValueError("Instantané UniProt inattendu.")
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for record in stream.read().split(">"):
            header, _, text = record.partition("\n")
            gene = re.search(r" OX=9606 GN=(\S+)", header)
            if header.startswith("sp|") and gene:
                yield gene[1], header.split("|")[1], "".join(text.split())


def unique(seq):
    index = {}
    for i in range(len(seq) - 16):
        motif = seq[i:i + 17]
        index[motif] = None if motif in index else i + 9
    return index


def intervals(mane, uniprot):
    other = unique(uniprot)
    group = None
    for motif, pos in unique(mane).items():
        offset = other.get(motif)
        if not pos or not offset or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+",
                                                     motif):
            continue
        if group and group[1] + 1 == pos and group[2] == offset - pos:
            group[1] = pos
        else:
            if group:
                yield group
            group = [pos, pos, offset - pos]
    if group:
        yield group


def build(path, output):
    proteins = defaultdict(list)
    for gene, acc, seq in sequences(path):
        proteins[gene].append((acc, seq))
    query = "SELECT gene,tx,seq FROM mane WHERE seq IS NOT NULL ORDER BY tx"
    db = (ROOT / "pm1-atlas.sqlite").as_uri() + "?mode=ro"
    with (
        closing(sqlite3.connect(db, uri=True)) as atlas,
        output.open("xb") as f,
    ):
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as out:
            for gene, tx, seq in atlas.execute(query):
                if len(proteins[gene]) != 1:
                    continue
                acc, canonical = proteins[gene][0]
                mapped = atlas.execute(
                    "SELECT 1 FROM mapping WHERE tx=? AND uniprot=?", (tx, acc)
                ).fetchone()
                if mapped:
                    continue
                for a, b, d in intervals(seq, canonical):
                    line = f"{gene}\t{tx}\t{acc}\t{a}\t{b}\t{d}\n"
                    out.write(line.encode("ascii"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fasta", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    build(args.fasta, args.output)
