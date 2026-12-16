"""Optional AlphaMissense cache indexed in blocks on the user's local SSD."""

import gzip
import json
import sqlite3
import tempfile
import zlib
from contextlib import closing
from pathlib import Path

from .rule_comparison import protein
from .exome_windows import conserved


def blocks(path):
    previous = None
    data = {}
    with gzip.open(path, "rt") as source:
        for line in source:
            if line.startswith("#"):
                continue
            chrom, pos, ref, alt, build, acc, _tx, aa, value, _ = line.split(
                "\t"
            )
            if build != "hg38":
                raise ValueError("AlphaMissense hg38 requis.")
            if not 0 <= float(value) <= 1:
                raise ValueError("AlphaMissense hors de [0,1].")
            block = (chrom, int(pos) // 4096)
            if previous and block != previous:
                yield previous, data
                data = {}
            previous = block
            data[f"{pos}:{ref}:{alt}"] = [acc, aa, float(value)]
    if not data:
        raise ValueError("Fichier AlphaMissense vide.")
    yield previous, data


def install(path, folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        output = Path(tmp) / "alpha.sqlite"
        with closing(sqlite3.connect(output)) as db, db:
            db.execute("CREATE TABLE scores(chrom,bin,data)")
            for (chrom, slot), block in blocks(path):
                blob = zlib.compress(json.dumps(block).encode(), 1)
                db.execute(
                    "INSERT INTO scores VALUES(?,?,?)", (chrom, slot, blob)
                )
            db.execute("CREATE INDEX region ON scores(chrom,bin)")
        output.replace(folder / output.name)


def scores(db, allele, ann, atlas):
    aa = protein(ann)
    if not db or allele.kind != "SNV" or not aa:
        return None, None
    local = None
    region = ("chr" + allele.chrom, allele.pos // 4096)
    sql = "SELECT data FROM scores WHERE chrom=? AND bin=?"
    for (blob,) in db.execute(sql, region):
        data = json.loads(zlib.decompress(blob))
        item = data.get(f"{allele.pos}:{allele.ref}:{allele.alt}")
        if not item:
            continue
        if item[1] == "".join(map(str, aa)):
            sql = "SELECT 1 FROM mapping WHERE tx=? AND uniprot=?"
            if atlas.db.execute(
                sql, (ann.get("transcript"), item[0])
            ).fetchone():
                return item[2], None
        local = conserved(ann, aa, item)
    return None, local


def lookup(db, allele, ann, atlas):
    return scores(db, allele, ann, atlas)[0]
