"""Local splice predictions, strictly qualified by assembly, allele and gene."""

import gzip
import hashlib
import re
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

from .ann_reference import primary_chromosome


def scores(info, alt):
    result = {}
    for token in info.split(";"):
        if not token.startswith("SpliceAI="):
            continue
        for item in token[9:].split(","):
            data = item.split("|")
            if data[0].upper() != alt or len(data) != 10 or not data[1]:
                continue
            if "." in data[2:6]:
                continue
            ds = tuple(map(float, data[2:6]))
            if not all(0 <= v <= 1 for v in ds):
                raise ValueError("Delta SpliceAI invalide.")
            gene = data[1].upper()
            if gene in result and ds != result[gene]:
                raise ValueError("Deltas SpliceAI contradictoires pour " + gene)
            result[gene] = ds
    return result


def entries(stream):
    assembly = False
    for line in stream:
        if line.startswith(("##reference=", "##assembly=", "##contig=")):
            if re.search(r"GRCh37|hg19|b37", line, re.IGNORECASE):
                raise ValueError("SpliceAI GRCh38 requis.")
            if re.search(r"GRCh38|hg38", line, re.IGNORECASE):
                assembly = True
        if line.startswith("#"):
            continue
        if not assembly:
            raise ValueError("Déclarer GRCh38 dans l’en-tête SpliceAI.")
        c, p, _, ref, alts, _, filt, info = line.strip().split("\t")[:8]
        chrom = primary_chromosome(c)
        if not chrom or filt not in {".", "PASS"}:
            continue
        for alt in alts.upper().split(","):
            key = f"chr{chrom}:{int(p)}:{ref.upper()}:{alt}"
            for gene, ds in scores(info, alt).items():
                yield key, gene, *ds


def ingest(db, path):
    opener = gzip.open if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt", encoding="utf-8") as f:
        cur = db.executemany(
            "INSERT INTO delta VALUES(?,?,?,?,?,?)", entries(f)
        )
    if not cur.rowcount:
        raise ValueError(f"Aucune prédiction SpliceAI dans {path}.")
    with path.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    db.execute("INSERT INTO source VALUES(?,?)", (sha, cur.rowcount))
    print(path.name, sha, cur.rowcount)


def install(args):
    folder = Path(args.directory)
    folder.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        staged = Path(tmp) / "splice.sqlite"
        with closing(sqlite3.connect(staged)) as db, db:
            db.execute("""CREATE TABLE delta(allele,gene,ag,al,dg,dl,
                PRIMARY KEY(allele,gene)) WITHOUT ROWID""")
            db.execute("CREATE TABLE source(sha256,sites)")
            for path in args.inputs:
                ingest(db, Path(path))
        staged.replace(folder / staged.name)


def lookup(db, a, line):
    values = {}
    if db:
        sql = "SELECT gene,ag,al,dg,dl FROM delta WHERE allele=?"
        for gene, *ds in db.execute(sql, (a.key,)):
            values[gene] = ("SpliceAI local GRCh38", ds)
    if "SpliceAI=" in line:
        for gene, ds in scores(line.split("\t")[7].strip(), a.alt).items():
            values[gene] = ("VCF INFO/SpliceAI", ds)
    return values


def apply(row, values):
    gene = row.get("gene")
    if gene in values and row.get("spliceai") is None:
        source, ds = values[gene]
        row.update(
            spliceai=max(ds),
            spliceai_source=source,
            spliceai_donor_loss=ds[3],
            spliceai_deltas=ds,
            spliceai_complete=True,
        )
