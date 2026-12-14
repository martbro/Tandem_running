"""Extract biallelic common SNVs in the bundled reference intervals."""

import gzip
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db


def index():
    path = ROOT / "acmg_snv/data/mane-grch38-bases.sqlite"
    db = readonly_db(path)
    groups = defaultdict(list)
    for chrom, a, b in db.execute(
        "SELECT chrom,start,end FROM segment ORDER BY start"
    ):
        groups["chr" + chrom].append((a, b))
    db.close()
    return groups


def keys(source, bounds):
    for line in source:
        r = line.split("\t", 12)
        if r[11] != "single" or r[1] not in bounds:
            continue
        pos = int(r[3])
        ranges = bounds[r[1]]
        i = bisect_right(ranges, (pos, 10**10))
        if not i or pos > ranges[i - 1][1]:
            continue
        alleles = r[9]
        if r[6] == "-":
            alleles = alleles.translate(str.maketrans("ACTG", "TGAC"))
        pair = set(alleles.split("/"))
        if len(pair) == 2 and r[8] in pair and pair <= set("ACGT"):
            alt = (pair - {r[8]}).pop()
            yield f"{r[1]}:{pos}:{r[8]}:{alt}"


def build(path, output):
    with gzip.open(path, "rt") as source:
        candidates = sorted(set(keys(source, index())))
    with (
        open(output, "wb") as file,
        gzip.GzipFile(filename="", fileobj=file, mode="wb", mtime=0) as f,
    ):
        for key in candidates:
            f.write((key + "\n").encode())
    print(len(candidates))


if __name__ == "__main__":
    build(*sys.argv[1:])
