"""Audit masked background shortlists against offline gnomAD exomes."""

import argparse
import json
import sys
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_compare import coverage, positions
from acmg_snv.exome_input import Allele
from acmg_snv.exome_population import Population
from acmg_snv.exome_rank import ranked_cases
from acmg_snv.exome_score import frequent


def shortlist(path):
    meta = json.loads(path.with_suffix(".json").read_text())
    if meta["gnomad"]["files"]:
        raise ValueError("Il faut un fond sans index gnomAD.")
    with closing(readonly_db(path)) as db:
        ranks = positions(ranked_cases(db))
    return {key for key, rank in ranks.items() if rank <= 50}


def counts(keys, index):
    hits = common = 0
    for key in keys:
        c, p, ref, alt = key.split(":")
        site = index.lookup(Allele(c.removeprefix("chr"), int(p), ref, alt))
        if site:
            hits += 1
            common += frequent({}, {"common": False, "gnomad": site})
    return {"alleles": len(keys), "pass": hits, "frequent": common}


def pooled(keys, path):
    with path.open("x", encoding="ascii", newline="") as out:
        print("##fileformat=VCFv4.2", file=out)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", file=out)
        for key in sorted(keys):
            c, p, ref, alt = key.split(":")
            print(c, p, ".", ref, alt, ".", "PASS", ".", sep="\t", file=out)


def trial(folder, names, directory, vcf=None):
    groups = {name: shortlist(folder / (name + ".db")) for name in names}
    groups["distinct"] = set().union(*groups.values())
    if vcf:
        pooled(groups["distinct"], vcf)
    with closing(Population(directory)) as index:
        return {
            "complete": coverage(index.status),
            "top50": {k: counts(v, index) for k, v in groups.items()},
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("names", nargs="+")
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--pooled-vcf", type=Path)
    args = p.parse_args()
    result = trial(args.folder, args.names, args.directory, args.pooled_vcf)
    print(json.dumps(result, indent=2))
