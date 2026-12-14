"""Generate held-out spike-ins for a public technical exome simulation."""

import argparse
import gzip
import hashlib
import json
import random
import sys
import zipfile
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db
from acmg_snv.model import Variant
from acmg_snv.varaico import DEFAULT_DB, LiteratureIndex


def intervals():
    regions = defaultdict(list)
    db = readonly_db(ROOT / "acmg_snv/data/mane-v1.5.sqlite")
    for (payload,) in db.execute("SELECT payload FROM transcript"):
        tx = json.loads(payload)
        for start, end, _ in tx["CDS"]:
            regions[tx["chrom"]].append((start, end))
    db.close()
    return {key: merge(bounds) for key, bounds in regions.items()}


def merge(bounds):
    result = []
    for a, b in sorted(bounds):
        if result and result[-1][1] >= a - 1:
            result[-1] = (result[-1][0], max(result[-1][1], b))
        else:
            result.append((a, b))
    return result


def coding(index, chrom, pos):
    bounds = index.get(chrom, [])
    i = bisect_right(bounds, (pos, 10**10))
    return i > 0 and pos <= bounds[i - 1][1]


def background(path, index, output):
    positions = set()
    with gzip.open(path, "rt") as source, output.open("w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCASE\n"
        )
        for line in source:
            if line.startswith("#"):
                continue
            chrom, pos = line.split("\t", 2)[:2]
            chrom = chrom.removeprefix("chr")
            if not coding(index, chrom, int(pos)):
                continue
            row = line.rstrip().split("\t")
            if row[6] != "PASS" or len(row) != 10:
                continue
            gt = row[9].split(":")[row[8].split(":").index("GT")]
            positions.add((chrom, int(pos)))
            out.write(
                f"{chrom}\t{pos}\t.\t{row[3]}\t{row[4]}\t.\tPASS\t.\tGT\t{gt}\n"
            )
    return positions


def packet_allele(item):
    if item.get("interpretationStatus") != "CAUSATIVE":
        return
    call = item.get("variantInterpretation", {})
    if call.get("acmgPathogenicityClassification") not in {
        "PATHOGENIC",
        "LIKELY_PATHOGENIC",
    }:
        return
    desc = call.get("variationDescriptor", {})
    record = desc.get("vcfRecord", {})
    if record.get("genomeAssembly") not in {"GRCh38", "hg38"}:
        return
    try:
        v = Variant(
            record["chrom"], int(record["pos"]), record["ref"], record["alt"]
        )
    except (ValueError, KeyError, TypeError):
        return
    state = desc.get("allelicState", {}).get("label")
    gt = {"heterozygous": "0/1", "homozygous": "1/1"}.get(state)
    if gt and v.chrom.isdigit():
        return v, gt


def packets(path, index, occupied):
    candidates = {}
    with zipfile.ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            if not name.endswith(".json"):
                continue
            data = json.loads(archive.read(name))
            interpretations = data.get("interpretations", [])
            if len(interpretations) != 1:
                continue
            case = interpretations[0]
            items = case.get("diagnosis", {}).get("genomicInterpretations", [])
            if case.get("progressStatus") != "SOLVED" or len(items) != 1:
                continue
            allele = packet_allele(items[0])
            if allele:
                v, gt = allele
                if (v.chrom, v.pos) not in occupied and coding(
                    index, v.chrom, v.pos
                ):
                    candidates[v.key] = (v, gt)
    return candidates


def remove_clinvar(path, candidates):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt = line.split("\t", 5)[:5]
            chrom = chrom.removeprefix("chr")
            for base in alt.split(","):
                candidates.pop(f"chr{chrom}:{pos}:{ref}:{base}", None)


def select(args, candidates):
    data = ROOT / "acmg_snv/data"
    expert = readonly_db(data / "clingen-evidence.sqlite")
    atlas = readonly_db(data / "pm1-atlas.sqlite")
    for db, table in [
        (expert, "expert"),
        (expert, "study"),
        (atlas, "clinical"),
    ]:
        for (key,) in db.execute(f"SELECT allele FROM {table}"):
            candidates.pop(key, None)
    expert.close()
    atlas.close()
    lit = LiteratureIndex(DEFAULT_DB)
    keys = sorted(candidates)
    random.Random(args.seed).shuffle(keys)
    selected = []
    for key in keys:
        v, gt = candidates[key]
        if not lit.lookup(v)["indexed"]:
            selected.append((v, gt))
        if len(selected) >= args.size:
            break
    lit.close()
    return selected


def main(args):
    args.out.mkdir(exist_ok=True, parents=True)
    index = intervals()
    occupied = background(args.giab, index, args.out / "background.vcf")
    candidates = packets(args.packets, index, occupied)
    print("Coding background", len(occupied), "targets", len(candidates))
    remove_clinvar(args.clinvar, candidates)
    selected = select(args, candidates)
    with (args.out / "targets.tsv").open("w") as out:
        for v, gt in selected:
            out.write(f"{v.key}\t{gt}\n")
    with args.clinvar.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    (args.out / "clinvar.sha256").write_text(digest)
    print("Selected", len(selected))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("giab", "packets", "clinvar", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--size", type=int, default=100)
    parser.add_argument("--seed", type=int, default=72026)
    main(parser.parse_args())
