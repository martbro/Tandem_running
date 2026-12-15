"""Measure paired wins and losses on identical masked public simulations."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.exome_compare import coverage
from catalogue.exome.replay import run


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").digest()


def metadata(folder, name):
    return json.loads((folder / f"{name}.json").read_text())


def check(left, right, names):
    files = ["labels.json", "spikes.vcf"]
    files.extend(f"{n}.coding.vcf" for n in names)
    for name in files:
        if digest(left / name) != digest(right / name):
            raise ValueError(f"Séries différentes pour {name}.")
    a, b = [metadata(folder, "spikes") for folder in (left, right)]
    if a["gnomad"]["files"] or not coverage(b["gnomad"]):
        raise ValueError("Comparer sans index puis avec 24 index complets.")
    for key in ("sources", "alpha_index", "alpha_sha256", "spliceai"):
        if a.get(key) != b.get(key):
            raise ValueError(f"Ressources différentes pour {key}.")


def changes(rows, key, limit):
    def hit(r):
        return r[key] is not None and r[key] <= limit

    flags = [(hit(a), hit(b)) for a, b in rows]
    return {
        "without": sum(a for a, _ in flags),
        "with": sum(b for _, b in flags),
        "gained": sum(b and not a for a, b in flags),
        "lost": sum(a and not b for a, b in flags),
    }


def compare(left, right, names, directory):
    check(left, right, names)
    a, excluded = run(left, directory, names)
    b, other = run(right, directory, names)
    rows = list(zip(a, b, strict=True))
    if excluded != other or any(
        x["background"] != y["background"] for x, y in rows
    ):
        raise ValueError("Affectation différente des fonds GIAB.")
    report = {"cases": len(rows), "collision": excluded}
    for key in ("plain", "hpo"):
        report[key] = {k: changes(rows, key, k) for k in (5, 10, 20, 50, 100)}
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("without", type=Path)
    p.add_argument("with_index", type=Path)
    p.add_argument("names", nargs="+")
    p.add_argument("--directory", type=Path, required=True)
    args = p.parse_args()
    result = compare(args.without, args.with_index, args.names, args.directory)
    print(json.dumps(result, indent=2))
