"""Inject one target per simulation after identical, allele-local annotation."""

import argparse
import io
import json
import sqlite3
import statistics
import sys
import time
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.engine import Classifier
from acmg_snv.exome import analyze
from acmg_snv.exome_rank import ranked_cases


def target_stream(folder):
    stream = io.StringIO()
    with (folder / "background.vcf").open() as f:
        stream.write(next(f))
        stream.write(next(f))
    for line in (folder / "targets.tsv").read_text().splitlines():
        key, gt = line.split()
        c, p, r, a = key.split(":")
        fields = [c, p, ".", r, a, ".", "PASS", ".", "GT", gt]
        stream.write("\t".join(fields) + "\n")
    stream.seek(0)
    return stream


def check_sources(folder, stats):
    if not stats["public_index"]:
        return
    used = {name: sha for name, sha, _ in stats["sources"]}
    expected = (folder / "clinvar.sha256").read_text().strip()
    if used.get("clinvar") != expected:
        raise ValueError("Recréer les cibles avec le même ClinVar.")


def prepare(engine, folder, resources, output):
    options = {"directory": resources}
    with (
        closing(sqlite3.connect(output / "base.db")) as db,
        (folder / "background.vcf").open() as stream,
    ):
        start = time.monotonic()
        stats = analyze(db, engine, stream, options)
        stats["seconds"] = round(time.monotonic() - start, 1)
    check_sources(folder, stats)
    with closing(sqlite3.connect(output / "spikes.db")) as db:
        target_stats = analyze(db, engine, target_stream(folder), options)
        for key in ("public_index", "alpha_index", "sources"):
            if stats.get(key) != target_stats.get(key):
                raise ValueError("Ressources modifiées pendant la simulation.")
    return stats


def position(db, key):
    for row in ranked_cases(db):
        if row["category"] != "primary":
            continue
        if key in (row["allele"], row["partner"]):
            return row["rank"]
    return None


def replay(output):
    with closing(sqlite3.connect(output / "base.db")) as db:
        db.execute("ATTACH DATABASE ? AS spikes", (str(output / "spikes.db"),))
        sql = "SELECT DISTINCT allele FROM spikes.candidates ORDER BY allele"
        targets = list(db.execute(sql))
        for (key,) in targets:
            db.execute("SAVEPOINT single_case")
            db.execute(
                "INSERT INTO main.candidates SELECT * FROM spikes.candidates "
                "WHERE allele=?",
                (key,),
            )
            yield position(db, key)
            db.execute("ROLLBACK TO single_case")
            db.execute("RELEASE single_case")


def metrics(ranks):
    found = sorted(x for x in ranks if x is not None)
    if not ranks:
        raise ValueError("Aucune cible après exclusions.")
    return {
        "cases": len(ranks),
        "mrr": round(sum(1 / r for r in found) / len(ranks), 4),
        "outside_primary": len(ranks) - len(found),
        "median_rank_when_ranked": statistics.median(found) if found else None,
        "hits": {
            k: sum(r <= k for r in found) for k in (1, 5, 10, 20, 50, 100)
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--directory", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir()
    with closing(Classifier()) as engine:
        stats = prepare(engine, args.folder, args.directory, args.output)
    print(json.dumps(stats))
    print(json.dumps(metrics(list(replay(args.output)))))
