"""Measure changes in review workload when enabling local population data."""

import csv
import shutil
import sqlite3
import tempfile
from contextlib import closing

from .exome import analyze
from .exome_data import Research, default_folder
from .exome_workload import workload
from .exome_rank import ranked_cases


class WithoutPopulation(Research):
    """Keep the other sources, including frequencies supplied in VEP."""

    def __init__(self, *args):
        super().__init__(*args)
        self.hide_frequency = True


def positions(rows):
    result = {}
    for row in rows:
        if row["category"] == "primary":
            for key in (row["allele"], row["partner"]):
                if key:
                    result[key] = row["rank"]
    return result


def changes(before, after, cut):
    a = {k for k, rank in before.items() if rank <= cut}
    b = {k for k, rank in after.items() if rank <= cut}
    return {
        "without": len(a),
        "with": len(b),
        "retained": len(a & b),
        "exited": len(a - b),
        "entered": len(b - a),
    }


def coverage(inventory):
    if not inventory["files"]:
        raise ValueError("Comparaison impossible sans index gnomAD.")
    return not inventory["missing"] and not any(
        item["extract"] for item in inventory["files"].values()
    )


def compare(before, after, stats, output):
    complete = coverage(stats["gnomad"])
    with (output / "comparaison.tsv").open(
        "w", encoding="utf-8-sig", newline=""
    ) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["allele", "rang_sans_index", "rang_avec_index"])
        for key in sorted(before.keys() | after.keys()):
            writer.writerow([key, before.get(key), after.get(key)])
    stats["population_comparison"] = {
        "complete": complete,
        "alleles": {k: changes(before, after, k) for k in (20, 50, 100)},
    }


def paired(db, engine, stream, settings, stage):
    if not settings.get("compare_population"):
        return analyze(db, engine, stream, settings)
    with (
        tempfile.TemporaryFile(mode="w+t", encoding="utf8", dir=stage) as src,
        closing(sqlite3.connect("")) as baseline,
    ):
        shutil.copyfileobj(stream, src)
        src.seek(0)
        stats = analyze(db, engine, src, settings)
        coverage(stats["gnomad"])
        src.seek(0)
        other = analyze(
            baseline, engine, src, settings, provider=WithoutPopulation
        )
        for key in ("sources", "gnomad", "spliceai", "alpha_index", "ontology"):
            if stats.get(key) != other.get(key):
                raise ValueError("Changement des ressources pendant le test.")
        before = positions(ranked_cases(baseline))
    after = positions(ranked_cases(db))
    compare(before, after, stats, stage)
    folder = settings.get("directory") or default_folder()
    workload(folder, stats, before, after, stage)
    return stats
