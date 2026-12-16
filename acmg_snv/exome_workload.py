"""Measure frequency burden on both lists using the same PASS records."""

import json
from collections import Counter

from .exome_input import Allele
from .exome_population import Population
from .exome_score import frequent


def measure(keys, population):
    counts = Counter(alleles=len(keys), matched=0, frequent=0)
    for key in keys:
        c, p, ref, alt = key.split(":")
        a = Allele(c.removeprefix("chr"), int(p), ref, alt)
        site = population.lookup(a)
        if site:
            counts["matched"] += 1
            if frequent({}, {"common": False, "gnomad": site}):
                counts["frequent"] += 1
    return dict(counts)


def burden(positions, population):
    result = {}
    for cut in (20, 50, 100):
        keys = [k for k, rank in positions.items() if rank <= cut]
        result[cut] = measure(keys, population)
    return result


def workload(folder, stats, before, after, output):
    population = Population(folder)
    try:
        if population.status != stats["gnomad"]:
            raise ValueError("Changement des index gnomAD pendant le test.")
        report = stats["population_comparison"]
        report.update(
            release=population.status["release"],
            without_index=burden(before, population),
            with_index=burden(after, population),
        )
        path = output / "charge_revue.json"
        path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    finally:
        population.close()
