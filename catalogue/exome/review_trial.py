"""Audit missed positives and independent AR review on masked caches."""

import argparse
import json
import sys
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_rank import alternatives, secondary_order, unpack
from catalogue.exome.expert_trial import rank as single_rank
from catalogue.exome.pair_trial import choose, inject, rank
from catalogue.exome.replay import backgrounds, targets, verify


def candidates(folder):
    result = defaultdict(list)
    with closing(readonly_db(folder / "spikes.db")) as db:
        sql = "SELECT category,payload FROM candidates"
        for category, blob in db.execute(sql):
            row = dict(unpack(blob), category=category)
            result[row["allele"], row["gene"]].append(row)
    return result


def diagnosis(items):
    primary = [r for r in items if r["category"] == "primary"]
    if not primary:
        return "outside_primary"
    top = max(primary, key=lambda r: (r["priority"], r["tie"]))
    if top["priority"] < 0:
        return "negative_priority"
    if top["priority"] == 0:
        return "zero_priority"
    return "positive_priority"


def missed(folder, names, directory):
    verify(folder, names, directory)
    base, occupied = backgrounds(folder, names)
    spikes, rows = targets(folder), candidates(folder)
    labels = json.loads((folder / "controls.json").read_text())
    reasons, effects, ranks = Counter(), Counter(), Counter()
    for gene, a, b in labels:
        name = choose([a, b], occupied)
        if not name:
            continue
        pos = single_rank(base[name], spikes, a, gene)
        if pos and pos <= 50:
            continue
        ranks["absent" if not pos else "51-100" if pos <= 100 else ">100"] += 1
        items = rows[a, gene]
        reasons[diagnosis(items)] += 1
        effect = max(items, key=lambda r: r["priority"], default={})
        effects[effect.get("effect") or "unknown"] += 1
    return dict(priority=reasons, effect=effects, rank=ranks)


def additional(base, events, keys, gene):
    groups = base[1].copy()
    for key in keys:
        for group, row in events[key].items():
            groups[group] = [*groups.get(group, []), row]
    rows = sorted(alternatives(groups.values()), key=secondary_order)
    for i, row in enumerate(rows, 1):
        if not row["bonus"] or row["gene"] != gene:
            continue
        if {row["allele"], row["partner"]} == set(keys):
            return i


def pairs(folder, names, directory):
    verify(folder, names, directory)
    labels = json.loads((folder / "pairs.json").read_text())
    base, occupied = backgrounds(folder, names)
    spikes = targets(folder)
    counts = Counter()
    for a, b, gene, *_ in labels:
        name = choose([a, b], occupied)
        if not name:
            continue
        counts["cases"] += 1
        rows = inject(base[name], spikes, [a, b])
        main = rank(rows, [a, b], gene, {})
        extra = additional(base[name], spikes[1], [a, b], gene)
        if main and main <= 50:
            counts["main_top50"] += 1
        else:
            for n in (5, 10, 20, 50):
                if extra and extra <= n:
                    counts[f"additional_top{n}"] += 1
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("controls", type=Path)
    parser.add_argument("series", type=Path, nargs="+")
    parser.add_argument("--directory", type=Path, required=True)
    args = parser.parse_args()
    names = ["HG004", "HG006"]
    result = {
        "missed": missed(args.controls, names, args.directory),
        "pairs_without_hpo": [
            pairs(f, names, args.directory) for f in args.series
        ],
    }
    print(json.dumps(result, indent=2))
