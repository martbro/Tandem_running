"""Inject both unphased alleles together, requiring a single AR pair hit."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.exome_rank import distinct, order
from catalogue.exome.evaluate import metrics
from catalogue.exome.replay import (
    backgrounds,
    hpo_index,
    scores,
    insert,
    site,
    targets,
    verify,
)


def choose(keys, occupied):
    sites = {site(key) for key in keys}
    names = [n for n in sorted(occupied) if not sites & occupied[n]]
    if names:
        digest = hashlib.sha256("|".join(sorted(keys)).encode()).hexdigest()
        return names[int(digest, 16) % len(names)]


def inject(base, targets, keys):
    rows, groups = base
    selected, events = targets
    updated = groups.copy()
    for key in keys:
        rows = insert((rows, updated), selected[key], events[key])
        for context, event in events[key].items():
            updated[context] = [*updated.get(context, []), event]
    return rows


def rank(rows, keys, gene, hits):
    if isinstance(hits, set):
        hits = dict.fromkeys(hits, 0.5)

    def weight(row):
        score, *rest = order(row)
        return (score - hits.get(row["gene"], 0), *rest)

    for r in distinct(sorted(rows, key=weight)):
        if r["gene"] != gene or r["mode"] != "AR":
            continue
        if {r["allele"], r["partner"]} == set(keys):
            return r["rank"]


def reviewable(events, a, b, gene):
    # Distinct unphased sites, same chromosome, both 0/1 by design.
    return any(key[0] == gene for key in events[a].keys() & events[b].keys())


def run(folder, names, resources):
    verify(folder, names, resources)
    labels = json.loads((folder / "pairs.json").read_text())
    base, occupied = backgrounds(folder, names)
    spikes = targets(folder)
    terms = hpo_index(resources / "research.sqlite")
    result = []
    for a, b, gene, pubs, positive in labels:
        name = choose([a, b], occupied)
        if not name:
            continue
        rows = inject(base[name], spikes, [a, b])
        hits = scores(terms, positive)
        result.append(
            {
                "plain": rank(rows, [a, b], gene, set()),
                "hpo": rank(rows, [a, b], gene, hits),
                "gene": gene,
                "background": name,
                "reviewable": reviewable(spikes[1], a, b, gene),
                "pubs": pubs,
            }
        )
    return report(result, len(labels) - len(result))


def report(rows, collisions):
    def summary(items):
        return {k: metrics([r[k] for r in items]) for k in ("plain", "hpo")}

    return {
        "collision": collisions,
        "reviewable": sum(r["reviewable"] for r in rows),
        "genes": len({r["gene"] for r in rows}),
        "pmids": len({p for r in rows for p in r["pubs"]}),
        "all": summary(rows),
        "background": {
            name: summary([r for r in rows if r["background"] == name])
            for name in sorted({r["background"] for r in rows})
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("names", nargs="+")
    p.add_argument("--directory", type=Path, required=True)
    args = p.parse_args()
    print(json.dumps(run(args.folder, args.names, args.directory), indent=2))
