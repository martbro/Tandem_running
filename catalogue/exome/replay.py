"""One distinct held-out allele per simulation, with paired HPO comparison."""

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_hpo import NAME, status
from acmg_snv.exome_rank import (
    distinct,
    grouped_pairs,
    make_row,
    order,
    recessive_groups,
)
from catalogue.exome.evaluate import metrics


def inputs(path):
    sql = """SELECT allele,gene,disease,mode,priority,tie,base,category
           FROM candidates WHERE category='primary'"""
    with closing(readonly_db(path)) as db:
        return list(db.execute(sql)), recessive_groups(db)


def targets(folder):
    rows, groups = inputs(folder / "spikes.db")
    selected = defaultdict(list)
    for row in rows:
        selected[row[0]].append(row)
    events = defaultdict(dict)
    for group, variants in groups.items():
        for variant in variants:
            events[variant["allele"]][group] = variant
    return selected, events


def materialize(rows, groups):
    paired = grouped_pairs(groups)
    for row in rows:
        yield make_row(row, {})
        if row[:4] in paired:
            yield make_row(row, paired)


def raw_item(r):
    return tuple(
        r[k]
        for k in (
            "allele",
            "gene",
            "disease",
            "mode",
            "priority",
            "tie",
            "score",
            "category",
        )
    )


def insert(base, items, events):
    # Only the matching indication and transcript can gain a new pair.
    rows, groups = base
    if not events:
        return rows + list(materialize(items, []))
    changed = {}
    for key, v in events.items():
        group = [*groups.get(key, []), v]
        group.sort(key=lambda r: (-r["priority"], r["allele"]))
        changed[key] = group
    affected = {k[:2] for k in changed}
    same = [r for r in rows if (r["gene"], r["disease"]) not in affected]
    replace = [
        r
        for r in rows
        if not r["partner"] and (r["gene"], r["disease"]) in affected
    ]
    related = [raw_item(r) for r in replace]
    for key, group in groups.items():
        if key[:2] in affected:
            changed.setdefault(key, group)
    return same + list(materialize(related + items, changed.values()))


def position(rows, key, hits):
    # No PP4 and integral starting scores. The HPO bonus is constant per
    # gene and cannot move a negative priority into the pairing pool.
    if not rows:
        return None, None
    if isinstance(hits, set):
        hits = dict.fromkeys(hits, 0.5)

    def sort_key(r):
        score, *rest = order(r)
        return (score - hits.get(r["gene"], 0), *rest)

    subset = contenders(rows, key, hits)
    for row in distinct(sorted(subset, key=sort_key if hits else order)):
        if key in (row["allele"], row["partner"]):
            return row["rank"], row["gene"]
    return None, None


def contenders(rows, key, hits):
    # The best singleton cannot be removed unless this allele already ranks.
    def score(r):
        return r["priority"] + hits.get(r["gene"], 0)

    floor = max(
        (score(r) for r in rows if r["allele"] == key and not r["partner"]),
        default=None,
    )
    if floor is None:
        return rows
    return (r for r in rows if score(r) >= floor)


def hpo_index(path):
    terms = defaultdict(dict)
    semantic = path.with_name(NAME)
    with closing(readonly_db(path)) as db:
        if not semantic.exists():
            for gene, term in db.execute("SELECT gene,term FROM hpo"):
                terms[term][gene] = 0.5
            return terms
        with closing(readonly_db(semantic)) as index:
            status(index, db)
            sql = "SELECT gene,term,weight FROM match"
            for gene, term, weight in index.execute(sql):
                terms[term][gene] = weight
            for old, term in index.execute("SELECT old,term FROM alias"):
                terms[old] = terms[term]
    return terms


def scores(terms, positive):
    hits = {}
    for term in positive:
        for gene, weight in terms[term].items():
            hits[gene] = max(weight, hits.get(gene, 0))
    return hits


def backgrounds(folder, names):
    base = {}
    occupied = {}
    for name in names:
        path = folder / (name + ".db")
        rows, groups = inputs(path)
        base[name] = (list(materialize(rows, groups.values())), groups)
        with closing(readonly_db(path)) as db:
            occupied[name] = {
                site(k)
                for (k,) in db.execute("SELECT DISTINCT allele FROM candidates")
            }
    return base, occupied


def site(key):
    return tuple(key.split(":")[:2])


def choose(key, occupied):
    available = [n for n in sorted(occupied) if site(key) not in occupied[n]]
    if available:
        seed = hashlib.sha256(key.encode()).hexdigest()
        return available[int(seed, 16) % len(available)]


def simulation(key, label, base, targets, terms):
    kind, gt, gene, _pubs, positive = label
    selected, events = targets
    rows = insert(base, selected[key], events[key]) if selected[key] else []
    hits = scores(terms, positive)
    plain, g1 = position(rows, key, set())
    hpo, g2 = position(rows, key, hits)
    return {
        "kind": kind,
        "gt": gt,
        "plain": plain,
        "hpo": hpo,
        "same_gene": g1 == gene,
        "hpo_same_gene": g2 == gene,
    }


def verify(folder, names, resources):
    def stats(name):
        return json.loads((folder / (name + ".json")).read_text())

    reference = stats("spikes")
    for name in names:
        current = stats(name)
        for k in (
            "sources",
            "alpha_index",
            "alpha_sha256",
            "gnomad",
            "spliceai",
        ):
            if current.get(k) != reference.get(k):
                raise ValueError("Ressources incompatibles.")
    with closing(readonly_db(resources / "research.sqlite")) as db:
        sha = db.execute(
            "SELECT sha256 FROM source WHERE name='hpo'"
        ).fetchone()
        if not sha or not any(
            r[:2] == ["hpo", sha[0]] for r in reference["sources"]
        ):
            raise ValueError("Version HPO différente.")


def run(folder, resources, names):
    verify(folder, names, resources)
    labels = json.loads((folder / "labels.json").read_text())
    base, occupied = backgrounds(folder, names)
    spikes = targets(folder)
    terms = hpo_index(resources / "research.sqlite")
    result = []
    for key, label in sorted(labels.items()):
        name = choose(key, occupied)
        if name:
            r = simulation(key, label, base[name], spikes, terms)
            result.append(dict(r, background=name))
    if not result:
        raise ValueError("Aucune cible évaluable.")
    return result, len(labels) - len(result)


def summary(rows):
    scores = {}
    for condition in ("plain", "hpo"):
        scores[condition] = metrics([r[condition] for r in rows])
        match = "same_gene" if condition == "plain" else "hpo_same_gene"
        scores[condition]["same_gene_top50"] = sum(
            r[match] and r[condition] <= 50 for r in rows
        )
    return scores


def report(rows, excluded):
    result = {"all": summary(rows), "collision": excluded}
    for key in ("background", "kind", "gt"):
        result[key] = {
            v: summary([r for r in rows if r[key] == v])
            for v in sorted({r[key] for r in rows})
        }
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("names", nargs="+")
    args = p.parse_args()
    rows, excluded = run(args.folder, args.directory, args.names)
    print(json.dumps(report(rows, excluded), indent=2))
