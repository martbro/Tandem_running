"""Measure incremental yield at equal maximum budgets on blinded cases."""

import json
from collections import Counter, defaultdict
from contextlib import closing
from itertools import islice

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_rank import distinct, order
from acmg_snv.exome_shortlist import candidates, select
from catalogue.exome.pair_trial import choose, inject
from catalogue.exome.replay import backgrounds, targets

NAMES = ("HG004", "HG006")


def read_extras(path, window_test=False):
    with closing(readonly_db(path)) as db:
        return list(candidates(db, window_test))


def match(rows, key, gene):
    return any(
        key in (r["allele"], r["partner"]) and gene == r["gene"]
        for r in rows
    )


def measure(rows, items, key, gene):
    main = list(islice(distinct(sorted(rows, key=order)), 60))
    extra = select(items, main)
    top50 = match(main[:50], key, gene)
    top60 = top50 or match(main[50:], key, gene)
    plus = top50 or match(extra, key, gene)
    return dict(
        cases=1, top20=match(main[:20], key, gene), top50=top50,
        top60=top60, top50_plus10=plus, gained=plus and not top60,
        lost=top60 and not plus, extra_rows=len(extra),
    )


def trial(folder, labels, window_test=False):
    base, occupied = backgrounds(folder, NAMES)
    spikes = targets(folder)
    extras = {
        n: read_extras(folder / (n + ".db"), window_test) for n in NAMES
    }
    events = defaultdict(list)
    for key, row in read_extras(folder / "spikes.db", window_test):
        events[row["allele"]].append((key, row))
    reports = {"positive": Counter(), "control": Counter()}
    collisions = 0
    for gene, a, b in labels:
        name = choose([a, b], occupied)
        if not name:
            collisions += 1
            continue
        for label, key in zip(reports, (a, b)):
            rows = inject(base[name], spikes, [key])
            items = extras[name] + events[key]
            reports[label].update(measure(rows, items, key, gene))
    return dict(collision=collisions, **reports)


def read_labels(path):
    return json.loads(path.read_text(encoding="ascii"))
