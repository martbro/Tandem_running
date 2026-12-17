"""Denominators include unresolved variants unless explicitly stated."""

from collections import Counter
from math import exp, lgamma, log, sqrt

from acmg_snv.model import CLASSES


def rate(hits, n):
    if not n:
        return dict(n=n, hits=0, rate=None, ci95=None)
    p = hits / n
    z = 1.959964
    center = (hits + z * z / 2) / (n + z * z)
    half = z * sqrt(hits * (1 - p) + z * z / 4) / (n + z * z)
    bounds = [round(x, 6) for x in (center - half, center + half)]
    return dict(n=n, hits=hits, rate=round(p, 6), ci95=bounds)


def group(value):
    if value in ("B", "LB", "B/LB"):
        return "B/LB"
    if value in ("P", "LP", "P/LP"):
        return "P/LP"
    if value not in (None, "VUS"):
        raise ValueError(f"Classe inconnue {value}")
    return value


def kappa(pairs):
    """Quadratic weights. Only exact five-class, non-missing observations."""
    ranks = [
        (CLASSES.index(a), CLASSES.index(b))
        for a, b in pairs
        if a in CLASSES and b in CLASSES
    ]
    x = Counter(a for a, _ in ranks)
    y = Counter(b for _, b in ranks)
    observed = sum((a - b) ** 2 for a, b in ranks)
    expected = sum(x[a] * y[b] * (a - b) ** 2 for a in x for b in y)
    if expected:
        return round(1 - len(ranks) * observed / expected, 6)


def evaluate(refs, calls):
    pairs = [(r["truth"], calls[r["key"]]["prediction"]) for r in refs]
    n = len(pairs)
    by_truth = Counter(group(a) for a, b in pairs)
    tab = Counter((group(a), group(b)) for a, b in pairs)
    p, b = "P/LP", "B/LB"
    exact = [(a, b) for a, b in pairs if a in CLASSES]
    return dict(
        n=n,
        coverage=rate(sum(y is not None for x, y in pairs), n),
        vus=sum(y == "VUS" for x, y in pairs),
        positive_recall=rate(tab[p, p], by_truth[p]),
        benign_recall=rate(tab[b, b], by_truth[b]),
        missed_as_benign=tab[p, b],
        called_pathogenic=tab[b, p],
        group_agreement=rate(sum(tab[x, x] for x in by_truth), n),
        exact=rate(sum(x == y for x, y in exact), len(exact)),
        kappa_n=sum(y is not None for x, y in exact),
        kappa=kappa(exact),
        matrix={
            x: dict(Counter(y or "NA" for a, y in pairs if a == x))
            for x in sorted(set(a for a, y in pairs))
        },
    )


def mcnemar(first, second):
    n = first + second
    if not n:
        return 1.0
    base = lgamma(n + 1) - n * log(2)
    p = sum(
        exp(base - lgamma(i + 1) - lgamma(n - i + 1))
        for i in range(min(first, second) + 1)
    )
    return min(1.0, 2 * p)


def paired(hits):
    counts = Counter(hits)
    a, b = counts[True, False], counts[False, True]
    return dict(
        both=counts[True, True],
        first_only=a,
        second_only=b,
        neither=counts[False, False],
        mcnemar_p=mcnemar(a, b),
    )


def compare(refs, left, right):
    def hit(r, calls):
        return group(r["truth"]) == group(calls[r["key"]]["prediction"])

    return paired((hit(r, left), hit(r, right)) for r in refs)
