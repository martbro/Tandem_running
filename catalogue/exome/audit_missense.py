"""Reconstruct missed targets and rank limits on frozen, masked simulations."""

from collections import defaultdict
from contextlib import closing

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_rank import distinct, order, unpack
from acmg_snv.exome_shortlist import measurements, select
from catalogue.exome.compare_missense import NAMES, match, read_extras
from catalogue.exome.pair_trial import choose, inject
from catalogue.exome.replay import backgrounds, targets


def records(path):
    result = defaultdict(list)
    with closing(readonly_db(path)) as db:
        query = "SELECT allele,category,payload FROM candidates"
        for allele, cat, blob in db.execute(query):
            result[allele].append(dict(unpack(blob), category=cat))
    return result


def score_band(score):
    if score is None:
        return ""
    if score >= 0.792:
        return "haut"
    return "intermediaire" if score >= 0.564 else "bas"


def detail(rows, gene, key, sample, items, annotations):
    primary = list(distinct(sorted(rows, key=order)))
    extra = select(items, primary)
    if match(primary[:50], key, gene) or match(extra, key, gene):
        return
    rank = next((r["rank"] for r in primary if match([r], key, gene)), None)
    pool = select(items, primary, limit=len(items))
    alt = next((r["rank"] for r in pool if match([r], key, gene)), None)
    same = [r for r in annotations if r["gene"] == gene]
    selected = [r for r in same if r["category"] == "primary"]
    row = min(selected or same, key=order) if same else {}
    ctx = row.get("context", {})
    window = row.get("observations", {}).get("alpha_window") or {}
    alpha, revel = measurements(row) if row else (None, None)
    return dict(
        gene=gene, allele=key, fond=sample, rang=rank, rang_complement=alt,
        cause=reason(row, rank, alt, alpha, revel),
        alpha=score_band(alpha), revel=revel, categorie=row.get("category"),
        validite=ctx.get("gene_disease_validity"),
        mecanisme=ctx.get("mechanism"), priorite=row.get("priority"),
        effet=row.get("effect"), transcrit=row.get("transcript"),
        proteine=row.get("protein"),
        motif=score_band(window.get("score")),
    )


def reason(row, rank, alt, alpha, revel):
    if not row:
        return "projection"
    if row["category"] != "primary":
        return "hors_liste"
    if not rank:
        return "autre_gene"
    if alt:
        return "budget"
    if row["priority"] < 0:
        return "penalite"
    if alpha is None and revel is None:
        return "sans_score"
    return "non_selectionne"


def audit(folder, labels):
    base, occupied = backgrounds(folder, NAMES)
    spikes = targets(folder)
    extras = {n: read_extras(folder / (n + ".db")) for n in NAMES}
    ann = records(folder / "spikes.db")
    pool = defaultdict(list)
    for k, row in read_extras(folder / "spikes.db"):
        pool[row["allele"]].append((k, row))
    for gene, a, b in labels:
        name = choose([a, b], occupied)
        if not name:
            continue
        rows = inject(base[name], spikes, [a])
        items = pool[a]
        result = detail(rows, gene, a, name, extras[name] + items, ann[a])
        if result:
            yield result
