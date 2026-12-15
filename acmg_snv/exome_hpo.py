"""Offline phenotypic similarity via information of the shared ancestor."""

import hashlib
import math
import re
import sqlite3
import tempfile
from collections import defaultdict
from contextlib import closing
from functools import lru_cache
from pathlib import Path

from .annotations import readonly_db

ROOT = "HP:0000118"
MAX_SHARE = 0.02
NAME = "phenotype.sqlite"


def read_obo(path):
    nodes, aliases = {}, {}
    term = None
    with path.open(encoding="utf-8-sig") as src:
        for line in src:
            if line.startswith("["):
                term = None
            if re.fullmatch(r"id: HP:\d{7}", line.strip()):
                term = line.split()[1]
                if term in nodes:
                    raise ValueError(f"Terme HPO dupliqué {term}.")
                nodes[term] = []
            if term and line.startswith("is_a: HP:"):
                nodes[term].append(line.split()[1])
            if term and line.startswith("alt_id: HP:"):
                aliases[line.split()[1]] = term
            if term and line.strip() == "is_obsolete: true":
                del nodes[term]
                term = None
    if ROOT not in nodes:
        raise ValueError("Branche des anomalies phénotypiques absente.")
    return nodes, aliases


def ancestry(nodes):
    visiting = set()

    @lru_cache(None)
    def lineage(term):
        if term in visiting or term not in nodes:
            raise ValueError(f"Graphe HPO incohérent pour {term}.")
        visiting.add(term)
        result = {term}
        for parent in nodes[term]:
            result.update(lineage(parent))
        visiting.remove(term)
        return result

    return {t: lineage(t) for t in nodes if t != ROOT and ROOT in lineage(t)}


def associations(source, paths, aliases):
    direct, expanded = defaultdict(set), defaultdict(set)
    for gene, term in source.execute("SELECT gene,term FROM hpo"):
        term = aliases.get(term, term)
        if term in paths and gene:
            direct[term].add(gene)
    for term, genes in direct.items():
        for ancestor in paths[term]:
            expanded[ancestor].update(genes)
    if not expanded[ROOT]:
        raise ValueError("Aucune correspondance entre HPO et les gènes.")
    return direct, expanded


def entries(paths, direct, expanded):
    n = len(expanded[ROOT])
    rare = {k for k, v in expanded.items() if 0 < len(v) <= n * MAX_SHARE}
    for term, ancestors in paths.items():
        seen = set()
        for gene in sorted(direct.get(term, ())):
            seen.add(gene)
            yield term, gene, term, 0.5
        for parent in sorted(
            ancestors & rare, key=lambda k: (len(expanded[k]), k)
        ):
            for gene in sorted(expanded[parent] - seen):
                yield term, gene, parent, 0.25
                seen.add(gene)


def fingerprint(source):
    row = source.execute(
        "SELECT sha256 FROM source WHERE name='hpo'"
    ).fetchone()
    if not row:
        raise ValueError("Installer les associations avec setup-exome.")
    return row[0]


def build(db, source, path):
    nodes, aliases = read_obo(path)
    paths = ancestry(nodes)
    direct, expanded = associations(source, paths, aliases)
    db.execute("""CREATE TABLE match(term,gene,ancestor,weight,
               PRIMARY KEY(term,gene)) WITHOUT ROWID""")
    db.executemany(
        "INSERT INTO match VALUES(?,?,?,?)", entries(paths, direct, expanded)
    )
    db.execute("CREATE TABLE alias(old PRIMARY KEY,term)")
    db.executemany("INSERT INTO alias VALUES(?,?)", aliases.items())
    db.execute("CREATE TABLE info(term PRIMARY KEY,genes,ic)")
    n = len(expanded[ROOT])
    db.executemany(
        "INSERT INTO info VALUES(?,?,?)",
        ((t, len(g), -math.log(len(g) / n)) for t, g in expanded.items()),
    )
    db.execute("CREATE TABLE source(hpo,obo,genes,max_share)")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    db.execute(
        "INSERT INTO source VALUES(?,?,?,?)",
        (fingerprint(source), digest, n, MAX_SHARE),
    )


def install(args):
    from .exome_data import fetch

    folder = Path(args.directory)
    if not (folder / "research.sqlite").exists():
        raise ValueError("Installer d’abord les associations avec setup-exome.")
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        path = fetch(Path(temp), "ontology", args.ontology)
        out = Path(temp) / NAME
        with (
            closing(readonly_db(folder / "research.sqlite")) as source,
            closing(sqlite3.connect(out)) as db,
            db,
        ):
            build(db, source, path)
            status = db.execute("SELECT * FROM source").fetchone()
        out.replace(folder / NAME)
    print("Index HPO", *status)


def status(db, source):
    if not db:
        return None
    hpo, obo, n, limit = db.execute("SELECT * FROM source").fetchone()
    if not source or hpo != fingerprint(source) or limit != MAX_SHARE:
        raise ValueError("Index HPO incompatible. Relancer index-hpo.")
    return dict(ontology_sha256=obo, genes=n, max_share=limit)


def lookup(db, terms):
    hits, weights = defaultdict(list), {}
    sql = """SELECT m.gene,m.ancestor,m.weight,i.genes,i.ic
             FROM match m JOIN info i ON m.ancestor=i.term
             WHERE m.term=COALESCE((SELECT term FROM alias WHERE old=?),?)
             ORDER BY m.gene"""
    for term in sorted(terms):
        for gene, ancestor, weight, n, ic in db.execute(sql, (term, term)):
            if weight == 0.5:
                hits[gene].append(term)
            else:
                hits[gene].append(
                    f"{term} via {ancestor} ({n} gènes, IC {ic:.2f})"
                )
            weights[gene] = max(weight, weights.get(gene, 0))
    return hits, weights
