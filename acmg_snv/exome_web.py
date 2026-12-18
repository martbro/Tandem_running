"""Loopback-only exome uploads. Keep the last case in a temporary SQLite DB."""

import gzip
import io
import json
import secrets
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path
from urllib.parse import unquote

from .exome import analyze
from .exome_data import default_folder
from .exome_rank import (
    details,
    mark_ties,
    ranked_cases,
    review_pairs,
    summary,
    tabular,
    unpack,
    write_pairs,
)
from .exome_shortlist import supplement

ALLOWED = {
    "sample",
    "father",
    "mother",
    "ped",
    "hpo",
    "secondary",
    "panel",
    "min_gq",
    "min_dp",
    "mosaic",
    "internal",
}


def options(handler):
    value = handler.headers.get("X-Tandem-Options", "%7B%7D")
    settings = json.loads(unquote(value))
    if not isinstance(settings, dict) or settings.keys() - ALLOWED:
        raise ValueError("Options inconnues.")
    if not all(isinstance(v, str) for v in settings.values()):
        raise ValueError("Les options doivent être textuelles.")
    if settings.pop("internal", ""):
        settings["internal"] = default_folder() / "interne.tsv"
    return settings


def receive(handler, folder):
    remaining = int(handler.headers.get("Content-Length", 0))
    if not 0 < remaining <= 2**31:
        raise ValueError("VCF vide ou supérieur à 2 Gio. Utiliser la commande.")
    path = folder / "input.vcf"
    with path.open("wb") as file:
        while remaining:
            block = handler.rfile.read(min(remaining, 1024**2))
            if not block:
                raise ValueError("Transfert incomplet.")
            file.write(block)
            remaining -= len(block)
    with path.open("rb") as file:
        compressed = file.read(2) == b"\x1f\x8b"
    return (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig")


def upload(handler):
    server = handler.server
    settings = options(handler)
    installed = getattr(server.classifier, "installed", None)
    if installed:
        settings["directory"] = installed.population.root
        if settings.get("internal"):
            settings["internal"] = installed.population.root / "interne.tsv"
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "case.sqlite"
        with (
            receive(handler, path.parent) as stream,
            closing(sqlite3.connect(path)) as db,
        ):
            stats = analyze(db, server.classifier, stream, settings)
            rows = list(ranked_cases(db))
            stats["tied_outside"] = mark_ties(rows)
            extra = supplement(db, rows)
            stats["missense_extra"] = len(extra)
            stats["exploratory"] = sum(bool(r.get("exploratory")) for r in rows)
            rows.extend(extra)
        path.replace(Path(server.exome_tmp.name) / "case.sqlite")
    server.case_rows = rows
    server.case_token = secrets.token_hex(16)
    return {"token": server.case_token, "stats": stats}


def visible(r, category):
    if category in {"top", "extra"}:
        low, high = (0, 20) if category == "top" else (20, 50)
        return r["category"] == "primary" and low < r["rank"] <= high
    if category == "ties":
        return bool(r.get("boundary_tie"))
    if category == "exploratory":
        return bool(r.get("exploratory"))
    if category == "all":
        return r["category"] != "missense"
    return r["category"] == category


def subset(rows, data):
    text = str(data.get("query", "")).upper()
    category = data.get("category", "primary")
    chosen = []
    for i, r in enumerate(rows):
        if not visible(r, category):
            continue
        if text and not any(
            text in r[k].upper()
            for k in ("gene", "allele", "partner", "disease", "mode")
        ):
            continue
        chosen.append((i, r))
    key = data.get("sort", "priority")
    if key == "score":
        chosen.sort(key=lambda i: -(i[1]["score"] or 0))
    if key == "gene":
        chosen.sort(key=lambda i: i[1]["gene"])
    return chosen


def page(db, rows, data):
    if data.get("export_pairs"):
        out = io.StringIO()
        write_pairs(db, out)
        return {"tsv": out.getvalue()}
    chosen = subset(rows, data)
    if data.get("export"):
        out = io.StringIO()
        tabular(out, (summary(db, r) for _, r in chosen))
        return {"tsv": out.getvalue()}
    start = max(0, int(data.get("offset", 0)))
    limit = min(100, max(1, int(data.get("limit", 20))))
    selected = chosen[start : start + limit]
    return {
        "total": len(chosen),
        "rows": [dict(summary(db, r), id=i) for i, r in selected],
    }


def review(db, row):
    variants = details(db, row)
    variants[0]["review_reason"] = row.get("review_reason")
    others = []
    sql = """SELECT payload FROM candidates WHERE allele=?
        AND NOT (gene=? AND disease=? AND mode=?) ORDER BY priority DESC"""
    for v in variants:
        key = v["allele"], v["gene"], v["disease"], v["mode"]
        others.extend(unpack(blob) for (blob,) in db.execute(sql, key))
    pairs = list(review_pairs(db, [v["allele"] for v in variants]))
    return {"variants": variants, "others": others, "pairs": pairs}


def dispatch(handler):
    server = handler.server
    if handler.path == "/exome/run":
        return upload(handler)
    data = handler._payload()
    if not isinstance(data, dict) or not server.case_token:
        raise ValueError("Aucun exome ouvert.")
    if data.get("token") != server.case_token:
        raise ValueError("Dossier remplacé. Recharger le VCF.")
    path = Path(server.exome_tmp.name) / "case.sqlite"
    with closing(sqlite3.connect(path)) as db:
        if handler.path == "/exome/row":
            i = int(data.get("id", -1))
            if not 0 <= i < len(server.case_rows):
                raise ValueError("Rang invalide.")
            return review(db, server.case_rows[i])
        return page(db, server.case_rows, data)
