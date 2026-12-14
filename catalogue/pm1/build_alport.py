"""Rebuild the GRCh38 screening index from Savige et al., Tables 5–7 (JATS XML)."""

import argparse
import csv
import gzip
import io
import re
import sqlite3
import sys
import tempfile
import xml.etree.ElementTree as ET
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from context_evidence import add_alleles

from acmg_snv.annotations import readonly_db

DATA = ROOT / "acmg_snv/data"
TABLES = {
    "Tab5": ("COL4A5", "NM_033380.3", "NP_203699.1"),
    "Tab6": ("COL4A3", "NM_000091.5", "NP_000082.2"),
    "Tab7": ("COL4A4", "NM_000092.5", "NP_000083.3"),
}


def segments(table, length):
    """Split at NC intervals or at a published phase break (282|283)."""
    previous = 0
    for row in table.findall(".//tr")[1:]:
        label = "".join(row.find("td").itertext())
        m = re.search(r"\((\d+)(?:([–|])(\d+))?\)", label)
        if m is None:
            raise ValueError(label)
        first = int(m[1])
        last = int(m[1][: len(m[1]) - len(m[3])] + m[3]) if m[3] else first
        if not previous < first <= last <= length:
            raise ValueError(label)
        if previous:
            yield previous + 1, first if m[2] == "|" else first - 1
        previous = first if m[2] == "|" else last
    if previous != length:
        raise ValueError("Numérotation incompatible avec MANE.")


def build(xml, output):
    article = ET.parse(xml)
    if (
        article.findtext(".//article-meta/article-id[@pub-id-type='doi']")
        != "10.1038/s41431-021-00858-1"
    ):
        raise ValueError(
            "Le XML doit contenir le consensus Alport utilisé pour ces coordonnées."
        )
    sites = {}
    with (
        closing(sqlite3.connect(":memory:")) as db,
        closing(readonly_db(DATA / "pm1-atlas.sqlite")) as atlas,
    ):
        db.execute("CREATE TABLE mane(tx,seq)")
        db.execute("CREATE TABLE region(tx,start,end)")
        for table_id, (gene, tx, protein) in TABLES.items():
            (seq,) = atlas.execute(
                "SELECT seq FROM mane WHERE gene=? AND tx=? AND protein=?",
                (gene, tx, protein),
            ).fetchone()
            db.execute("INSERT INTO mane VALUES (?,?)", (tx, seq))
            table = article.find(f".//table-wrap[@id='{table_id}']")
            for start, end in segments(table, len(seq)):
                fragment = seq[start - 1 : end]
                if not all(aa == "G" for aa in fragment[::3]):
                    raise ValueError(f"Phase Gly-X-Y discordante : {tx} {start}–{end}")
                for pos in range(start, end - 1, 3):
                    sites[tx, pos] = (gene, protein, seq[pos - 1 : pos + 2], start, end)
                    db.execute("INSERT INTO region VALUES (?,?,?)", (tx, pos, pos))
        add_alleles(db, DATA)
        with (
            open(output, "wb") as file,
            gzip.GzipFile(filename="", fileobj=file, mode="wb", mtime=0) as zipped,
            io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream,
        ):
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "allele",
                    "tx",
                    "pos",
                    "alt",
                    "gene",
                    "protein",
                    "triplet",
                    "start",
                    "end",
                ]
            )
            for tx, allele, pos, alt in db.execute(
                "SELECT tx,allele,pos,altaa FROM allele_map ORDER BY allele,tx"
            ):
                writer.writerow((allele, tx, pos, alt, *sites[tx, pos]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=args.output.parent) as stage:
        built = Path(stage) / "alport.tsv.gz"
        build(args.xml, built)
        built.replace(args.output)
