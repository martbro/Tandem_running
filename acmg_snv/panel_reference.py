"""Portable subset of the GRCh38 reference covering the bundled MANE exons ±8 bp."""

import json
import struct
import zlib
from bisect import bisect_right
from functools import lru_cache

from .ann_reference import Reference
from .annotations import new_db, readonly_db
from .model import CHROMOSOMES


class PanelReference:
    check = Reference.check

    def __init__(self, path):
        self.db = readonly_db(path)

    def interval(self, chrom, pos):
        row = self.db.execute(
            "SELECT start,end FROM segment WHERE chrom=? AND start<=? ORDER BY start DESC LIMIT 1",
            (chrom, pos),
        ).fetchone()
        return row if row and row[1] >= pos else None

    @lru_cache(maxsize=256)
    def _segment(self, chrom, start):
        row = self.db.execute(
            "SELECT bases FROM segment WHERE chrom=? AND start=?", (chrom, start)
        ).fetchone()
        return zlib.decompress(row[0]).decode("ascii")

    def sequence(self, chrom, first, last):
        bounds = self.interval(chrom, first)
        if not bounds or last > bounds[1] or last < first:
            raise ValueError(
                f"Séquence hors de la référence MANE embarquée : {chrom}:{first}-{last}."
            )
        return self._segment(chrom, bounds[0])[first - bounds[0] : last - bounds[0] + 1]

    def base(self, chrom, pos):
        return self.sequence(chrom, pos, pos)

    def close(self):
        self._segment.cache_clear()
        self.db.close()


def build_panel_reference(mane_path, twobit_path, output):
    """Build the release artifact from the UCSC hg38.2bit and the MANE SQLite index."""
    intervals = {}
    mane = readonly_db(mane_path)
    try:
        for (payload,) in mane.execute("SELECT payload FROM transcript"):
            model = json.loads(payload)
            intervals.setdefault(model["chrom"], []).extend(model["exon"])
    finally:
        mane.close()
    alphabet = "TCAG"
    decode = tuple(
        "".join(alphabet[(i >> shift) & 3] for shift in (6, 4, 2, 0)) for i in range(256)
    )
    with open(twobit_path, "rb") as src, new_db(output) as db:
        signature = src.read(4)
        if signature not in (b"\x1a\x41\x27\x43", b"\x43\x27\x41\x1a"):
            raise ValueError("Signature UCSC 2bit invalide.")
        endian = ">" if signature[0] == 0x1A else "<"

        def words(n):
            return struct.unpack(f"{endian}{n}I", src.read(4 * n))

        version, count, _ = words(3)
        if version != 0:
            raise ValueError("Version 2bit non prise en charge.")
        offsets = {}
        for _ in range(count):
            name = src.read(src.read(1)[0]).decode()
            offsets[name] = words(1)[0]
        db.execute(
            "CREATE TABLE segment(chrom TEXT,start INTEGER,end INTEGER,bases BLOB,"
            "PRIMARY KEY(chrom,start)) WITHOUT ROWID"
        )
        for chrom in sorted(CHROMOSOMES):
            if chrom not in intervals:
                continue
            src.seek(offsets["chr" + chrom])
            length, n = words(2)
            ns = words(n)
            ne = [a + b for a, b in zip(ns, words(n))]
            masks = words(1)[0]
            src.seek(8 * masks + 4, 1)
            offset = src.tell()
            merged = []
            for a, b in sorted(intervals[chrom]):
                a, b = max(1, a - 8), min(length, b + 8)
                if merged and a <= merged[-1][1] + 1:
                    merged[-1][1] = max(b, merged[-1][1])
                else:
                    merged.append([a, b])
            for start, end in merged:
                left = start - 1
                src.seek(offset + left // 4)
                data = src.read((end + 3) // 4 - left // 4)
                bases = bytearray(
                    "".join(decode[v] for v in data)[left % 4 : left % 4 + end - left], "ascii"
                )
                i = bisect_right(ne, left)
                while i < len(ns) and ns[i] < end:
                    a, b = max(left, ns[i]), min(end, ne[i])
                    bases[a - left : b - left] = b"N" * (b - a)
                    i += 1
                db.execute(
                    "INSERT INTO segment VALUES (?,?,?,?)",
                    (chrom, start, end, zlib.compress(bases, 9)),
                )
