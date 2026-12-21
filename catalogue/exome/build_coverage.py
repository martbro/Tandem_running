"""Rebuild the small MANE PM2 atlas using public BGZF ranges only."""

import gzip
import hashlib
import json
import sqlite3
import struct
import urllib.request
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from time import sleep

from acmg_snv.exome_gnomad import LATEST, manifest

DATA = Path(__file__).resolve().parents[2] / "acmg_snv" / "data"
ROOT = "https://storage.googleapis.com/gcp-public-data--gnomad/release/"
AN = ROOT + "4.1/tsv/exomes/gnomad.exomes.v4.1.allele_number_all_sites.tsv.bgz"
DP = ROOT + "4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz"
TABLES = {
    AN: (1149738480, "ee71ce1ccfa5c1d9dd86e1ee1b1d11e2"),
    DP: (4053048598, "a6955332c9cccae7efb9c95581282a73"),
}
GENES = "ABCA4 DICER1 MYOC PAH RUNX1 SCN1A VHL".split()
BLOCK = 131072


def targets():
    genes = defaultdict(set)
    with closing(sqlite3.connect(DATA / "mane-v1.5.sqlite")) as db:
        for record, in db.execute("SELECT payload FROM transcript"):
            row = json.loads(record)
            if row["gene"] in GENES:
                key = (row["chrom"], row["gene"])
                for start, end, _ in row["CDS"]:
                    genes[key].update(range(start - 10, end + 11))
    if sorted(g for _, g in genes) != GENES:
        raise ValueError("Périmètre MANE incomplet")
    return genes


def fetch(url, start, end, size, md5):
    expected = f"bytes {start}-{end - 1}/{size}"
    headers = {"Range": f"bytes={start}-{end - 1}", "If-Match": f'"{md5}"'}
    for attempt in range(4):
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=60) as result:
                if result.headers.get("Content-Range") != expected:
                    raise ValueError(f"Plage incorrecte, attendu {expected}")
                if result.headers.get("ETag") != f'"{md5}"':
                    raise ValueError("Source modifiée")
                data = result.read(end - start + 1)
                if len(data) == end - start:
                    return data
        except OSError:
            if attempt == 3:
                raise
            sleep(1 + attempt)
    raise ValueError("Plage incomplète")


def lines(data):
    offset = data.index(b"\x1f\x8b\x08\x04\0\0\0\0\0")
    result = bytearray()
    while offset + 18 <= len(data):
        length = struct.unpack_from("<H", data, offset + 16)[0] + 1
        if offset + length > len(data):
            break
        result.extend(zlib.decompress(data[offset:offset + length], 31))
        offset += length
    return result.split(b"\n")[1:-1]


def coord(row):
    chrom, pos = row.split(b"\t", 1)[0][3:].split(b":")
    return (int(chrom) if chrom.isdigit() else 23, int(pos))


def region(url, chrom, positions):
    size, md5 = TABLES[url]
    target = int(chrom), min(positions)
    last = int(chrom), max(positions)
    low, high = 0, size - BLOCK
    while high - low > BLOCK:
        mid = (low + high) // 2
        sample = lines(fetch(url, mid, mid + BLOCK, size, md5))
        if coord(sample[0]) < target:
            low = mid
        else:
            high = mid
    end = high + BLOCK
    while end - low < 16 * 1024**2:
        rows = lines(fetch(url, low, end, size, md5))
        if coord(rows[0]) < target and coord(rows[-1]) > last:
            return {coord(r)[1]: r.decode().split("\t") for r in rows
                    if coord(r)[0] == int(chrom) and coord(r)[1] in positions}
        end += end - low
    raise ValueError("Région hors limites")


def measure(item):
    (chrom, gene), positions = item
    an = region(AN, chrom, positions)
    dp = region(DP, chrom, positions)
    calls = {p: [int(an[p][1]), float(dp[p][8])] for p in an.keys() & dp.keys()
             if an[p][4:6] == ["false", "false"]}
    print(gene, len(positions), len(calls), flush=True)
    return gene, calls


def offsets(chrom, url):
    with urllib.request.urlopen(url + ".tbi", timeout=60) as result:
        raw = gzip.decompress(result.read(8000000))
    n = struct.unpack_from("<i", raw, 32)[0]
    if raw[36:36+n] != f"chr{chrom}\0".encode():
        raise ValueError(f"Index tabix inattendu chr{chrom}")
    i = 36 + n
    bins, = struct.unpack_from("<i", raw, i)
    i += 4
    for _ in range(bins):
        chunks, = struct.unpack_from("<i", raw, i + 4)
        i += 8 + 16 * chunks
    count, = struct.unpack_from("<i", raw, i)
    return [v >> 16 for v in struct.unpack_from(f"<{count}Q", raw, i + 4)]


def chunks(item):
    (chrom, gene), positions = item
    src = manifest(LATEST)[chrom]
    blocks = offsets(chrom, src["url"])
    groups = defaultdict(set)
    for p in positions:
        index = (p - 1) >> 14
        start = blocks[index]
        end = next(b for b in blocks[index + 1:] if b > start)
        groups[start, end].add(p)
    for (a, b), points in groups.items():
        yield gene, src, max(0, a - BLOCK), b + BLOCK, points


def observed(chunk):
    gene, src, start, end, points = chunk
    data = fetch(src["url"], start, end, int(src["bytes"]), src["md5"])
    sites = set()
    for line in lines(data):
        chrom, pos, _ = line.split(b"\t", 2)
        if chrom.decode() != "chr" + src["chrom"]:
            raise ValueError("Chromosome incorrect")
        sites.add(int(pos))
    if min(sites) >= min(points) or max(sites) <= max(points):
        raise ValueError(f"Plage non encadrée pour {gene}")
    return gene, points & sites


def variants(genes):
    seen = defaultdict(set)
    with ThreadPoolExecutor(4) as pool:
        parts = [part for group in pool.map(
            lambda item: list(chunks(item)), genes.items()
        ) for part in group]
        size = sum(b - a for _, _, a, b, _ in parts)
        print(len(parts), size, flush=True)
        if size > 700000000:
            raise ValueError("Budget VCF dépassé")
        for gene, sites in pool.map(observed, parts):
            seen[gene].update(sites)
    return seen


def write(genes, measurements, seen):
    table = {}
    for (chrom, gene), positions in sorted(genes.items()):
        records = measurements[gene]
        if records.keys() != positions:
            raise ValueError(f"Mesures manquantes pour {gene}")
        table[gene] = {
            f"chr{chrom}:{pos}": [*records[pos], pos in seen[gene]]
            for pos in sorted(positions)
        }
    payload = json.dumps(table, separators=(",", ":")).encode()
    out = DATA / "pm2-coverage.json.gz"
    out.write_bytes(gzip.compress(payload, mtime=0))
    print("SHA256 décompressé", hashlib.sha256(payload).hexdigest())


if __name__ == "__main__":
    genes = targets()
    with ThreadPoolExecutor(5) as pool:
        measurements = dict(pool.map(measure, genes.items()))
    write(genes, measurements, variants(genes))
