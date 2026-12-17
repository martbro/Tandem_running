"""Only online step. Use pinned public sources, never a user VCF."""

import base64
import json
import os
from urllib.request import Request, urlopen

from .common import allele, fingerprint, label, now, read, save, snapshot

URL = (
    "https://api.genebe.net/cloud/api-public/v1/variants"
    "?genome=hg38&useEnsembl=false"
)


def payload(key):
    v = allele(key)
    return dict(chr=v.chrom, pos=v.pos, ref=v.ref, alt=v.alt)


SMALL = URL + "&omitCsq=true&omitAdvanced=true&omitBasic=true"


def request(batch, url):
    headers = {
        "Content-Type": "application/json",
        "Accept": "application/json",
        "User-Agent": "Tandem-research/1",
    }
    login = os.getenv("GENEBE_USERNAME")
    if login:
        raw = f"{login}:{os.environ['GENEBE_API_KEY']}".encode()
        headers["Authorization"] = "Basic " + base64.b64encode(raw).decode()
    body = json.dumps(list(map(payload, batch))).encode()
    with urlopen(Request(url, body, headers), timeout=120) as response:
        return json.load(response)


def indexed(data, batch):
    result = {}
    for item in data["variants"]:
        chrom = str(item["chr"]).removeprefix("chr")
        key = allele(
            f"chr{chrom}:{item['pos']}:{item['ref']}:{item['alt']}"
        ).key
        if key in result or key not in batch:
            raise ValueError(f"Réponse GeneBe ambiguë ou inattendue {key}")
        result[key] = item
    if not result:
        raise ValueError("Aucune annotation renvoyée par GeneBe.")
    return result


def fetch(variants, cache, url, size, offline=False):
    cache.mkdir(parents=True, exist_ok=True)
    for start in range(0, len(variants), size):
        batch = variants[start : start + size]
        path = cache / (fingerprint([url, batch]) + ".json")
        if offline and not path.exists():
            break
        if not path.exists():
            print(
                f"GeneBe {start + 1}–{start + len(batch)}/{len(variants)}",
                flush=True,
            )
            data = request(batch, url)
            indexed(data, batch)
            save(path, dict(url=url, time=now(), batch=batch, data=data))
        yield read(path)


def convert(row):
    from .criteria import decode

    if not row:
        return dict(status="missing", prediction=None, criteria=None)
    raw = row.get("acmg_criteria")
    codes = decode(raw.split(",")) if raw is not None else None
    return dict(
        status="returned",
        prediction=label(row["acmg_classification"]),
        criteria=codes,
        score=row.get("acmg_score"),
        transcript=row.get("transcript"),
        gene=row.get("gene_symbol"),
    )


def collect(variants, cache, compact=False, offline=False):
    url, size = (SMALL, 500) if compact else (URL, 200)
    results, stamps = {}, []
    for record in fetch(variants, cache, url, size, offline):
        batch = record["batch"]
        start = len(results)
        if record["url"] != url or batch != variants[start : start + size]:
            raise ValueError("Cache GeneBe incompatible.")
        rows = indexed(record["data"], batch)
        results.update({k: convert(rows.get(k)) for k in batch})
        stamps.append([record["time"], fingerprint(record)])
    if offline and not compact:
        if not results:
            raise ValueError("Cache vide.")
        variants = list(results)
    return snapshot("GeneBe", variants, results, url=url, batches=stamps)


def reuse(variants, cache, source):
    """Reuse only prior GeneBe scores from the same API configuration."""
    if (
        source["tool"] != "GeneBe"
        or source["build"] != "GRCh38"
        or source["meta"]["url"] != SMALL
        or source["inputs"] != fingerprint(sorted(source["calls"]))
    ):
        raise ValueError("Instantané GeneBe incompatible avec le tri.")
    calls = source["calls"]
    missing = [k for k in variants if k not in calls]
    extra = collect(missing, cache, compact=True)
    merged = {k: calls[k] for k in variants if k in calls}
    merged.update(extra["calls"])
    return snapshot(
        "GeneBe",
        variants,
        merged,
        url=SMALL,
        reused=fingerprint(source),
        count=len(variants) - len(missing),
        batches=source["meta"]["batches"] + extra["meta"]["batches"],
    )
