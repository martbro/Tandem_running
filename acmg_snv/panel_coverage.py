"""Public GRCh38 position checks, kept separate from observed PASS calls."""

import gzip
import hashlib
import json
from functools import lru_cache
from pathlib import Path

from .exome_gnomad import LATEST, release

PATH = Path(__file__).with_name("data") / "pm2-coverage.json.gz"
SHA = "b7487c777cb9fcbf83f5fc9b01b326734c0c09251d1792038c2c6d02ff4cb3de"
SOURCE = "gnomAD exomes AN 4.1, profondeur 4.0, sites 4.1.1"


@lru_cache(maxsize=1)
def atlas():
    raw = gzip.decompress(PATH.read_bytes())
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("Empreinte de couverture PM2 incorrecte.")
    return json.loads(raw)


def panel_input(population, allele, site, disabled=False):
    if site or disabled or allele.kind != "SNV":
        return site
    status = population.status
    shard = status["files"].get(allele.chrom, {})
    if shard.get("extract") is not False:
        return
    if status["release"] != release(LATEST):
        return
    position = allele.key.rsplit(":", 2)[0]
    if any(position in records for records in atlas().values()):
        return dict(
            key=allele.key, source=status["release"], extract=False,
            no_pass=True,
        )


def check(gene, site):
    pos = site["key"].rsplit(":", 2)[0]
    record = atlas().get(gene, {}).get(pos)
    if not record:
        return False, "Position hors atlas de couverture PM2."
    an, dp, seen = record
    note = f"{SOURCE} · AN {an}, ≥20× pour {dp:.3%} des exomes."
    if seen and site.get("no_pass"):
        return False, note + " Autre allèle ou site filtré, absence incertaine."
    if not seen and not site.get("no_pass"):
        return False, note + " Désaccord entre atlas et index."
    if an < 1_300_000 or dp < .90:
        return False, note + " Couverture insuffisante selon le filtre local."
    if not seen:
        note += " Aucun enregistrement à cette position, filtres inclus."
    return True, note


def unobserved(spec, site, row, allowed):
    ok, note = check(spec["gene"], site)
    row.update(
        origin="frequency_panel", reason=f"{spec['key']} · {note}",
        source=f"{spec['url']} | {site['source']} | {SOURCE}",
    )
    if ok and allowed("PM2", "supporting"):
        row.update(
            status="applied", strength="supporting",
            evidence_ids=[f"gnomAD:{site['key']}:frequency"],
        )
