"""Small, content-addressed, GRCh38 benchmark snapshots."""

import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

from acmg_snv.exome_input import Allele
from acmg_snv.model import CLASSES
from catalogue.exome.validation import NEW, NEW_SHA, checked, read_labels

LABELS = dict(
    zip(
        (
            "benign",
            "likely_benign",
            "uncertain_significance",
            "likely_pathogenic",
            "pathogenic",
        ),
        CLASSES,
    )
)
LABELS.update({c.lower(): c for c in CLASSES})


def label(name):
    if not name:
        return None
    return LABELS[name.lower().replace(" ", "_")]


def now():
    return datetime.now(UTC).isoformat()


def fingerprint(value):
    data = json.dumps(value, sort_keys=True, allow_nan=False).encode()
    return hashlib.sha256(data).hexdigest()


def save(path, data):
    text = json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2)
    with Path(path).open("x", encoding="utf-8") as out:
        out.write(text + "\n")


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def pilot():
    for gene, pos, neg in read_labels(checked(NEW, NEW_SHA)):
        yield dict(key=pos, gene=gene, truth="P/LP", effect="missense")
        yield dict(key=neg, gene=gene, truth="B/LB", effect="missense")


def keys(rows):
    return sorted({allele(r["key"]).key for r in rows}, key=fingerprint)


def snapshot(name, variants, calls, **meta):
    if set(calls) != set(variants):
        raise ValueError("Jeu de prédictions incomplet ou inattendu.")
    return dict(
        tool=name,
        created=now(),
        build="GRCh38",
        inputs=fingerprint(sorted(variants)),
        calls=calls,
        meta=meta,
    )


def allele(key):
    chrom, pos, ref, alt = key.split(":")
    a = Allele(chrom.removeprefix("chr"), int(pos), ref, alt)
    if a.kind == "other" or a.pos < 1 or key != a.key:
        raise ValueError(f"Allèle GRCh38 non pris en charge {key}")
    return a
