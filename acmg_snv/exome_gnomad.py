"""Versioned exome VCF inputs and local installation directories."""

import csv
import re
from pathlib import Path

from .model import CHROMOSOMES

DEFAULT = Path("D:/Gnomad.exomes.v4.1.1")
LATEST = "4.1.1"
NAME = re.compile(
    r"gnomad\.exomes\.v(4\.1(?:\.1)?)\.sites\.chr(\d+|X|Y)"
    r"\.vcf(?:\.bgz|\.gz)?"
)


def release(version):
    return f"gnomAD exomes v{version} GRCh38"


def manifest(version="4.1"):
    path = Path(__file__).with_name("data") / f"gnomad-v{version}.tsv"
    with path.open(encoding="ascii") as f:
        return {r["chrom"]: r for r in csv.DictReader(f, delimiter="\t")}


def identity(path):
    match = NAME.fullmatch(path.name)
    if not match or match[2] not in CHROMOSOMES:
        raise ValueError(f"VCF gnomAD exomes v4.1 ou v4.1.1 attendu, {path}")
    return match.groups()


def chromosome(path):
    return identity(path)[1]


def location(folder, version):
    if version == LATEST:
        return folder / f"gnomad-v{version}"
    return folder


def sources(inputs):
    paths = []
    for path in map(Path, inputs or [DEFAULT]):
        if path.is_file():
            paths.append(path)
        elif path.is_dir():
            paths.extend(
                p for p in path.rglob("*.vcf*")
                if NAME.fullmatch(p.name) and p.is_file()
            )
        else:
            raise ValueError(f"Source gnomAD introuvable, {path}")
    if not paths:
        raise ValueError("Aucun VCF de sites gnomAD exomes v4.1 ou v4.1.1.")
    if len({identity(p)[0] for p in paths}) != 1:
        raise ValueError("Séparer les versions de gnomAD avant import.")
    if len({chromosome(p) for p in paths}) != len(paths):
        raise ValueError("Chromosome fourni deux fois.")
    return sorted(paths, key=lambda p: chromosome(p).zfill(2))


def plan(paths, extract, require_all):
    version = identity(paths[0])[0]
    expected = manifest(version)
    missing = sorted(CHROMOSOMES - {chromosome(p) for p in paths})
    if require_all and (missing or extract):
        raise ValueError("24 VCF requis. Absents " + ", ".join(missing))
    for path in paths:
        if not extract:
            check_size(path, expected[chromosome(path)])
    return dict(
        release=release(version), missing=missing, extract=extract,
        files=len(paths), bytes=sum(p.stat().st_size for p in paths),
    )


def check_size(path, expected):
    size = int(expected["bytes"])
    if path.stat().st_size != size:
        raise ValueError(f"Taille inattendue de {path}. Attendu {size} octets.")
