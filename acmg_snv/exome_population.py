"""One local SQLite shard per gnomAD v4.1 or v4.1.1 exome sites file."""

import gzip
import hashlib
import json
import re
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

from .annotations import readonly_db
from .exome_vep import extra
from .model import CHROMOSOMES

from .exome_gnomad import (
    LATEST, check_size, chromosome, identity, location, manifest, plan,
    release, sources,
)

RELEASE = release("4.1")
REQUIRED = {"AC", "AN", "grpmax", "AC_grpmax", "AN_grpmax", "fafmax_faf95_max"}
FIELDS = (
    "ac",
    "an",
    "group",
    "group_ac",
    "group_an",
    "faf",
    "faf_group",
    "faf_an",
    "hom",
)


def fingerprints(path, chrom, extract):
    expected = manifest(identity(path)[0])[chrom]
    if not extract:
        check_size(path, expected)
    sha = hashlib.sha256()
    md5 = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as f:
        while chunk := f.read(4 * 1024**2):
            sha.update(chunk)
            md5.update(chunk)
    if not extract and md5.hexdigest() != expected["md5"]:
        raise ValueError(f"Somme gnomAD incorrecte pour {path}.")
    return sha.hexdigest()


def header(src, chrom):
    fields = set()
    columns = []
    assembly = False
    for line in src:
        if line.startswith(f"##contig=<ID=chr{chrom},"):
            assembly = "assembly=gnomAD_GRCh38" in line
        if line.startswith("##INFO=<ID="):
            fields.add(line[11:].split(",", 1)[0])
        if line.startswith("##INFO=<ID=vep,") and "Format: " in line:
            columns = line.split("Format: ", 1)[1].split('"')[0].split("|")
        if line.startswith("#CHROM\t"):
            if assembly and REQUIRED <= fields:
                return columns
            break
    raise ValueError(f"En-tête gnomAD GRCh38 invalide pour chr{chrom}.")


def field(data, name):
    marker = ";" + name + "="
    start = data.find(marker)
    if start < 0:
        return None
    value = data[start + len(marker) : data.index(";", start + 1)]
    return None if value == "." else value


def counts(data, suffix=""):
    a, n = field(data, "AC" + suffix), field(data, "AN" + suffix)
    if a is None or n is None:
        return None, None
    if not 0 <= int(a) <= int(n):
        raise ValueError("Comptages gnomAD incohérents.")
    return int(a), int(n)


def values(info):
    data = ";" + info + ";"
    ac, an = counts(data)
    group = field(data, "grpmax")
    ga, gn = counts(data, "_grpmax") if group else (None, None)
    fg = field(data, "fafmax_faf95_max_gen_anc")
    raw = field(data, "fafmax_faf95_max") if fg else None
    fan = field(data, "AN_" + fg) if fg else None
    faf = float(raw) if raw is not None else None
    if faf is not None and not 0 <= faf <= 1:
        raise ValueError("FAF gnomAD hors limites.")
    hom = field(data, "nhomalt")
    return (
        ac,
        an,
        group,
        ga,
        gn,
        faf,
        fg,
        int(fan) if fan else None,
        int(hom) if hom else None,
    )


def records(src, chrom):
    columns = header(src, chrom)
    for line in src:
        c, p, _, ref, alt, _, filt, info = line.rstrip().split("\t", 7)
        if c != "chr" + chrom or int(p) < 1:
            raise ValueError("Coordonnée inattendue dans le VCF gnomAD.")
        if filt != "PASS" or max(len(ref), len(alt)) > 51:
            continue
        if not re.fullmatch("[ACGT]+", ref + alt) or ref == alt:
            continue
        measures = values(info)
        if measures[1] or measures[4]:
            payload = extra(columns, info, ref, alt)
            yield (int(p), ref, alt, *measures, payload)


def load(db, path, chrom, sha, extract):
    db.execute("""CREATE TABLE site(pos INTEGER,ref TEXT,alt TEXT,
        ac,an,grp,ga,gn,faf,fg,fan,hom,vep,PRIMARY KEY(pos,ref,alt))
        WITHOUT ROWID""")
    opener = open if path.suffix == ".vcf" else gzip.open
    with opener(path, "rt", encoding="utf-8") as src:
        db.executemany(
            "INSERT INTO site VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)",
            records(src, chrom),
        )
    total = db.total_changes
    if not total:
        raise ValueError("Aucune mesure PASS exploitable.")
    db.execute("CREATE TABLE source(release,chrom,sha256,sites,extract)")
    db.execute(
        "INSERT INTO source VALUES(?,?,?,?,?)",
        (release(identity(path)[0]), chrom, sha, total, int(extract)),
    )
    return total, sha


def install(path, folder, replace=False, extract=False):
    chrom = chromosome(path)
    folder = location(folder, identity(path)[0])
    folder.mkdir(exist_ok=True, parents=True)
    dest = folder / f"gnomad-{chrom}.sqlite"
    if dest.exists() and not replace:
        raise ValueError(
            f"{dest} existe déjà. Utiliser --replace pour le remplacer."
        )
    sha = fingerprints(path, chrom, extract)
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        staged = Path(tmp) / dest.name
        with closing(sqlite3.connect(staged)) as db, db:
            result = load(db, path, chrom, sha, extract)
        staged.replace(dest)
    return result


def reused(folder, path, existing, extract):
    chrom = chromosome(path)
    known = existing.get(chrom)
    if not known:
        return False
    if known["extract"] != extract:
        raise ValueError(f"Type d’index différent pour chr{chrom}.")
    if fingerprints(path, chrom, extract) != known["sha256"]:
        raise ValueError(f"Source différente pour chr{chrom}.")
    folder = location(folder, identity(path)[0])
    with closing(readonly_db(folder / f"gnomad-{chrom}.sqlite")) as db:
        if db.execute("PRAGMA quick_check").fetchone() != ("ok",):
            raise ValueError(f"Index endommagé pour chr{chrom}.")
    print(f"chr{chrom} déjà indexé, source identique.", flush=True)
    return True


def build(args):
    folder = Path(args.directory)
    paths = sources(args.inputs)
    version = identity(paths[0])[0]
    info = plan(paths, args.extract, args.require_all)
    print(json.dumps(info), flush=True)
    if args.check:
        return
    existing = shards(folder, version)["files"] if args.resume else {}
    for i, path in enumerate(paths, 1):
        print(f"[{i}/{len(paths)}] {path.name}", flush=True)
        if reused(folder, path, existing, args.extract):
            continue
        total, sha = install(path, folder, args.replace, args.extract)
        print(path.name, total, sha, flush=True)
    print(json.dumps(inventory(folder)))


def shards(folder, version):
    folder = location(folder, version)
    label = release(version)
    present = {}
    for chrom in sorted(CHROMOSOMES):
        path = folder / f"gnomad-{chrom}.sqlite"
        if path.is_file():
            with closing(readonly_db(path)) as db:
                row = db.execute("SELECT * FROM source").fetchone()
            if not row or row[:2] != (label, chrom):
                raise ValueError(f"Index de fréquences incompatible : {path}")
            present[chrom] = {
                "sha256": row[2],
                "sites": row[3],
                "extract": bool(row[4]),
            }
    return {
        "release": label,
        "files": present,
        "missing": sorted(CHROMOSOMES - present.keys()),
    }


def inventory(folder):
    current = shards(folder, LATEST)
    if not current["missing"] and not any(
        item["extract"] for item in current["files"].values()
    ):
        return current
    legacy = shards(folder, "4.1")
    if not legacy["files"]:
        return current
    if current["files"]:
        legacy["pending"] = current
    return legacy


class Population:
    def __init__(self, folder):
        self.root = self.folder = Path(folder)
        self.status = inventory(self.folder)
        if self.status["release"] == release(LATEST):
            self.folder = location(self.folder, LATEST)
        self.opened = {}

    def lookup(self, a):
        if a.chrom not in self.status["files"]:
            return None
        if a.chrom not in self.opened:
            self.opened[a.chrom] = readonly_db(
                self.folder / f"gnomad-{a.chrom}.sqlite"
            )
        row = (
            self.opened[a.chrom]
            .execute(
                "SELECT * FROM site WHERE pos=? AND ref=? AND alt=?",
                (a.pos, a.ref, a.alt),
            )
            .fetchone()
        )
        if row:
            info = dict(zip(FIELDS, row[3:]), source=self.status["release"])
            if len(row) > 12 and row[12]:
                info.update(json.loads(row[12]))
            info["key"] = a.key
            info["extract"] = self.status["files"][a.chrom]["extract"]
            return info

    def close(self):
        for db in self.opened.values():
            db.close()


def annotation(site):
    if site and site.get("no_pass"):
        return {"population_source": site["source"]}
    if not site or not site["group_an"] or not site["group"]:
        return {}
    row = {
        "population_pass": True,
        "population_eligible": False,
        "population_source": site.get("source", RELEASE),
        "population_group": site["group"],
        "population_ac": site["group_ac"],
        "population_an": site["group_an"],
    }
    if site["faf"] is not None and site["faf_an"]:
        row.update(
            popmax_faf=site["faf"],
            popmax_group=site["faf_group"],
            popmax_an=site["faf_an"],
        )
    return row
