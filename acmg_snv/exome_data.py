"""One-time creation of the local research index, no network in analysis."""

import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import tempfile
import urllib.request
from contextlib import closing
from pathlib import Path

from . import exome_hpo
from .annotations import readonly_db
from .exome_population import Population

SOURCES = {
    "ontology": "https://purl.obolibrary.org/obo/hp.obo",
    "hpo": "https://purl.obolibrary.org/obo/hp/hpoa/genes_to_phenotype.txt",
    "clinvar": (
        "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
    ),
}


def fetch(folder, key, supplied):
    if supplied:
        return Path(supplied)
    dest = folder / key
    with (
        urllib.request.urlopen(SOURCES[key], timeout=180) as src,
        dest.open("wb") as target,
    ):
        shutil.copyfileobj(src, target)
    return dest


def hpo_rows(path):
    with path.open(encoding="utf-8-sig") as src:
        reader = csv.DictReader(src, delimiter="\t")
        required = {"gene_symbol", "hpo_id", "disease_id"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Colonnes HPO manquantes.")
        for r in reader:
            yield r["gene_symbol"], r["hpo_id"], r["disease_id"]


def cv_rows(path):
    with gzip.open(path, "rt", encoding="utf-8") as src:
        reference = False
        for line in src:
            if line.startswith("##reference="):
                reference = line.strip() == "##reference=GRCh38"
            if line.startswith("#"):
                continue
            if not reference:
                raise ValueError("ClinVar GRCh38 requis.")
            chrom, pos, uid, ref, alt, _, _, info = line.rstrip().split("\t")[
                :8
            ]
            fields = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            if "," in alt or "CLNSIG" not in fields:
                continue
            key = f"chr{chrom.removeprefix('chr')}:{pos}:{ref}:{alt}"
            yield key, uid, fields["CLNSIG"], fields.get("CLNREVSTAT", "")


def build(db, paths):
    db.execute("CREATE TABLE hpo(gene,term,disease)")
    db.execute("CREATE TABLE cv(allele,uid,label,review)")
    db.executemany("INSERT INTO hpo VALUES(?,?,?)", hpo_rows(paths["hpo"]))
    db.executemany("INSERT INTO cv VALUES(?,?,?,?)", cv_rows(paths["clinvar"]))
    db.execute("CREATE INDEX hpo_term ON hpo(term)")
    db.execute("CREATE INDEX cv_key ON cv(allele)")
    db.execute("CREATE TABLE source(name,sha256,rows)")
    for name, path in paths.items():
        table = "cv" if name == "clinvar" else name
        n = db.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        if not n:
            raise ValueError(f"Source vide : {name}")
        with path.open("rb") as file:
            digest = hashlib.file_digest(file, "sha256").hexdigest()
        db.execute("INSERT INTO source VALUES(?,?,?)", (name, digest, n))


def setup(args):
    folder = Path(args.directory)
    folder.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        keys = ["hpo", "clinvar"]
        paths = {k: fetch(Path(tmp), k, getattr(args, k)) for k in keys}
        fresh = Path(tmp) / "research.sqlite"
        with closing(sqlite3.connect(fresh)) as db, db:
            build(db, paths)
            print(json.dumps(list(db.execute("SELECT * FROM source"))))
        fresh.replace(folder / fresh.name)


def default_folder():
    override = os.getenv("TANDEM_EXOME_DATA")
    if override:
        return Path(override)
    if os.name == "nt":
        return Path("D:/Tandem/ressources")
    return Path.home() / ".tandem" / "ressources"


def internal_rows(path):
    if not path:
        return {}
    result = {}
    with open(path, encoding="utf-8-sig") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = row.get("allele", "")
            match = re.fullmatch(
                r"(?:CHR)?([1-9]|1[0-9]|2[0-2]|X|Y)[:-]([1-9][0-9]*)"
                r"[:-]([ACGT]+)[:-]([ACGT]+)",
                key.strip().upper(),
            )
            if not match:
                raise ValueError("Allèle interne attendu CHROM-POS-REF-ALT.")
            key = "chr" + ":".join(match.groups())
            if key in result:
                raise ValueError("Allèle interne absent ou dupliqué.")
            af = float(row["af"]) if row.get("af") else None
            if af is not None and not 0 <= af <= 1:
                raise ValueError("Fréquence interne incorrecte.")
            result[key] = {"af": af, "class": row.get("class", "")}
    return result


class Research:
    def __init__(self, folder, terms, internal=None):
        self.population = Population(folder)
        self.local = internal_rows(internal)
        path = Path(folder) / "research.sqlite"
        self.db = readonly_db(path) if path.is_file() else None
        splice = Path(folder) / "splice.sqlite"
        self.splice = readonly_db(splice) if splice.is_file() else None
        alpha = Path(folder) / "alpha.sqlite"
        self.alpha = readonly_db(alpha) if alpha.is_file() else None
        bundle = Path(__file__).with_name("data") / "common-grch38.txt.gz"
        with gzip.open(bundle, "rt") as src:
            self.common = frozenset(line.strip() for line in src)
        self.hits, self.hpo_weights, self.ontology = {}, {}, None
        try:
            self.phenotypes(Path(folder), terms)
        except Exception:
            self.close()
            raise

    def phenotypes(self, folder, terms):
        path = folder / exome_hpo.NAME
        if not terms:
            return
        if not self.db:
            raise ValueError("Installer les associations HPO avec setup-exome.")
        if path.is_file():
            with closing(readonly_db(path)) as db:
                self.ontology = exome_hpo.status(db, self.db)
                self.hits, self.hpo_weights = exome_hpo.lookup(db, terms)
            return
        for term in sorted(terms):
            query = "SELECT DISTINCT gene FROM hpo WHERE term=?"
            for (gene,) in self.db.execute(query, (term,)):
                self.hits.setdefault(gene, []).append(term)

    def close(self):
        self.population.close()
        if self.splice:
            self.splice.close()
        if self.db:
            self.db.close()
        if self.alpha:
            self.alpha.close()

    def lookup(self, key):
        data = {"internal": self.local.get(key), "public": [], "common": False}
        if self.db:
            sql = "SELECT uid,label,review FROM cv WHERE allele=?"
            data["public"] = list(self.db.execute(sql, (key,)))
        data["common"] = key in self.common
        return data
