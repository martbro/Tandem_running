"""One-time SSD preparation. Analysis never calls the downloader."""

import argparse
import hashlib
import ssl
import urllib.error
import tempfile
import urllib.request
from contextlib import closing
from pathlib import Path

from .annotations import readonly_db
from .exome_data import SOURCES, default_folder, setup
from .exome_predict import install

LIMIT = 1_000_000_000
ALPHA = "AlphaMissense_hg38.tsv.gz"
ALPHA_SHA = "0516cfd71c0767ac8f9c469252d429000e94e02c008b6e3a46d4b4646fcd3475"
URLS = {
    ALPHA: "https://storage.googleapis.com/dm_alphamissense/" + ALPHA,
    "clinvar.vcf.gz": SOURCES["clinvar"],
    "genes_to_phenotype.txt": SOURCES["hpo"],
}
TABLES = {
    "research.sqlite": ("source", "cv", "hpo"),
    "alpha.sqlite": ("scores",),
}


def register(sub):
    cmd = sub.add_parser("setup-ssd", help="Préparer ClinVar, HPO et Alpha")
    cmd.add_argument("--directory", type=Path, default=default_folder())
    cmd.add_argument("--sources", type=Path, help="Cache des fichiers sources")
    cmd.add_argument("--offline", action="store_true", help="Sans réseau")
    cmd.set_defaults(run=prepare)


def missing(folder):
    todo = set()
    for name, tables in TABLES.items():
        path = folder / name
        if not path.exists():
            todo.add(name)
            print(f"Exome · {name} absent.")
            continue
        with closing(readonly_db(path)) as db:
            for table in tables:
                if not db.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone():
                    raise ValueError(f"Table vide dans {path} ({table}).")
        print(f"Exome · {name} disponible.")
    return todo


def check_limit(n, path):
    if n > LIMIT:
        raise ValueError(
            f"Plafond de 1 Go. Placer manuellement {URLS[path.name]} "
            f"dans {path.parent} et relancer."
        )


def transfer(src, dest, used):
    size = int(src.headers.get("Content-Length", 0))
    check_limit(used + size, dest)
    n = 0
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        fresh = Path(tmp) / dest.name
        with fresh.open("wb") as out:
            while not size or n < size:
                check_limit(used + n + 1, dest)
                chunk = src.read(min(1 << 20, LIMIT - used - n))
                if not chunk:
                    break
                n += len(chunk)
                out.write(chunk)
                if n % (64 << 20) == 0:
                    print(f"{n // (1 << 20)} Mio", flush=True)
        if not n or (size and n != size):
            raise ValueError(f"Transfert incomplet de {dest.name}.")
        verify(fresh)
        fresh.rename(dest)
    return used + n


def verify(path):
    if path.name == ALPHA:
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != ALPHA_SHA:
            raise ValueError(f"Empreinte AlphaMissense incorrecte ({ALPHA}).")


def acquire(cache, todo, offline):
    used = 0
    for name, url in URLS.items():
        index = "alpha.sqlite" if name == ALPHA else "research.sqlite"
        if index not in todo:
            continue
        path = cache / name
        if path.is_file():
            verify(path)
        elif offline:
            raise ValueError(f"Fichier manquant hors ligne ({path}).")
        else:
            print(f"Téléchargement de {url}", flush=True)
            used = download(url, path, used)


def download(url, path, used):
    try:
        with urllib.request.urlopen(url, timeout=180) as src:
            return transfer(src, path, used)
    except urllib.error.URLError as exc:
        if not isinstance(exc.reason, ssl.SSLCertVerificationError):
            raise
        raise ValueError(
            f"Certificat HTTPS refusé pour {url}. "
            f"Télécharger depuis un navigateur de confiance dans {path}, "
            "sans ignorer d’alerte de certificat, puis relancer. "
            "Les téléchargements terminés sont conservés."
        ) from exc


def prepare(args):
    folder = Path(args.directory)
    cache = args.sources or folder.parent / "sources"
    todo = missing(folder)
    if not todo:
        return
    cache.mkdir(parents=True, exist_ok=True)
    acquire(cache, todo, args.offline)
    if "research.sqlite" in todo:
        print("Indexation ClinVar et HPO", flush=True)
        setup(
            argparse.Namespace(
                directory=folder,
                clinvar=cache / "clinvar.vcf.gz",
                hpo=cache / "genes_to_phenotype.txt",
            )
        )
    if "alpha.sqlite" in todo:
        print("Indexation AlphaMissense hg38", flush=True)
        install(cache / ALPHA, folder)
    if missing(folder):
        raise ValueError("Installation incomplète.")
