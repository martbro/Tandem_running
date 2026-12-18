"""Offline acceptance checks for an extracted portable distribution."""

import argparse
import hashlib
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

from .annotations import readonly_db
from .engine import Classifier
from .model import Variant
from .offline_sources import indexed_contigs, local_header, read_resources, run_local


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_files(root):
    inventory = json.loads((root / "kit.json").read_text(encoding="utf-8"))
    for name, target in inventory["links"].items():
        path = root / name
        if not path.is_symlink() or path.readlink().as_posix() != target:
            raise ValueError(f"Lien du kit absent ou modifié : {name}")
    for name, digest in inventory["files"].items():
        path = root / name
        if path.is_symlink() or not path.is_file() or sha256(path) != digest:
            raise ValueError(f"Fichier du kit absent ou modifié : {name}")
    print(f"Intégrité vérifiée : {inventory['platform']} ({inventory['revision'][:12]}).")


def verify_tracks(template, executable):
    paths = [Path(template)]
    if "{chrom}" in template:
        chroms = [str(n) for n in range(1, 23)] + ["X", "Y"]
        found = [chrom for chrom in chroms if Path(template.replace("{chrom}", chrom)).is_file()]
        if not found:
            raise ValueError(f"Aucun VCF local pour {template}")
        paths = [Path(template.replace("{chrom}", chrom)) for chrom in found]
        print("Fichiers par chromosome présents : " + ", ".join(found))
    for path in paths:
        if not path.is_file() or not any(Path(str(path) + ext).is_file() for ext in (".tbi", ".csi")):
            raise ValueError(f"VCF ou index .tbi/.csi manquant : {path}")
        local_header(executable, path)
        if not indexed_contigs(executable, path):
            raise ValueError(f"Index sans contig : {path}")
        print(f"VCF et index lus : {path.name}")


def verify_resources(config):
    tables_by_resource = {
        "annotation_db": {"annotation"}, "clinvar_db": {"clinvar"}, "evidence_db": {"evidence"},
        "tracks_db": {"track", "prediction", "track_release"}, "experts_db": {"expert"}, "mane_db": {"transcript", "bin"}, "varaico_db": {"blocks", "metadata"},
    }
    for key, expected in tables_by_resource.items():
        if key in config:
            with closing(readonly_db(config[key])) as db:
                tables = {row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
            if expected - tables:
                raise ValueError(f"{key} : tables absentes dans {config[key]} ({', '.join(sorted(expected - tables))}).")
    if "vcep_dir" in config and not Path(config["vcep_dir"]).is_dir():
        raise ValueError(f"Dossier VCEP introuvable : {config['vcep_dir']}")
    if "vep" in config:
        vep = config["vep"]
        cache = Path(vep["cache"]) / "homo_sapiens" / (vep["version"] + "_GRCh38")
        if not cache.is_dir() or not any(cache.iterdir()):
            raise ValueError(f"Cache VEP GRCh38 absent ou vide : {cache}")
        run_local([vep["executable"], "--help"])
    tracks = list(config.get("predictions", []))
    if "gnomad" in config:
        tracks.append(config["gnomad"])
    for entry in tracks:
        verify_tracks(entry["file"], entry["executable"])
        if "coverage" in entry:
            verify_tracks(entry["coverage"]["file"], entry["executable"])


def verify_examples(engine):
    report = engine.classify(Variant.parse("22-19724087-C-T"), {})
    if not report["reference_checked"] or not any(
        r["annotation"].get("gene") == "GP1BB" and r.get("expert_observations")
        for r in report.get("disease_reports", [])
    ):
        raise ValueError("Échec du témoin GRCh38 GP1BB / ClinGen.")
    print("Classification témoin réussie : GP1BB, 22-19724087-C-T (GRCh38).")
    report = engine.classify(Variant.parse("13-20189481-A-G"), {})
    if not any(
        r["context"].get("disease") == "MONDO:0019497"
        and r["context"].get("inheritance") == "AR"
        and {
            c["code"]: c["points"]
            for c in r["criteria"] if c["status"] == "applied"
        } == {"PS4": 4, "PM3": 2, "PP1": 4, "PP3": 1}
        for r in report.get("disease_reports", [])
    ):
        raise ValueError("Échec du témoin GJB2 / surdité récessive.")
    print("GJB2, 13-20189481-A-G : PS4, PM3, PP1 et PP3 vérifiés.")


def verify_main(root, argv):
    parser = argparse.ArgumentParser(description="Contrôler le kit et les ressources hors ligne.")
    parser.add_argument("--resources", help="Manifeste GRCh38 du laboratoire")
    args = parser.parse_args(argv)
    try:
        verify_files(root)
        config = read_resources(args.resources)
        verify_resources(config)
        with closing(Classifier(resources=args.resources)) as engine:
            if config:
                print(f"Configuration ouverte : {config['release']}.")
                print("Ressources déclarées : " + ", ".join(sorted(config.keys() - {"release", "assembly"})))
            else:
                verify_examples(engine)
            print(f"Index des mesures ouvert : {engine.track_release}.")
        print("Socle inclus : exons MANE et flancs, gènes–maladies, ClinGen, Varaico et articles relus.")
        verify_labels(config)
    except (ValueError, KeyError, TypeError, OSError, EOFError, sqlite3.Error) as exc:
        print(f"Échec du contrôle : {exc}", file=sys.stderr)
        return 2
    return 0


def verify_labels(config):
    for label, key in [
        ("FASTA complet", "reference"),
        ("VEP", "vep"),
        ("VCF gnomAD supplémentaire", "gnomad"),
        ("VCF prédictifs supplémentaires", "predictions"),
        ("ClinVar du manifeste SNV", "clinvar_db"),
    ]:
        state = "configuré" if config.get(key) else "non configuré"
        print(f"{label} : {state}.")
