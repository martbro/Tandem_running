"""Access only local FASTA/cache/VCF resources configured by the operator."""

import json
from functools import lru_cache
import os
import re
import shutil
import subprocess
from pathlib import Path

from .ann_vcf import csq_columns, parse_vcf_annotation


def local_path(root, value):
    if not isinstance(value, str) or not value.strip() or "://" in value:
        raise ValueError(f"Chemin de ressource locale attendu ({value!r}).")
    return (root / value).resolve()


def read_resources(path=None):
    path = path or os.environ.get("TANDEM_RESOURCES")
    if not path:
        default = Path(os.environ.get("TANDEM_PORTABLE_ROOT", ".")) / "tandem-resources.json"
        if not default.is_file():
            return {}
        path = default
    manifest = Path(path).resolve()
    cfg = json.loads(manifest.read_text(encoding="utf-8-sig"))
    if not isinstance(cfg, dict) or cfg.get("assembly") != "GRCh38":
        raise ValueError("Le manifeste doit déclarer assembly=GRCh38.")
    keys = {
        "assembly",
        "release",
        "reference",
        "mane_db",
        "annotation_db",
        "evidence_db",
        "vcep_dir",
        "ps3",
        "vep",
        "gnomad",
        "clinvar_db",
        "experts_db",
        "tracks_db",
        "screening_regions",
        "varaico_db",
        "predictions",
        "screening_counts",
    }
    if cfg.keys() - keys or not isinstance(cfg.get("release"), str) or not cfg["release"].strip():
        raise ValueError("Version absente ou clé de manifeste inconnue.")
    for key in (
        "reference",
        "mane_db",
        "annotation_db",
        "evidence_db",
        "vcep_dir",
        "ps3",
        "clinvar_db",
        "experts_db",
        "tracks_db",
        "screening_regions",
        "varaico_db",
    ):
        if key in cfg:
            cfg[key] = str(local_path(manifest.parent, cfg[key]))
    predictions = cfg.get("predictions", [])
    if not isinstance(predictions, list):
        raise ValueError("predictions doit être une liste de VCF locaux.")
    entries = [(key, cfg[key]) for key in ("gnomad", "vep") if key in cfg]
    for key, entry in entries + [("prediction", p) for p in predictions]:
        if (
            not isinstance(entry, dict)
            or not isinstance(entry.get("version"), str)
            or not entry["version"]
        ):
            raise ValueError(f"Version locale requise pour {key}.")
        file_key = "cache" if key == "vep" else "file"
        entry[file_key] = str(local_path(manifest.parent, entry.get(file_key)))
        tool = entry.get("executable", "vep" if key == "vep" else "tabix")
        command = shutil.which(tool) if isinstance(tool, str) and Path(tool).name == tool else None
        entry["executable"] = command or str(local_path(manifest.parent, tool))
        if not Path(entry["executable"]).is_file():
            raise ValueError(f"Exécutable local introuvable pour {key} ({tool}).")
        if key == "vep" and (
            not cfg.get("reference")
            or not Path(entry["cache"]).is_dir()
            or not entry["version"].isdigit()
        ):
            raise ValueError("VEP exige un cache local, une version numérique et un FASTA GRCh38.")
        if key == "prediction" and entry.get("format") not in {"spliceai", "csq"}:
            raise ValueError("Format prédictif attendu : spliceai ou csq.")
        if key == "gnomad":
            if "coverage" in entry:
                if entry.get("group") == "grpmax":
                    raise ValueError("Pour documenter une absence, configurez un groupe fixe.")
                coverage = entry["coverage"]
                if (
                    not isinstance(coverage, dict)
                    or not coverage.get("an")
                    or not str(coverage.get("scope_review") or "").strip()
                ):
                    raise ValueError("coverage requiert file, an et la justification scope_review.")
                coverage["file"] = str(local_path(manifest.parent, coverage.get("file")))
            for field in ("ac", "an", "group"):
                if not re.fullmatch(r"[A-Za-z0-9_]+", str(entry.get(field, ""))):
                    raise ValueError(f"Champ gnomAD requis : {field}.")
            if entry.get("eligible") is True and not entry.get("eligibility_source"):
                raise ValueError("Documentez eligibility_source pour le groupe gnomAD.")
    return cfg


def run_local(command, data=None):
    try:
        job = subprocess.run(
            command,
            input=data,
            capture_output=True,
            text=True,
            stdin=subprocess.DEVNULL if data is None else None,
            timeout=180,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError(f"Outil local indisponible : {command[0]} ({exc}).") from exc
    if job.returncode:
        raise ValueError(f"Échec de {Path(command[0]).name} : {job.stderr.strip()[-1000:]}")
    return job.stdout


def annotate_vep(variant, config, reference):
    command = [
        config["executable"],
        "--offline",
        "--cache",
        "--cache_version",
        config["version"],
        "--dir_cache",
        config["cache"],
        "--species",
        "homo_sapiens",
        "--assembly",
        "GRCh38",
        "--fasta",
        reference,
        "--format",
        "vcf",
        "--vcf",
        "--input_file",
        "STDIN",
        "--output_file",
        "STDOUT",
        "--no_stats",
        "--symbol",
        "--mane",
        "--hgvs",
        "--transcript_version",
        "--allele_number",
        "--numbers",
    ]
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    line = f"{variant.chrom}\t{variant.pos}\t.\t{variant.ref}\t{variant.alt}\t.\t.\t.\n"
    columns, rows = (), []
    for line in run_local(command, header + line).splitlines():
        if line.startswith("##INFO=<ID=CSQ,"):
            columns = csq_columns(line)
        elif line and not line.startswith("#"):
            rows.extend(parse_vcf_annotation(variant, line, columns))
    if not columns:
        raise ValueError("VEP local n’a pas rendu d’en-tête CSQ.")
    for row in rows:
        row["source"] = f"Ensembl VEP hors ligne {config['version']}"
        # The HGVS expression is relative to Feature, not necessarily its MANE pair.
        feature = row["vep"].get("Feature")
        if feature:
            row["transcript"] = feature
    return rows


@lru_cache(maxsize=64)
def local_header(command, path):
    lines = run_local([command, "-H", str(path)]).splitlines()
    for line in lines:
        if line.startswith(("##reference=", "##contig=", "##assembly=")) and re.search(
            r"(?i)(GRCh37|hg19|hs37d5|human_g1k_v37|assembly=b37)", line
        ):
            raise ValueError(f"VCF {path.name} déclaré sur un autre assemblage que GRCh38.")
    return lines


def query_site(variant, config):
    chrom = config.get("chrom_prefix", "chr") + variant.chrom
    path = Path(config["file"].replace("{chrom}", variant.chrom))
    if not path.is_file() or not any(Path(str(path) + ext).is_file() for ext in (".tbi", ".csi")):
        return path, [], f"Fichier VCF ou index local indisponible pour {chrom} ({path.name})."
    local_header(config["executable"], path)
    raw = run_local([config["executable"], str(path), f"{chrom}:{variant.pos}-{variant.pos}"])
    matching = []
    for line in raw.splitlines():
        fields = line.split("\t")
        if (
            len(fields) >= 8
            and fields[:2] == [chrom, str(variant.pos)]
            and fields[3] == variant.ref
            and variant.alt in fields[4].split(",")
        ):
            matching.append(line)
    return path, matching, ""


@lru_cache(maxsize=32)
def vep_columns(executable, path):
    for line in local_header(executable, path):
        if line.startswith("##INFO=<ID=CSQ,"):
            return csq_columns(line)
    raise ValueError(f"En-tête CSQ absent dans {path}.")


def add_predictions(variant, rows, entries):
    notes = []
    for cfg in entries:
        path, lines, message = query_site(variant, cfg)
        if message:
            notes.append(message)
        source = f"{path.name} ({cfg['version']})"
        for line in lines:
            fields = line.split("\t")
            if fields[6] not in {"PASS", "."}:
                continue
            if cfg["format"] == "csq":
                for record in parse_vcf_annotation(
                    variant, line, vep_columns(cfg["executable"], path)
                ):
                    for row in rows:
                        if row.get("gene") == record.get("gene") and row.get(
                            "transcript"
                        ) == record.get("transcript"):
                            for name in ("spliceai", "revel", "alphamissense"):
                                if name in record and name not in row:
                                    row[name] = record[name]
                                    row[name + "_source"] = source
                continue
            items = next(
                (
                    f.removeprefix("SpliceAI=")
                    for f in fields[7].split(";")
                    if f.startswith("SpliceAI=")
                ),
                "",
            )
            for item in items.split(","):
                data = item.split("|")
                if len(data) != 10 or data[0] != variant.alt or "." in data[2:6]:
                    continue
                scores = list(map(float, data[2:6]))
                if not all(0 <= score <= 1 for score in scores):
                    raise ValueError(f"Score SpliceAI invalide dans {source}.")
                for row in rows:
                    if row.get("gene") == data[1] and "spliceai" not in row:
                        row.update(
                            spliceai=max(scores),
                            spliceai_source=source,
                            spliceai_positions=dict(zip(("AG", "AL", "DG", "DL"), data[6:])),
                        )
                        lof = dict(row.get("lof") or {})
                        lof.setdefault("spliceai_donor_loss", scores[3])
                        row["lof"] = lof
    return notes


@lru_cache(maxsize=64)
def indexed_contigs(command, path):
    return set(run_local([command, "-l", str(path)]).splitlines())


def covered_absence(variant, config, sites):
    coverage = config.get("coverage")
    if not coverage or config.get("eligible") is not True:
        return None
    chrom = config.get("chrom_prefix", "chr") + variant.chrom
    command = config["executable"]
    if chrom not in indexed_contigs(command, sites):
        return None
    path = Path(coverage["file"].replace("{chrom}", variant.chrom))
    if not path.is_file() or not any(Path(str(path) + ext).is_file() for ext in (".tbi", ".csi")):
        return None
    local_header(command, path)
    for line in run_local(
        [command, str(path), f"{chrom}:{variant.pos}-{variant.pos}"]
    ).splitlines():
        f = line.split("\t")
        if (
            len(f) < 8
            or f[0] != chrom
            or f[1] != str(variant.pos)
            or f[3] != variant.ref
            or f[6] != "PASS"
            or f[4] not in {".", "<NON_REF>", "<*>"}
        ):
            continue
        info = dict(k.split("=", 1) for k in f[7].split(";") if "=" in k)
        n = info.get(coverage["an"], "")
        if n.isdecimal() and int(n) > 0:
            return dict(
                population_ac=0,
                population_an=int(n),
                population_group=config["group"],
                population_source=f"gnomAD {config['version']} {sites.name} + {path.name}",
                population_absence_verified=True,
                population_pass=True,
                population_eligible=True,
                population_eligibility_source=coverage["scope_review"],
            )
    return None


def population(variant, config):
    path, lines, message = query_site(variant, config)
    if message:
        return {}, message
    source = f"gnomAD {config['version']} {path.name}"
    for line in lines:
        fields = line.split("\t")
        # The official sites files are split biallelic. Never mix allele counts.
        if fields[3:5] != [variant.ref, variant.alt]:
            continue
        info = dict(x.split("=", 1) for x in fields[7].split(";") if "=" in x)
        ac, an = info.get(config["ac"], "."), info.get(config["an"], ".")
        if not ac.isdecimal() or not an.isdecimal() or not 0 <= int(ac) <= int(an) or int(an) == 0:
            return {}, f"{source} : AC/AN indisponibles pour le groupe configuré."
        data = {
            "population_source": source,
            "population_group": info.get("grpmax", "grpmax")
            if config["group"] == "grpmax"
            else config["group"],
            "population_ac": int(ac),
            "population_an": int(an),
            "population_pass": fields[6] == "PASS",
            "population_eligible": config.get("eligible") is True,
            "population_eligibility_source": config.get("eligibility_source", ""),
        }
        faf, fan = info.get(config.get("popmax_faf")), info.get(config.get("popmax_an"))
        if faf not in (None, ".") and fan and fan.isdecimal() and 0 <= float(faf) <= 1:
            if fields[6] == "PASS":
                data.update(popmax_faf=float(faf), popmax_an=int(fan))
        return data, source
    if not lines:
        absent = covered_absence(variant, config, path)
        if absent:
            return absent, absent["population_source"]
    return {}, f"{source} : aucune ligne biallélique concordante ; absence non démontrée."
