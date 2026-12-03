"""Portable subset of local gnomAD and prediction tracks for a list of GRCh38 SNVs."""

import gzip
import json
import math
import re
from contextlib import ExitStack
from pathlib import Path

from .ann_mane import ManeStore
from .annotations import new_db
from .model import CHROMOSOMES, Variant
from .offline_sources import add_predictions, population, read_resources
from .panel_reference import PanelReference

DATA = Path(__file__).with_name("data")
SCORES = ("revel", "spliceai", "alphamissense")


def create_cache(db, release):
    db.execute("CREATE TABLE track(allele TEXT PRIMARY KEY, payload TEXT) WITHOUT ROWID")
    db.execute("CREATE TABLE prediction(allele,gene,tx,payload, PRIMARY KEY(allele,gene,tx)) WITHOUT ROWID")
    db.execute("CREATE TABLE track_release(release TEXT)")
    db.execute("INSERT INTO track_release VALUES (?)", (release,))


def build_tracks(variants, output, manifest):
    config = read_resources(manifest)
    if not (config.get("gnomad") or config.get("predictions")):
        raise ValueError("Déclarer gnomad ou predictions dans le manifeste de préparation.")
    with ExitStack() as stack:
        reference = PanelReference(DATA / "mane-grch38-bases.sqlite")
        stack.callback(reference.close)
        mane = ManeStore(DATA / "mane-v1.5.sqlite", reference)
        stack.callback(mane.close)
        db = stack.enter_context(new_db(output))
        create_cache(db, config["release"])
        stream = stack.enter_context(open(variants, encoding="utf-8-sig"))
        for n, line in enumerate(stream, 1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) not in (1, 3) or not all(f.strip() for f in fields):
                raise ValueError(f"Ligne {n} : variant seul ou variant, gène et transcrit séparés par des tabulations.")
            variant = Variant.parse(fields[0].strip())
            covered = reference.interval(variant.chrom, variant.pos)
            if covered:
                reference.check(variant)
            if not db.execute("SELECT 1 FROM track WHERE allele=?", (variant.key,)).fetchone():
                values, note = population(variant, config["gnomad"]) if "gnomad" in config else ({}, "")
                db.execute("INSERT INTO track VALUES (?,?)", (variant.key, json.dumps([values, note])))
            if not config.get("predictions"):
                continue
            rows = []
            if len(fields) == 3:
                rows.append({"gene": fields[1].strip().upper(), "transcript": fields[2].strip()})
            elif covered:
                rows = [{"gene": a["gene"], "transcript": a["transcript"]} for a in mane.lookup(variant)]
            for row in rows:
                messages = add_predictions(variant, [row], config["predictions"])
                gene, tx = row.pop("gene"), row.pop("transcript")
                db.execute("INSERT OR REPLACE INTO prediction VALUES (?,?,?,?)",
                           (variant.key, gene, tx, json.dumps([row, messages])))
        count = db.execute("SELECT count(*) FROM track").fetchone()[0]
        if not count:
            raise ValueError("Liste de variants vide.")
        return count


def apply_tracks(db, release, variant, rows, resources):
    stored = db.execute("SELECT payload FROM track WHERE allele=?", (variant.key,)).fetchone()
    if not stored:
        return []
    notes = []
    values, message = json.loads(stored[0])
    for row in rows:
        if "gnomad" not in resources and not any(k.startswith(("population_", "popmax_")) for k in row):
            row.update(values)
            if message:
                notes.append(message)
        if resources.get("predictions"):
            continue
        hit = db.execute("SELECT payload FROM prediction WHERE allele=? AND gene=? AND tx=?",
                         (variant.key, row.get("gene"), row.get("transcript"))).fetchone()
        if hit:
            saved, messages = json.loads(hit[0])
            notes.extend(messages)
            for score in SCORES:
                if score in saved and score not in row:
                    row[score] = saved[score]
                    row[score + "_source"] = saved[score + "_source"]
                    if score == "spliceai":
                        if "spliceai_positions" in saved:
                            row["spliceai_positions"] = saved["spliceai_positions"]
                        if saved.get("lof"):
                            row["lof"] = saved["lof"] | (row.get("lof") or {})
    return list(dict.fromkeys([f"Index de variables consulté : {release}.", *notes]))


def mane_revel(info, columns, alt):
    raw = info.get("revel_max", ".")
    if raw == ".":
        return None
    score = float(raw)
    if not math.isfinite(score) or not 0 <= score <= 1:
        raise ValueError("REVEL max hors de [0,1].")
    scopes = set()
    for entry in info.get("vep", "").split(","):
        row = dict(zip(columns, entry.split("|")))
        if row.get("Allele") != alt or "missense_variant" not in row.get("Consequence", "").split("&"):
            continue
        if not (row.get("MANE_SELECT") or row.get("CANONICAL") == "YES"):
            continue
        accessions = [s for s in (row.get("MANE_SELECT", ""), row.get("Feature", ""))
                      if re.fullmatch(r"NM_\d+\.\d+", s)]
        if len(set(accessions)) != 1 or not row.get("SYMBOL") or not row.get("HGVSp"):
            return None
        scopes.add((row["SYMBOL"], accessions[0], row["HGVSp"].split(":")[-1]))
    if len(scopes) == 1:
        gene, tx, _ = scopes.pop()
        return gene, tx, score
    return None


def index_exome_sites(files, output):
    release = "gnomAD v4.1 exomes GRCh38"
    with new_db(output) as db:
        create_cache(db, release)
        for file in files:
            compressed = str(file).endswith((".gz", ".bgz"))
            with (gzip.open if compressed else open)(file, "rt", encoding="utf-8") as src:
                columns = []
                declared = set()
                for line in src:
                    if line.startswith("##contig=<") and "assembly=gnomAD_GRCh38" in line:
                        declared.add(line.split("ID=", 1)[1].split(",")[0])
                    elif line.startswith("##INFO=<ID=vep,") and "Format: " in line:
                        columns = line.split("Format: ", 1)[1].split('"')[0].split("|")
                    elif line.startswith("#CHROM\t"):
                        break
                if not declared or not {"Allele", "MANE_SELECT", "CANONICAL", "SYMBOL", "Consequence", "HGVSp", "Feature"} <= set(columns):
                    raise ValueError(f"{file} : en-tête sites gnomAD v4.1 GRCh38 attendu.")
                for line in src:
                    chrom, pos, _, ref, alt, _, filt, data = line.rstrip().split("\t", 8)[:8]
                    if (chrom not in declared or chrom.removeprefix("chr") not in CHROMOSOMES or
                            filt != "PASS" or ref not in {"A","C","G","T"} or alt not in {"A","C","G","T"}):
                        continue
                    variant = Variant(chrom, int(pos), ref, alt)
                    info = dict(f.split("=", 1) for f in data.split(";") if "=" in f)
                    group = info.get("grpmax", "")
                    ac, an = info.get("AC_grpmax", ""), info.get("AN_grpmax", "")
                    values = {}
                    if group not in ("", ".") and ac.isdecimal() and an.isdecimal() and 0 < int(an) and int(ac) <= int(an):
                        values = dict(population_source=release, population_pass=True, population_group=group,
                                      population_ac=int(ac), population_an=int(an), population_eligible=False)
                        faf_group = info.get("fafmax_faf95_max_gen_anc")
                        fan = info.get("AN_" + (faf_group or ""), "")
                        faf = info.get("fafmax_faf95_max", ".")
                        if faf_group and fan.isdecimal() and int(fan) > 0 and faf != "." and 0 <= float(faf) <= 1:
                            values.update(popmax_faf=float(faf), popmax_an=int(fan), popmax_group=faf_group)
                    pred = mane_revel(info, columns, alt)
                    if values or pred:
                        db.execute("INSERT INTO track VALUES (?,?)", (variant.key, json.dumps([values, ""])))
                    if pred:
                        gene, tx, score = pred
                        saved = {"revel": score, "revel_source": release + " / REVEL v1.3, MANE univoque"}
                        db.execute("INSERT INTO prediction VALUES (?,?,?,?)", (variant.key,gene,tx,json.dumps([saved, []])))
        count = db.execute("SELECT COUNT(*) FROM track").fetchone()[0]
        if not count:
            raise ValueError("Aucune mesure gnomAD exploitable.")
        return count
