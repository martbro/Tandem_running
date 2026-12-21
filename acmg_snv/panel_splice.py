"""Conservative screening of hypothetical single-exon skips on GRCh38."""

import gzip
import hashlib
import json
from functools import lru_cache
from pathlib import Path

from .panel_loss import splice_defect
from .rule_lof import splice_change
from .rule_prediction import splice_score
from .rule_results import number

SHA = "ef27609f683b9bb2ba5a8e5b7d5c692bb35d42c71d6085d6dc6cbf3e1948f1db"
FRAMESHIFT = {
    "HNF1A": {2, 3, 4, 5, 6, 8, 9},
    "HNF4A": {2, 3, 4, 6},
    "GCK": {2, 3, 6, 7},
}


@lru_cache(maxsize=1)
def atlas():
    path = Path(__file__).with_name("data") / "splice-mane.json.gz"
    raw = gzip.decompress(path.read_bytes())
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("Atlas OpenSpliceAI altéré.")
    return json.loads(raw)["genes"]


def measure(spec, row, ann):
    entry = atlas().get(spec["gene"])
    tx = spec["transcript"]
    if not entry or tx != entry["transcript"] or tx != row.get("transcript"):
        return
    values = entry["records"].get(ann.get("key"))
    if values:
        ref, alt, loss, gain, *ds = values
        return dict(
            model="OpenSpliceAI MANE 400nt", transcript=tx,
            ref=ref, alt=alt, loss_min=loss, gain_max=gain,
            deltas=dict(zip(("AG", "AL", "DG", "DL"), ds)),
        )


def concordant(ann, offset):
    if ann.get("splice_effect_predicted") is False:
        return False
    if ann.get("spliceai") is None and "spliceai_deltas" not in ann:
        return True
    ds = ann.get("spliceai_deltas")
    if not isinstance(ds, (tuple, list)) or len(ds) != 4:
        return False
    if any(number(d, 0, 1) is None for d in ds):
        return False
    if ann.get("spliceai_complete") is False or splice_score(ann) != max(ds):
        return False
    return ds[3 if offset > 0 else 1] >= .8 and max(ds[0], ds[2]) < .2


def filter_site(row, ann, data, skip):
    offset = row.get("splice_offset")
    meta = row["transcript_geometry"]
    if offset not in (-2, -1, 1, 2) or not row.get("hgvsc"):
        return "site", "Position à vérifier."
    if ann.get("splice_offset", offset) != offset:
        return "site", "Position discordante."
    if meta.get("splice_motif") != ("GT" if offset > 0 else "AG"):
        return "site", "Motif hors GT/AG."
    if splice_change({}, row) == "+2T>C":
        return "site", "Donneur GC résiduel possible."
    lof = ann.get("lof") or {}
    fields = ("splice_out_of_frame", "predicted_nmd")
    if lof.get("splice_cautions_reviewed") is False or any(
        k in lof and lof[k] is not skip.get(k) for k in fields
    ):
        return "conflict", "Hypothèse de saut à revoir."
    if not concordant(ann, offset):
        return "conflict", "Prédiction externe incomplète ou discordante."
    if data["gain_max"] >= .2:
        return "gain", "Autre site possible à ±50 nt."
    if data["ref"] < .8 or data["alt"] > .2 or data["loss_min"] < .8:
        return "loss", "Perte du site insuffisamment étayée."


def shifted(gene, exon, skip):
    if exon in FRAMESHIFT.get(gene, ()):
        return "very_strong"
    stop = skip.get("stop_residue")
    if not stop:
        return
    nmd = skip.get("predicted_nmd")
    if gene == "GAA":
        if stop < 916:
            return "very_strong"
        if stop > 916 and nmd is False:
            return "moderate"
    if nmd is True and gene in {"PAH", "IDUA", "ACADVL"}:
        return "very_strong"


def preserved(gene, exon, skip):
    ratio = skip["protein_fraction_lost"]
    if gene == "PAH" and exon in {9, 10}:
        return "strong"
    if gene == "GAA":
        if exon in {8, 10, 18}:
            return "very_strong"
        if exon in {6, 9}:
            return "strong"
        if exon in {17, 19} and ratio < .1:
            return "moderate"
    if gene == "GCK":
        if exon in {8, 9} and ratio > .1 or exon in {4, 5} and ratio < .1:
            return "very_strong"
    if gene == "HNF1A" and exon == 7 and ratio > .1:
        return "very_strong"
    if gene == "HNF4A" and exon in {5, 7, 8, 9} and ratio > .1:
        return "strong"


def rationale(gene, exon, skip):
    if skip["splice_out_of_frame"]:
        if gene == "GAA":
            return "Seuil du panel au codon 916."
        if gene in FRAMESHIFT:
            return "Décalage de cadre de cet exon ciblé par le panel."
        return "Perte de fonction avec NMD prédit."
    if gene == "GAA":
        if exon in {8, 10}:
            return "Perte de résidus critiques du site actif."
        if exon == 18:
            return "Perte de cet exon décrite comme pathogène par le panel."
        if exon in {6, 9}:
            return "Atteinte du domaine catalytique."
        return "Perte inférieure à 10 % pour cet exon."
    if gene == "PAH":
        return "Cadre conservé selon le panel."
    if gene == "GCK" and exon in {4, 5}:
        return "Atteinte du site de liaison du glucose."
    return "Perte supérieure à 10 % pour cet exon ciblé par le panel."


def project(gene, meta, skip):
    exon = meta["exon_number"]
    if not skip:
        return None, "boundary", "Saut d’exon interne non modélisé."
    if gene in {"ITGA2B", "ITGB3", "GAMT"}:
        return None, "panel", "Vérifier le mécanisme et l’arbre du panel."
    if skip["splice_out_of_frame"]:
        level = shifted(gene, exon, skip)
        detail = "hors cadre"
        if skip.get("stop_residue"):
            detail += f", arrêt au codon {skip['stop_residue']}"
            detail += ". " + skip["nmd_note"].rstrip(".")
    else:
        level = preserved(gene, exon, skip)
        detail = f"en phase, perte de {skip['protein_fraction_lost']:.1%}"
    if not level:
        return None, "panel", f"Projection {detail}. Force à vérifier."
    reason = rationale(gene, exon, skip)
    text = f"Saut hypothétique de l’exon {exon} {detail}. {reason}"
    return level, "projected", text + " ARN à vérifier."


def decision(spec, row, ann, target):
    data = measure(spec, row, ann)
    if not data:
        return None, "Défaut d’épissage à confirmer selon le panel."
    target["splice_prediction"] = data
    text = (
        f"{row.get('hgvsc')} · OpenSpliceAI, perte min. {data['loss_min']:.3f}"
        f", gain max. {data['gain_max']:.3f}. "
    )
    if spec["gene"] == "RPE65":
        data["state"] = "GN120"
        if splice_defect(spec, row, ann):
            return "very_strong", text + "GN120, prédiction indicative."
        return None, text + "Défaut d’épissage à confirmer selon GN120."
    meta = row["transcript_geometry"]
    skip = meta.get("exon_skip_prediction")
    block = filter_site(row, ann, data, skip or {})
    if block:
        data["state"], why = block
        return None, text + why
    level, data["state"], why = project(spec["gene"], meta, skip)
    return level, text + why
