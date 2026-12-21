"""Partial ClinGen PVS1 rules. Require a verified native MANE SNV."""

from .rule_lof import VALIDITIES, splice_change
from .rule_prediction import splice_score
from .rule_results import number

NMD_ONLY = {"ITGA2B", "ITGB3", "IL2RG", "ADA", "DCLRE1C", "ACADVL"}
INITIATION = {
    "GAA": "strong", "ACADVL": "strong", "RPE65": "strong",
    "HNF4A": "strong", "GCK": "supporting", "GAMT": "moderate",
    "HNF1A": "very_strong", "IDUA": "very_strong",
}


def coding_limit(gene, codon, change, meta):
    if gene == "HNF1A":
        if change < 1768:
            return "very_strong", "variant en amont de c.1768"
        if change > 1803:
            return "supporting", "variant au-delà de c.1803"
        if change > 1768:
            return "strong", "c.1769 à c.1803"
    if gene == "HNF4A":
        if codon <= 419:
            return "very_strong", "jusqu’au codon 419 inclus"
        return "supporting", "à partir du codon 420"
    if gene == "RPE65":
        if codon <= 528:
            return "very_strong", "codons 2 à 528"
        return "strong", "codons 529 à 533"
    if gene == "GAA" and codon < 916:
        return "very_strong", "en amont du codon 916"
    return decay_limit(gene, codon, meta)


def decay_limit(gene, codon, meta):
    nmd = meta.get("computed_lof", {}).get("predicted_nmd")
    if nmd is True:
        if gene in NMD_ONLY or gene in {"GAMT", "GCK"}:
            return "very_strong", "branche NMD du panel"
        if gene == "DICER1" and codon < 1850:
            return "very_strong", "NMD et arrêt avant Pro1850"
    if nmd is False:
        if gene == "GAA" and codon > 916:
            return "moderate", "échappement après le codon 916"
        if gene == "GAMT":
            length = meta["protein_length"]
            lost = (length - codon + 1) * 10
            if lost != length:
                level = "strong" if lost > length else "moderate"
                return level, "échappement, seuil de perte de 10 %"
        if gene == "GCK" and meta.get("exon_number") == 10:
            return "very_strong", "exception de l’exon 10"
    return None, "Aucune branche automatique sûre à cette position."


def caution(ann, report, rows):
    if not report["reference_checked"] or report["vcep"].get("profile"):
        return "Vérifier la référence ou suivre le profil local."
    if report["context"].get("gene_disease_validity") not in VALIDITIES:
        return "Validité de l’association à vérifier."
    if any(rows[c]["status"] == "applied" for c in ("BP4", "BP7", "BS3")):
        return "Donnée bénigne concurrente à vérifier."
    call = ann.get("loftee") or {}
    if call.get("call") == "LC" or call.get("filters") or call.get("flags"):
        return "Avertissement LOFTEE, revue requise."
    lof = ann.get("lof") or {}
    if lof.get("alternative_functional_transcript") is True:
        return "Transcrit alternatif fonctionnel à examiner."
    if lof.get("rna_confirmed") or ann.get("bp7_rna_used"):
        return "Interpréter les résultats ARN avant de prédire une perte."
    if lof.get("transcript_relevant") is False or lof.get("rescue_possible"):
        return "Transcrit non pertinent ou sauvetage possible."


def splice_defect(spec, native, ann):
    """GN120 permits predicted canonical defects without assuming a skip."""
    if spec["gene"] != "RPE65":
        return False
    meta = native.get("transcript_geometry", {})
    offset = native.get("splice_offset")
    if offset not in (-2, -1, 1, 2) or not native.get("hgvsc"):
        return False
    if ann.get("splice_offset", offset) != offset:
        return False
    if meta.get("splice_motif") != ("GT" if offset > 0 else "AG"):
        return False
    if splice_change({}, native) == "+2T>C":
        return False
    if ann.get("splice_effect_predicted") is False:
        return False
    score = splice_score(ann)
    if ann.get("spliceai") is not None:
        ds = ann.get("spliceai_deltas")
        if score is None or not isinstance(ds, (list, tuple)) or len(ds) != 4:
            return False
        return (number(ds[3 if offset > 0 else 1], 0, 1) or 0) >= .2
    return True


def explain(row, ann):
    """Distinguish a projection from observed RNA or an ACMG assignment."""
    if ann.get("projection_conflict") or row["status"] != "not_evaluable":
        return
    meta = ann.get("transcript_geometry") or {}
    tx = meta.get("transcript")
    if not tx or tx != ann.get("transcript"):
        return
    note = meta.get("nmd_note")
    if meta.get("exon_skip_prediction") and meta.get("exon_number"):
        skip = meta["exon_skip_prediction"]
        frame = "hors cadre" if skip.get("splice_out_of_frame") else "en phase"
        note = (
            f"Saut de l’exon {meta['exon_number']} {frame} hypothétique. "
            "Vérifier les sites cryptiques et les données ARN."
        )
    if note and note not in row["reason"]:
        row["reason"] += f" {note}"
