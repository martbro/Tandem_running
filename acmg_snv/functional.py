"""Match curated protein assays to the allele and clinical context they assess."""

import csv
import io
import re
from pathlib import Path

from .gene_catalog import disease_token
from .model import STRENGTHS, Variant


_SCOPE_FIELDS = ("gene", "disease", "mechanism")
_UNSPECIFIED = {"", ".", "-", "*", "?", "n/a", "na", "none", "unknown",
                "unspecified", "other", "autre", "inconnu", "inconnue",
                "non précisé", "non précisée", "à préciser"}
_MECHANISMS = {
    "lof": "LOF", "loss of function": "LOF", "perte de fonction": "LOF",
    "gof": "GOF", "gain of function": "GOF", "gain de fonction": "GOF",
    "dn": "DN", "dominant negative": "DN", "dominant négatif": "DN",
    "effet dominant négatif": "DN",
}


def assay_scope(data):
    """Return comparable scope fields; empty fields never qualify as a match."""
    fields = []
    for key in _SCOPE_FIELDS:
        value = data.get(key)
        value = " ".join(value.casefold().split()) if isinstance(value, str) else ""
        fields.append("" if value in _UNSPECIFIED else value)
    gene, disease, mechanism = fields
    mondo = re.fullmatch(r"(?:https?://purl\.obolibrary\.org/obo/)?mondo[:_](\d+)", disease)
    if mondo:
        disease = f"MONDO:{mondo[1]}"
    mechanism = " ".join(re.split(r"[\s_-]+", mechanism))
    return gene.upper(), disease, _MECHANISMS.get(mechanism, "")


def load_ps3(path=None, *, text=None, source_name=None):
    """Read an allele-indexed UTF-8 TSV/CSV table, including legacy rows."""
    if path is not None and text is not None:
        raise ValueError("Indiquez une seule source pour le fichier PS3.")
    if path is not None:
        text = Path(path).read_text(encoding="utf-8-sig")
    if not text or not text.strip():
        return {}
    content = text.lstrip("\ufeff")
    delimiter = "\t" if "\t" in content.splitlines()[0] else ","
    reader = csv.DictReader(io.StringIO(content), delimiter=delimiter)
    if not {"variant", "strength", "reason"} <= set(reader.fieldnames or []):
        raise ValueError("PS3 exige les colonnes variant, strength, reason.")
    if len(reader.fieldnames) != len(set(reader.fieldnames)):
        raise ValueError("Colonne dupliquée dans le fichier PS3.")
    source = Path(path).name if path is not None else source_name or "fichier PS3 importé"
    result = {}
    seen = set()
    for raw in reader:
        if None in raw or any(value is None for value in raw.values()):
            raise ValueError(f"Ligne PS3 mal formée : {reader.line_num}.")
        key = Variant.parse(raw["variant"]).key
        strength = raw["strength"].strip().lower()
        reason = raw["reason"].strip()
        if strength not in STRENGTHS or not reason:
            raise ValueError(f"Force ou justification PS3 invalide, ligne {reader.line_num}.")
        scope = assay_scope(raw)
        if (key, scope) in seen:
            raise ValueError(f"Plusieurs lignes PS3 pour {key} dans le même contexte.")
        seen.add((key, scope))
        record = {
            "strength": strength, "reason": reason,
            "source": raw.get("source", "").strip() or source,
            "evidence_ids": [raw.get("evidence_id", "").strip()
                             or f"laboratoire:PS3:{key}"],
            "origin": "laboratory_ps3",
            "scope": {field: raw.get(field, "").strip() for field in _SCOPE_FIELDS},
        }
        result.setdefault(key, []).append(record)
    return result


def annotation_assay(annotation, variant_key):
    """The containing annotation identifies the allele; check any explicit ID."""
    record = annotation.get("functional_ps3")
    if not isinstance(record, dict) or record.get("validated") is not True:
        return None
    required = ("reason", "source", "evidence_id")
    if not all(isinstance(record.get(k), str) and record[k].strip() for k in required):
        return None
    if record.get("strength") not in STRENGTHS:
        return None
    if "variant" in record:
        value = record["variant"]
        if not isinstance(value, str) or Variant.parse(value).key != variant_key:
            raise ValueError("Allèle de la preuve functional_ps3 discordant.")
    return {
        "strength": record["strength"], "reason": record["reason"],
        "source": record["source"], "evidence_ids": [record["evidence_id"]],
        "origin": "curated",
        "scope": {field: record.get(field, "") for field in _SCOPE_FIELDS},
    }


def functional_evidence(annotation, context, variant_key, laboratory_tables, disease_aliases=()):
    """Prefer a matching imported lab assay, then configured lab and literature."""
    wanted = assay_scope(context)
    candidates = []
    for table in laboratory_tables:
        records = (table or {}).get(variant_key, [])
        # Existing Python clients may still pass a single legacy row per allele.
        candidates.extend([records] if isinstance(records, dict) else records)
    curated = annotation_assay(annotation, variant_key)
    if curated:
        candidates.append(curated)
    aliases = {disease_token(value) for value in disease_aliases}
    for row in candidates:
        gene, disease, mechanism = assay_scope(row.get("scope", {}))
        same_disease = disease == wanted[1] or (
            disease_token(disease) in aliases and disease_token(wanted[1]) in aliases
        )
        if all(wanted) and same_disease and (gene, mechanism) == (wanted[0], wanted[2]):
            return {**row, "status": "applied"}
    if candidates:
        return {
            "status": "not_applied", "strength": None,
            "reason": "Essai PS3 non coté : le gène, la maladie et le mécanisme "
                      "doivent être précisés et correspondre à ceux de l’essai.",
            "functional_observations": candidates,
        }
    return None
