"""Resolve a gene–disease context against the versioned offline catalogue."""

import csv
import gzip
import json
import re
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .model import INHERITANCES


DATA = Path(__file__).resolve().parents[1] / "catalogue" / "genes-maladies"
POSITIVE = "association rapportée avec niveau publié"
ASSESSED = "association germinale Orphanet évaluée"
VCEP = "périmètre VCEP uniquement"
NEGATIVE = "association contestée, réfutée ou non établie"
OPPOSED = "avis favorables et défavorables"
UNDER_REVIEW = "fiche G2P en révision"
GRADES = ("limited", "moderate", "strong", "definitive")
MECHANISMS = {"LOF", "GOF", "DN"}
REFERENCE_FIELDS = ("source", "organisme", "record_id", "url", "niveau",
                    "mecanisme", "preuve_mecanisme", "statut_source", "date_evaluation")
RECORD_FIELDS = ("disease", "disease_id", "inheritance", "statut_association",
                 "niveaux_gencc", "confiance_g2p", "mecanismes_rapportes",
                 "source_et_appui_mecanisme", "revue_mecanisme",
                 "exigences_alleliques_g2p", "qualificatifs_g2p",
                 "transmission_maladie_orphanet", "evaluation_orphanet",
                 "profils_vcep", "sources", "notes_identifiants")


def parts(value):
    return set(filter(None, value.split(" | ")))


def disease_token(value):
    """Recognize exact labels and standard identifier spellings."""
    text = " ".join(str(value or "").casefold().split())
    match = re.fullmatch(r"(?:(?:https?://purl\.obolibrary\.org/obo/)?"
                         r"(mondo|omim|orpha|orphanet)[:_])(\d+)", text)
    if match:
        prefix, digits = match.groups()
        return ("orpha" if prefix == "orphanet" else prefix) + ":" + digits
    return text


def align_evidence_diseases(annotation, context, aliases):
    """Match scoped evidence using verified identifiers, keeping the original report intact."""
    known = {disease_token(a) for a in aliases}
    disease = context.get("disease")
    if not disease or disease_token(disease) not in known:
        return annotation

    def aligned(item):
        if isinstance(item, dict) and disease_token(item.get("disease")) in known:
            return dict(item, disease=disease)
        return item

    normalized = dict(annotation)
    if "lof" in normalized:
        normalized["lof"] = aligned(normalized["lof"])
    if isinstance(normalized.get("comparators"), list):
        normalized["comparators"] = [aligned(row) for row in normalized["comparators"]]
    return normalized


def safe_identity(row):
    note = row["notes_identifiants"]
    return not any(flag in note for flag in ("discordant", "sans remplacement"))


def eligible(row):
    return safe_identity(row) and row["statut_association"] in {POSITIVE, ASSESSED}


def valid_grade(row):
    levels = {x.lower() for x in parts(row["niveaux_gencc"]) | parts(row["confiance_g2p"])}
    # GenCC Supportive has no calibrated equivalence on the Limited–Definitive scale.
    if levels <= set(GRADES) | {"supportive"}:
        return next((g for g in GRADES if g in levels), "supportive" if levels else None)
    return None


def restricted(row, context):
    qualifiers = row["qualificatifs_g2p"].casefold()
    if any(flag in qualifiers for flag in ("restricted mutation set", "imprinted", "mosaic")):
        return True
    requirement = parts(row["exigences_alleliques_g2p"])
    zygosities = {"monoallelic_X_hemizygous": "hemizygous",
                  "monoallelic_X_heterozygous": "heterozygous"}
    expected = {value for term, value in zygosities.items() if term in requirement}
    return bool(expected and (len(expected) != 1 or context.get("zygosity") not in expected))


def resolve_mechanism(row, unscoped, mode_count, context):
    """Return a suggestion, an applicable value (if warranted), and its rationale."""
    mechanisms = parts(row["mecanismes_rapportes"])
    if not mechanisms:
        return None, None, None
    if len(mechanisms) != 1 or not mechanisms <= MECHANISMS:
        return None, None, "Les mécanismes rapportés ne déterminent pas un mécanisme unique utilisable."
    proposed = next(iter(mechanisms))
    if restricted(row, context):
        return proposed, None, "Le mécanisme publié est restreint à certains variants ou génotypes."
    if row["revue_mecanisme"] == UNDER_REVIEW:
        return proposed, None, "La fiche de mécanisme est en révision."
    if row["confiance_g2p"] and not parts(row["confiance_g2p"]) <= {"definitive", "strong", "moderate"}:
        return proposed, None, "L’association évaluée par Gene2Phenotype a un niveau faible ou discordant."
    support = parts(row["source_et_appui_mecanisme"])
    if unscoped:
        other = parts(unscoped["mecanismes_rapportes"])
        if other - {proposed}:
            return proposed, None, "Une fiche sans transmission attribuée rapporte un mécanisme différent."
    if f"Gene2Phenotype {proposed} (evidence)" in support:
        return proposed, proposed, None
    if (f"Gene2Phenotype {proposed} (inferred)" in support and unscoped
            and mode_count == 1 and eligible(unscoped)
            and f"Orphanet {proposed} (Assessed)" in parts(unscoped["source_et_appui_mecanisme"])):
        return proposed, proposed, "Le mécanisme inféré pour cette transmission est corroboré par Orphanet pour le même gène et la même maladie."
    return proposed, None, "Le mécanisme reste une proposition documentée pour la revue."


class GeneCatalog:
    """Load one catalogue snapshot once, and look up only the candidate gene."""

    def __init__(self, path=DATA):
        self.by_gene = defaultdict(list)
        self.exact_ids = {}
        self.aliases_by_id = defaultdict(list)
        self.symbols = {}
        self.references = defaultdict(list)
        self.columns = ()
        self.snapshot = ""
        self.available = False
        path = Path(path)
        # Standalone copies of the historical package can run without this dataset.
        try:
            mapping = Path(__file__).with_name("data") / "mondo_exact.tsv.gz"
            with gzip.open(mapping, "rt", encoding="utf-8") as stream:
                for entry in csv.DictReader(stream, delimiter="\t"):
                    source, target = entry["source_id"], entry["mondo_id"]
                    self.exact_ids[disease_token(source)] = target
                    self.aliases_by_id[target].append(source)
            self.snapshot = json.loads((path / "sources.json").read_text(encoding="utf-8"))["snapshot"]
            with gzip.open(path / "genes_maladies.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                self.columns = tuple(reader.fieldnames or ())
                for row in reader:
                    self.by_gene[row["gene"]].append(tuple(row[c] for c in self.columns))
                    self.symbols[row["hgnc_id"]] = row["gene"]
            with gzip.open(path / "assertions.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    if row["integration"] == "catalogue":
                        key = (row["hgnc_id"], row["disease_id"], row["inheritance"])
                        self.references[key].append(tuple(row[k] for k in REFERENCE_FIELDS))
            self.available = True
        except FileNotFoundError:
            self.by_gene.clear()
            self.symbols.clear()

    def lookup(self, gene):
        key = str(gene or "").strip().upper()
        symbol = self.symbols.get(key, key)
        return tuple(dict(zip(self.columns, r)) for r in self.by_gene.get(symbol, ()))

    def disease_rows(self, rows, requested):
        wanted = disease_token(requested)
        direct = [r for r in rows if disease_token(r["disease_id"]) == wanted]
        if direct:
            return direct
        mapped = self.exact_ids.get(wanted)
        return [r for r in rows if disease_token(r["disease"]) == wanted
                or (safe_identity(r) and mapped == r["disease_id"])]

    def describe(self, rows, details):
        details["records"] = [{k: r[k] for k in RECORD_FIELDS if r[k]} for r in rows]
        details["sources"] = sorted({s for r in rows for s in parts(r["sources"])})
        for row in rows:
            key = row["hgnc_id"], row["disease_id"], row["inheritance"]
            for values in self.references.get(key, ()):
                details["references"].append({k: v for k, v in zip(REFERENCE_FIELDS, values) if v}
                                             | {"inheritance": row["inheritance"]})

    def prefill(self, context, gene):
        values = dict(context)
        rows = [r for r in self.lookup(gene) if r["disease_id"]]
        details = {"gene": gene or "", "snapshot": self.snapshot, "applied": {}, "suggested": {},
                   "status": "not_found" if self.available else "unavailable", "notes": [],
                   "candidates": [], "records": [], "sources": [], "references": [],
                   "canonical_disease": "", "profiles": []}
        if not rows:
            return values, details
        disease = values.get("disease")
        mode = values.get("inheritance")
        by_disease = self.disease_rows(rows, disease) if disease else rows
        candidates = [r for r in by_disease if not mode or r["inheritance"] in ("", mode)]
        details["candidates"] = [{k: r[k] for k in ("disease", "disease_id", "inheritance")}
                                 for r in candidates]
        if not candidates:
            details["notes"].append("Aucune fiche compatible avec la maladie et la transmission demandées.")
            return values, details
        # A negative-only entry does not establish a disease. A conflicting or
        # unresolved entry, however, cannot be silently discarded to break a tie.
        possible = candidates if disease else [r for r in candidates if r["statut_association"] != NEGATIVE]
        ids = {r["disease_id"] for r in possible}
        if len(ids) != 1:
            # Several diagnoses may still agree on inheritance. Each disease
            # must independently have evidence for that same gene-specific mode.
            modes = {r["inheritance"] for r in possible if r["inheritance"]}
            supported = {r["disease_id"] for r in possible if eligible(r) and r["inheritance"]}
            if (not mode and ids and len(modes) == 1 and modes <= INHERITANCES
                    and supported == ids and all(safe_identity(r) and
                    r["statut_association"] != OPPOSED for r in possible)):
                values["inheritance"] = details["applied"]["inheritance"] = next(iter(modes))
            details["status"] = "ambiguous" if ids else "review"
            details["notes"].append("Le catalogue ne permet pas de retenir une maladie unique.")
            return values, details
        selected_id = next(iter(ids))
        all_modes = [r for r in by_disease if r["disease_id"] == selected_id]
        rows = [r for r in candidates if r["disease_id"] == selected_id]
        self.describe(rows, details)
        if all(safe_identity(r) for r in rows):
            details["canonical_disease"] = selected_id
            aliases = set(self.aliases_by_id.get(selected_id, ())) | {selected_id}
            for row in rows:
                label = row["disease"]
                if label and {r["disease_id"] for r in self.disease_rows(self.lookup(gene), label)} == {selected_id}:
                    aliases.add(label)
            details["disease_aliases"] = sorted(aliases)
        if not details["canonical_disease"] or any(
                r["statut_association"] in {OPPOSED, NEGATIVE} for r in rows):
            details["status"] = "review"
            details["notes"].append("Identité ou validité de l’association à revoir avant de préremplir.")
            return values, details
        # An expert specification can identify its own mode when the caller
        # supplied the disease. Its scope is not a gene-validity assessment.
        scoped_rows = [r for r in rows if eligible(r) or
                       (disease and r["statut_association"] == VCEP and safe_identity(r))]
        if not scoped_rows:
            details["status"] = "review"
            details["notes"].append("Aucune évaluation positive du lien gène–maladie dans ce contexte.")
            return values, details

        def fill(field, value):
            if value and not values.get(field):
                values[field] = value
                details["applied"][field] = value

        if mode and not disease and not any(
                eligible(r) and r["inheritance"] == mode for r in rows):
            details["status"] = "review"
            details["canonical_disease"] = ""
            details.pop("disease_aliases", None)
            details["notes"].append("Aucune fiche évaluée ne confirme ce mode pour le couple gène–maladie.")
            return values, details
        fill("disease", selected_id)
        modes = {r["inheritance"] for r in rows if r["inheritance"]}
        if not mode and len(modes) == 1:
            candidate_mode = next(iter(modes))
            if candidate_mode in INHERITANCES and any(
                    r["inheritance"] == candidate_mode for r in scoped_rows):
                fill("inheritance", candidate_mode)
        mode = values.get("inheritance")
        matched = next((r for r in rows if mode and r["inheritance"] == mode), None)
        if not matched:
            details["status"] = "ambiguous" if len(modes) > 1 else "review"
            details["notes"].append("La transmission du couple gène–maladie reste à préciser.")
            return values, details
        details["profiles"] = sorted(parts(matched["profils_vcep"]))
        details["status"] = "matched"
        if not eligible(matched):
            return values, details
        grade = valid_grade(matched)
        fill("gene_disease_validity", grade)
        segregation = values.get("segregation_evidence")
        if (grade == values.get("gene_disease_validity") == "definitive"
                and isinstance(segregation, dict) and "definitive_gene_disease" not in segregation):
            values["segregation_evidence"] = dict(segregation, definitive_gene_disease=True)
            details["applied"]["segregation_evidence.definitive_gene_disease"] = True
        if values.get("gene_disease_validity") not in {"moderate", "strong", "definitive"}:
            if matched["mecanismes_rapportes"]:
                details["notes"].append("Validité du lien insuffisante pour appliquer le mécanisme du catalogue.")
            return values, details
        unscoped = next((r for r in rows if not r["inheritance"]), None)
        mode_count = len({r["inheritance"] for r in all_modes if r["inheritance"]})
        suggestion, mechanism, reason = resolve_mechanism(matched, unscoped, mode_count, values)
        fill("mechanism", mechanism)
        if suggestion and not mechanism:
            details["suggested"]["mechanism"] = suggestion
        if reason:
            details["notes"].append(reason)
        return values, details


@lru_cache(maxsize=1)
def get_gene_catalog():
    return GeneCatalog()
