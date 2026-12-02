"""Indexed local clinical evidence. All scoring records have a dated, exact scope."""

import csv
import json
import re
import sqlite3
from collections import defaultdict

from .annotations import load_json, new_db, readonly_db, text_input
from .gene_catalog import disease_token
from .model import INHERITANCES, Variant
from .rule_comparison import protein

CARD_LOF = {
    "transcript_relevant",
    "rescue_possible",
    "alternative_functional_transcript",
    "alternative_start_before_critical",
    "pathogenic_upstream",
}
OBS_LOF = CARD_LOF | {
    "critical_domain",
    "protein_fraction_lost",
    "nmd_region",
    "predicted_nmd",
    "rna_confirmed",
    "nsd_confirmed",
    "leaky_splicing",
    "splice_cautions_reviewed",
    "splice_out_of_frame",
    "spliceai_donor_loss",
    "stop_before_polya",
    "truncation_causes_gof",
    "truncation_gof_established",
}
POLICY = {
    "ba1_threshold",
    "bs1_threshold",
    "population_threshold_source",
    "ba1_exception",
    "pm2_rare_compatible",
    "high_penetrance",
    "missense_predictor",
}
FAMILY = {"denovo", "denovo_unrelated", "phase", "phase_unrelated", "segregation_evidence"}
REVIEW_CODES = {"PS4", "PM1", "PP2", "BS2", "BS3", "BS4", "BP1", "BP2", "BP7"}
COMMON = {
    "kind",
    "gene",
    "transcript",
    "disease",
    "inheritance",
    "source",
    "version",
    "evidence_id",
    "reviewed",
    "assembly",
    "mechanism",
    "framework",
}
EXTRA = {
    "card": {"exon", "consequence", "lof", "policy", "critical_residues", "polya_site_validated"},
    "observation": {
        "variant", "pmid", "consequence",
        "lof",
        "splice_event",
        "family",
        "functional_ps3",
        "evaluation",
        "protein_splice_impact_excluded",
    },
    "comparator": {
        "variant",
        "hgvsp",
        "classification",
        "independently_curated",
        "protein_splice_impact_excluded",
        "comparator_score",
        "comparison_method",
        "mechanism_concordant",
    },
}


def nonempty(row, field):
    return isinstance(row.get(field), str) and bool(row[field].strip())


def index_key(row):
    kind = row.get("kind")
    if kind not in EXTRA or row.keys() - COMMON - EXTRA[kind]:
        raise ValueError("Type de fiche ou champ inconnu.")
    required = ("gene", "transcript", "disease", "source", "version", "evidence_id")
    if not all(nonempty(row, k) for k in required) or not re.fullmatch(
        r"[\w]+\.[1-9]\d*", row["transcript"]
    ):
        raise ValueError("Source, version, preuve et périmètre avec transcrit versionné requis.")
    if (
        row.get("assembly") != "GRCh38"
        or row.get("reviewed") is not True
        or row.get("inheritance") not in INHERITANCES
        or row.get("framework") != "ACGS 2026"
    ):
        raise ValueError("GRCh38, transmission, revue et référentiel ACGS 2026 requis.")
    for key, allowed in (
        ("lof", CARD_LOF if kind == "card" else OBS_LOF),
        ("policy", POLICY),
        ("family", FAMILY),
    ):
        value = row.get(key, {})
        if not isinstance(value, dict) or value.keys() - allowed:
            raise ValueError(f"Champs non autorisés dans {key}.")
    for k, v in row.get("lof", {}).items():
        if k in {"protein_fraction_lost", "spliceai_donor_loss"}:
            valid = type(v) in {int, float} and 0 <= v <= 1
        elif k == "nmd_region":
            valid = v in ("standard", "5prime_escape", "3prime_escape")
        else:
            valid = type(v) is bool
        if not valid:
            raise ValueError(f"Valeur invalide pour lof.{k}.")
    if row.get("splice_event") not in (None, "exon_skip"):
        raise ValueError("Événement d’épissage non pris en charge.")
    exon = row.get("exon", 1)
    if type(exon) is not int or exon < 1:
        raise ValueError("Numéro d’exon positif requis.")
    residues = row.get("critical_residues", [])
    if not isinstance(residues, list) or not all(type(n) is int and n > 0 for n in residues):
        raise ValueError("Résidus critiques invalides.")
    family = row.get("family", {})
    for k in ("denovo", "phase"):
        if k in family and (
            not isinstance(family[k], list)
            or not all(
                isinstance(c, dict) and nonempty(c, "case_id") and nonempty(c, "family_id")
                for c in family[k]
            )
        ):
            raise ValueError("Chaque cas familial exige case_id et family_id stables.")
    assay = row.get("functional_ps3")
    if assay is not None and (
        not isinstance(assay, dict)
        or assay.get("validated") is not True
        or not nonempty(row, "mechanism")
    ):
        raise ValueError("Essai protéique validé et mécanisme requis.")
    if "pmid" in row and not re.fullmatch(r"[1-9][0-9]{0,8}", str(row["pmid"])):
        raise ValueError("PMID invalide.")
    if "evaluation" in row:
        e = row["evaluation"]
        if (
            not isinstance(e, dict)
            or e.get("code") not in REVIEW_CODES
            or not nonempty(e, "reason")
            or not nonempty(e, "specification")
            or not nonempty(e, "strength")
            or (not nonempty(row, "mechanism") and not (e.get("code") == "PS4" and row.get("pmid")))
        ):
            raise ValueError("Évaluation experte incomplète.")
    if kind == "card":
        return ""
    row["variant"] = Variant.parse(row["variant"]).key
    if kind == "comparator":
        aa = protein(row)
        if not aa or row.get("classification") not in {"P", "LP"}:
            raise ValueError("Substitution protéique et classification P/LP requises.")
        return str(aa[1])
    return row["variant"]


def build_evidence(path, output):
    with new_db(output) as db, text_input(path) as src:
        load_evidence(db, src)


def load_evidence(db, src):
    db.execute(
        "CREATE TABLE evidence(gene,tx,kind,locus,id,disease,mode,payload,"
        "PRIMARY KEY(gene,tx,kind,locus,id,disease,mode)) WITHOUT ROWID"
    )
    for line_num, line in enumerate(src, 1):
        if not line.strip():
            continue
        try:
            row = load_json(line)
            locus = index_key(row)
            db.execute(
                "INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?)",
                (
                    row["gene"].upper(),
                    row["transcript"],
                    row["kind"],
                    locus,
                    row["evidence_id"],
                    row["disease"],
                    row["inheritance"],
                    json.dumps(row),
                ),
            )
        except (ValueError, KeyError, TypeError, AttributeError) as exc:
            raise ValueError(f"Fiche ligne {line_num} : {exc}") from exc


class Evidence:
    def __init__(self, path=None):
        self.db = readonly_db(path) if path else None

    @classmethod
    def from_jsonl(cls, path):
        store = cls()
        store.db = sqlite3.connect(":memory:", check_same_thread=False)
        with store.db, text_input(path) as src:
            load_evidence(store.db, src)
        return store

    def close(self):
        if self.db:
            self.db.close()

    def card_scopes(self, annotation):
        if not self.db:
            return []
        rows = self.db.execute(
            "SELECT disease,mode,payload FROM evidence "
            "WHERE gene=? AND tx=? AND kind='card' AND locus=''",
            (annotation.get("gene"), annotation.get("transcript")),
        )
        scopes = []
        for disease, mode, payload in rows:
            card = json.loads(payload)
            if "exon" in card and card["exon"] != annotation.get("transcript_geometry", {}).get(
                "exon_number"
            ):
                continue
            if card.get("consequence") and card["consequence"] not in annotation.get(
                "consequence", ""
            ).split("&"):
                continue
            scopes.append((disease, mode))
        return scopes

    def records(self, annotation, context, aliases):
        if not self.db or not context.get("disease"):
            return []
        known = {disease_token(x) for x in [context["disease"], *aliases]}
        aa = protein(annotation)
        keys = [("card", ""), ("observation", annotation["key"])]
        if aa:
            keys.append(("comparator", str(aa[1])))
        found = []
        for kind, locus in keys:
            for disease, mode, payload in self.db.execute(
                "SELECT disease,mode,payload FROM evidence WHERE gene=? AND tx=? AND kind=? AND locus=?",
                (context["gene"], context["transcript"], kind, locus),
            ):
                if disease_token(disease) not in known or mode != context["inheritance"]:
                    continue
                row = json.loads(payload)
                if row.get("mechanism") and row["mechanism"] != context.get("mechanism"):
                    continue
                if row.get("consequence") and row["consequence"] != annotation.get("consequence"):
                    continue
                if "exon" in row and row["exon"] != annotation.get("transcript_geometry", {}).get(
                    "exon_number"
                ):
                    continue
                found.append(row)
        return found


def unique_fields(collected, target, notes):
    applied = []
    for field, claims in collected.items():
        first = claims[0][0]
        if any(value != first for value, _ in claims):
            notes.append(f"{field} : sources locales discordantes, champ à revoir.")
        elif field not in target:
            target[field] = first
            applied.extend(r for _, r in claims)
    return applied


def enrich(report, annotation, records):
    ctx = report["context"]
    notes = report["alerts"]
    geometry = annotation.get("transcript_geometry", {})
    if geometry.get("transcript") != ctx.get("transcript") or annotation.get(
        "consequence"
    ) not in geometry.get("terms", []):
        geometry = {}
    computed = dict(geometry.get("computed_lof", {}))
    lof = dict(annotation.get("lof") or {})
    undocumented = any(k in lof for k in ("transcript_relevant", "rescue_possible")) and not (
        lof.get("source") and lof.get("evidence_id")
    )
    fields, context, extras = defaultdict(list), defaultdict(list), defaultdict(list)
    decisions = []
    for r in records:
        source = f"{r['source']} ({r['version']})"
        if r["kind"] == "comparator":
            comparator = dict(r, variant_id=r["variant"], source=source, disease=ctx["disease"])
            if r.get("comparison_method") == "revel":
                comparator["target_score"] = annotation.get("revel")
            annotation["comparators"] = [*annotation.get("comparators", []), comparator]
            continue
        for key, value in r.get("lof", {}).items():
            fields[key].append((value, r))
        if (
            r.get("splice_event") == "exon_skip"
            and r.get("lof", {}).get("splice_cautions_reviewed") is True
        ):
            for key, value in geometry.get("exon_skip_prediction", {}).items():
                fields[key].append((value, r))
        if r.get("polya_site_validated") is True and geometry.get("no_stop_in_annotated_utr"):
            fields["stop_before_polya"].append((False, r))
        first = geometry.get("first_lost_residue")
        if first and any(
            first <= pos <= geometry["protein_length"] for pos in r.get("critical_residues", [])
        ):
            fields["critical_domain"].append((True, r))
        for key, value in (r.get("policy", {}) | r.get("family", {})).items():
            context[key].append((value, r))
        if "protein_splice_impact_excluded" in r:
            extras["protein_splice_impact_excluded"].append(
                (r["protein_splice_impact_excluded"], r)
            )
        if r.get("functional_ps3"):
            assay = r["functional_ps3"] | {
                "source": source,
                "evidence_id": r["evidence_id"],
                "gene": ctx["gene"],
                "disease": ctx["disease"],
                "mechanism": r["mechanism"],
            }
            extras["functional_ps3"].append((assay, r))
        if "evaluation" in r:
            decisions.append(r)
    used = unique_fields(fields, lof, notes)
    for k, v in computed.items():
        if k not in fields:
            lof.setdefault(k, v)
    if used or computed:
        sources = sorted({f"{r['source']} ({r['version']})" for r in used})
        ids = sorted({r["evidence_id"] for r in used})
        if computed:
            sources.append("MANE + FASTA " + str(annotation.get("version", "")))
            ids.append(f"geometry:{annotation['key']}:{ctx['transcript']}")
        if not undocumented:
            lof.setdefault("source", " | ".join(sources))
            lof.setdefault("evidence_id", ids[0])
            lof["supporting_evidence_ids"] = list(dict.fromkeys([lof["evidence_id"], *ids]))
        else:
            notes.append("La pertinence du transcrit ou le sauvetage saisi exige sa propre source.")
        annotation["lof"] = lof
    for key, independence in (("denovo", "denovo_unrelated"), ("phase", "phase_unrelated")):
        claims = context.pop(key, [])
        if not claims or key in ctx:
            continue
        seen = {}
        conflict = False
        for cases, record in claims:
            for case in cases:
                identity = (case["family_id"], case["case_id"])
                if identity in seen and seen[identity] != case:
                    conflict = True
                seen[identity] = case
        if conflict:
            notes.append(f"{key} : observations contradictoires pour un même cas.")
        else:
            ctx[key] = list(seen.values())
        if len(claims) > 1:
            # Independence within each submitted study does not establish it across studies.
            context.pop(independence, None)
    if "segregation_evidence" in context and "segregation_evidence" not in ctx:
        for i, (segregation, record) in enumerate(context["segregation_evidence"]):
            if (
                isinstance(segregation, dict)
                and "definitive_gene_disease" not in segregation
                and report["gene_catalog"]["applied"].get("gene_disease_validity") == "definitive"
            ):
                context["segregation_evidence"][i] = (
                    dict(segregation, definitive_gene_disease=True),
                    record,
                )
    unique_fields(context, ctx, notes)
    unique_fields(extras, annotation, notes)
    return decisions


def build_clinvar(path, output):
    """Import the NCBI variant_summary file as leads, without inferring independence."""
    with new_db(output) as db, text_input(path) as src:
        reader = csv.DictReader(src, delimiter="\t")
        required = {
            "Assembly",
            "Chromosome",
            "PositionVCF",
            "ReferenceAlleleVCF",
            "AlternateAlleleVCF",
            "Name",
            "GeneSymbol",
            "ClinicalSignificance",
            "ReviewStatus",
            "VariationID",
            "PhenotypeIDS",
            "LastEvaluated",
        }
        if not required <= set(reader.fieldnames or ()):
            raise ValueError("En-tête variant_summary ClinVar incomplet.")
        db.execute("CREATE TABLE clinvar(allele,gene,tx,residue,payload)")
        for r in reader:
            if r["Assembly"] != "GRCh38":
                continue
            try:
                v = Variant(
                    r["Chromosome"],
                    int(r["PositionVCF"]),
                    r["ReferenceAlleleVCF"],
                    r["AlternateAlleleVCF"],
                )
            except ValueError:
                continue
            tx = re.match(r"(NM_\d+\.\d+)", r["Name"])
            aa = re.search(r"\(p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})\)", r["Name"])
            entry = {
                k: r[k]
                for k in (
                    "VariationID",
                    "Name",
                    "ClinicalSignificance",
                    "ReviewStatus",
                    "PhenotypeIDS",
                    "LastEvaluated",
                )
            }
            entry["variant"] = v.key
            db.execute(
                "INSERT INTO clinvar VALUES (?,?,?,?,?)",
                (
                    v.key,
                    r["GeneSymbol"],
                    tx[1] if tx else "",
                    int(aa[2]) if aa else None,
                    json.dumps(entry),
                ),
            )
        db.execute("CREATE INDEX variant_lookup ON clinvar(allele)")
        db.execute("CREATE INDEX residue_lookup ON clinvar(gene,tx,residue)")


def clinvar_records(db, annotation):
    if not db:
        return []
    aa = protein(annotation)
    args = (
        annotation["key"],
        annotation.get("gene"),
        annotation.get("transcript"),
        aa[1] if aa else None,
    )
    return [
        json.loads(row[0])
        for row in db.execute(
            "SELECT DISTINCT payload FROM clinvar WHERE allele=? OR (gene=? AND tx=? AND residue=?)",
            args,
        )
    ]
