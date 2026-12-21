"""Selected ClinGen coding rules gated by a native GRCh38 MANE projection."""

import re

from .model import Variant
from .panel_loss import INITIATION, caution, coding_limit, splice_defect
from .rule_comparison import protein
from .rule_prediction import splice_effect_predicted
from .rule_results import number

SITES = {
    "PAH": (
        "Y138 R158 V245 Y268 T278 P279 G289 A300 D315 F331 A345 G346 S349 "
        "Y377 H285 H290 E330"
    ),
    "GUCY2D": (
        "F883 D885 T890 L905 E925 I927 D929 M932 R976 R995 C997 L998 F999 "
        "G1000 V1003 N1004 R1008 E1010"
    ),
    "IDUA": "E182 E299 R89 H91 N181 H262 K264 D301 G305 W306 D349 R363 N372",
    "OTC": (
        "S90 T91 R92 T93 H117 R141 H168 Q171 L304 R330 L163 N198 N199 D263 "
        "S267 M268 H302 C303 R277 P305 G269"
    ),
}
PAH = ((46, 48), (63, 69), (246, 266), (280, 283), (322, 326), (377, 379))
STOPS = {
    "GUCY2D": [(1068, "very_strong"), (1103, "strong")],
    "CTLA4": [(182, "very_strong"), (201, "strong"), (223, "moderate")],
    "KCNQ1": [(581, "very_strong"), (620, "moderate"), (676, "supporting")],
}


def native(store, key, ann):
    if not store or ann.get("key") != key or ann.get("projection_conflict"):
        return
    fields = ("gene", "transcript", "consequence")
    try:
        records = store.lookup(Variant.parse(key))
    except ValueError:
        return
    rows = [r for r in records if all(r.get(k) == ann.get(k) for k in fields)]
    if len(rows) != 1:
        return
    row = rows[0]
    if ann.get("hgvsc") and row.get("hgvsc") != ann["hgvsc"]:
        return
    if ann.get("consequence") == "missense_variant":
        if not protein(row) or protein(row) != protein(ann):
            return
    elif ann.get("hgvsp") and ann["hgvsp"] != row.get("hgvsp"):
        return
    return row


def award(rows, allowed, spec, code, strength, why):
    if not strength or rows[code]["status"] != "not_evaluable":
        return
    if allowed(code, strength):
        rows[code].update(
            status="applied", strength=strength, origin="precomputed",
            source=spec["source"], reason=f"{spec['key']} · {why}",
            evidence_ids=[f"{code}:{spec['key']}:{spec['transcript']}"],
        )


def stop_strength(gene, codon, change, meta):
    if not codon or codon < 2:
        return
    if gene == "PAH" and change != 1285:
        return "very_strong" if change < 1285 else "strong"
    if gene == "OTC" and change >= 1033:
        return "strong"
    if gene == "IDUA":
        nmd = meta.get("computed_lof", {}).get("predicted_nmd")
        if nmd is True and meta["cds_stop_start"] <= 1778:
            return "very_strong"
        if nmd is False and meta["cds_stop_start"] > 1778:
            return "moderate"
    for end, strength in STOPS.get(gene, []):
        if codon <= end:
            return strength


def loss(spec, row):
    gene = spec["gene"]
    if row["consequence"] == "start_lost":
        return {
            **INITIATION, "PAH": "strong", "CTLA4": "moderate",
            "GUCY2D": "very_strong",
        }.get(gene), "Perte du codon initiateur sur " + spec["transcript"]
    meta = row.get("transcript_geometry", {})
    codon = meta.get("first_lost_residue")
    match = re.search(r":c\.(\d+)[ACGT]>[ACGT]$", row.get("hgvsc", ""))
    if not match or not codon or (int(match[1]) + 2) // 3 != codon:
        return None, ""
    why = f"{row['hgvsc']} · arrêt au codon {codon}. {meta.get('nmd_note', '')}"
    if "protein_length" in spec:
        if meta.get("protein_length") != spec["protein_length"] or codon < 2:
            return None, "Longueur protéique ou codon à vérifier."
        level, note = coding_limit(gene, codon, int(match[1]), meta)
        return level, why + " " + note[0].upper() + note[1:].rstrip(".") + "."
    return stop_strength(gene, codon, int(match[1]), meta), why


def regional_strength(gene, ref, pos):
    if f"{ref}{pos}" in SITES.get(gene, "").split():
        return "moderate"
    if gene == "GUCY2D" and 873 <= pos <= 951:
        return "supporting"
    if gene == "PAH" and any(a <= pos <= b for a, b in PAH):
        return "moderate"
    if gene == "KCNQ1" and 300 <= pos <= 320:
        return "moderate"


def pah_ready(ann, rows):
    score = number(ann.get("revel"), 0, 1)
    if ann.get("revel_applicable") is False:
        score = None
    if rows["PP3"].get("strength") == "strong" or (score or 0) >= 0.932:
        rows["PM1"]["reason"] = "PP3 fort incompatible avec PM1 pour PAH."
        return False
    if score is None and rows["PP3"]["status"] == "not_evaluable":
        rows["PM1"]["reason"] = (
            "Résidu PAH ciblé. Vérifier REVEL avant PM1 modéré "
            "pour exclure un PP3 fort."
        )
        return False
    return True


def regional(spec, ann, rows, allowed):
    gene = spec["gene"]
    ref, pos, alt = protein(ann)
    strength = regional_strength(gene, ref, pos)
    if not strength or rows["PM1"]["status"] != "not_evaluable":
        return
    if any(rows[c]["status"] == "applied" for c in ("PM5", "PP2", "PVS1")):
        return
    rows["PM1"]["source"] = spec["source"]
    if gene == "KCNQ1" and rows["PM2"]["status"] != "applied":
        rows["PM1"]["reason"] = "Hélice du pore. PM2 d’appui requis."
        return
    if gene == "PAH" and not pah_ready(ann, rows):
        return
    why = f"{spec['transcript']} · résidu {ref}{pos}{alt} ciblé par le panel."
    award(rows, allowed, spec, "PM1", strength, why)


def prediction(spec, row, ann):
    canonical = {"splice_donor_variant", "splice_acceptor_variant"}
    if row["consequence"] in canonical:
        if not splice_defect(spec, row, ann):
            return None, "Défaut d’épissage à confirmer selon le panel."
        return "very_strong", f"{row['hgvsc']} · site canonique RPE65."
    if splice_effect_predicted(ann) or "splice" in str(
        ann.get("all_consequences", "")
    ):
        return None, "Effet d’épissage concurrent à vérifier."
    level, why = loss(spec, row)
    if not level and row["consequence"] == "start_lost":
        return None, "Initiation alternative et sauvetage à examiner."
    return level, why


def loss_rule(spec, store, report, ann, rows, allowed):
    target = rows["PVS1"]
    if target["status"] != "not_evaluable":
        return
    if any(rows[c]["status"] == "applied" for c in ("PS3", "PP3", "PM4")):
        target["reason"] += " Indépendance avec PS3, PP3 ou PM4 à vérifier."
        return
    blocked = caution(ann, report, rows)
    if blocked:
        target["reason"] += " " + blocked
        return
    row = native(store, report["variant"]["key"], ann)
    if not row:
        target["reason"] += " Projection MANE concordante requise."
        return
    level, why = prediction(spec, row, ann)
    if not level:
        why = why or "Seuil du panel ou transcrit à vérifier."
        target.update(reason=f"{spec['key']} · {why}", source=spec["source"])
        return
    award(rows, allowed, spec, "PVS1", level, why)


def apply_specific(spec, store, report, ann, rows, allowed):
    if not spec or spec["mechanism"] != "LOF":
        return
    term = ann.get("consequence")
    if term in {"start_lost", "stop_gained", "splice_donor_variant",
                "splice_acceptor_variant"}:
        return loss_rule(spec, store, report, ann, rows, allowed)
    if term != "missense_variant" or "protein_length" in spec:
        return
    lof = ann.get("lof") or {}
    if splice_effect_predicted(ann) or lof.get("rna_confirmed"):
        return
    if "splice" in str(ann.get("all_consequences", "")):
        return
    if lof.get("rescue_possible") or lof.get("transcript_relevant") is False:
        return
    if not report.get("pm1_atlas", {}).get("position"):
        return
    if native(store, report["variant"]["key"], ann):
        return regional(spec, ann, rows, allowed)
