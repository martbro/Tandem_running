"""Reproject same-residue comparators and flag public assertions for review."""

import re

from .exome_specific import native
from .gene_catalog import disease_token
from .model import Variant
from .rule_comparison import comparable, protein, variant_id
from .rule_prediction import splice_effect_predicted
from .rule_results import number

PANELS = {"IDUA", "BMPR2", "GUCY2D", "OTC"}


def project(store, key, gene, tx):
    try:
        rows = store.lookup(Variant.parse(key))
    except ValueError:
        return
    matches = [
        r for r in rows if r.get("gene") == gene and r.get("transcript") == tx
        and r.get("consequence") == "missense_variant"
    ]
    if len(matches) == 1:
        return protein(matches[0])


def safe(ann):
    return (
        ann.get("consequence") == "missense_variant"
        and "splice" not in str(ann.get("all_consequences", ""))
        and not splice_effect_predicted(ann)
        and not (ann.get("lof") or {}).get("rna_confirmed")
        and not ann.get("projection_conflict") and protein(ann)
    )


def public_candidates(db, store, report, known):
    ann = report.get("annotation") or {}
    ctx = report["context"]
    ref = safe(ann)
    if not ref or not ctx.get("inheritance") or not report["reference_checked"]:
        return []
    gene, tx = ctx.get("gene"), ctx.get("transcript")
    key = report["variant"]["key"]
    sql = """SELECT allele,variation_id,phenotypes FROM clinical
             WHERE tx=? AND pos=? AND gene=? AND significance='P'
             AND allele<>? ORDER BY allele"""
    matches = db.execute(sql, (tx, ref[1], gene, key)).fetchall()
    if not matches or not native(store, key, ann):
        return []
    card = report.get("gene_catalog") or {}
    disease = card.get("canonical_disease") or ctx["disease"]
    seen = {r["allele"] for r in known}
    return list(leads(store, matches, seen, gene, tx, disease, ref))


def leads(store, rows, seen, gene, tx, disease, ref):
    for allele, uid, phenotypes in rows:
        identifiers = re.findall(r"MONDO:\d{7}\b", phenotypes or "")
        if disease_token(disease) not in set(map(disease_token, identifiers)):
            continue
        if allele in seen:
            continue
        other = project(store, allele, gene, tx)
        if not other or other[:2] != ref[:2]:
            continue
        yield dict(
            code="PS1" if ref == other else "PM5", allele=allele,
            classification="ClinVar P/LP", disease=disease,
            url=f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
            id=str(uid), review_only=True,
            check="Vérifier classe, transmission, épissage et indépendance.",
        )


def compatible(spec, ann, comp, code):
    if spec["gene"] in {"GUCY2D", "OTC"}:
        if comp.get("specification") != spec["key"]:
            return False
    if spec["gene"] == "GUCY2D" and code == "PM5":
        for row in (ann, comp):
            score = number(row.get("spliceai"), 0, 1)
            if score is None or score >= 0.1:
                return False
            if row.get("spliceai_applicable") is False:
                return False
            if row.get("spliceai_complete") is False:
                return False
    return True


def verified(store, spec, ctx, ann):
    target = protein(ann)
    for comp in ann["comparators"]:
        if not comparable(ann, comp, ctx) or splice_effect_predicted(comp):
            continue
        if comp.get("inheritance") != spec["inheritance"]:
            continue
        key = variant_id(comp)
        if key == ann["key"] or comp.get("projection_conflict"):
            continue
        other = project(store, key, spec["gene"], spec["transcript"])
        if not other or other != protein(comp) or other[:2] != target[:2]:
            continue
        code = "PS1" if target == other else "PM5"
        if compatible(spec, ann, comp, code):
            yield code, comp, other


def compare(spec, store, report, ann, rows, allowed):
    if not spec or spec["gene"] not in PANELS or not safe(ann):
        return
    if variant_id(ann) != report["variant"]["key"]:
        return
    if not isinstance(ann.get("comparators"), list):
        return
    if ann.get("protein_splice_impact_excluded") is not True:
        return
    if any(rows[c]["status"] == "applied" for c in ("PS1", "PM5", "PVS1")):
        return
    if not native(store, report["variant"]["key"], ann):
        return
    candidates = verified(store, spec, report["context"], ann)
    for code, comp, other in sorted(candidates, key=preference):
        if rows[code]["status"] != "not_evaluable":
            continue
        if code == "PM5" and rows["PM1"]["status"] == "applied":
            continue
        strong = comp["classification"].upper() == "P"
        level = strength(code, strong)
        if allowed(code, level):
            record(rows[code], spec, comp, other, level)
            return


def preference(item):
    code, comp, _ = item
    lp = comp["classification"].upper() != "P"
    return code != "PS1", lp, variant_id(comp)


def strength(code, strong):
    if code == "PS1":
        return "strong" if strong else "moderate"
    return "moderate" if strong else "supporting"


def record(row, spec, comp, other, level):
    ref, pos, alt = other
    key = variant_id(comp)
    row.update(
        status="applied", origin="precomputed", strength=level,
        source=f"{spec['source']} | {comp['source']}",
        evidence_ids=[f"comparator:{key}"],
        reason=(
            f"{spec['key']} · {key} {ref}{pos}{alt} · "
            f"{comp['classification'].upper()} · {spec['transcript']}."
        ),
    )
