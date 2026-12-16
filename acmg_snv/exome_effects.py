"""Conservative MANE projections for short sequence alleles."""

from .ann_mane import _CODE, _coding_index, _intronic_sites, _orient
from .ann_vcf import parse_vcf_annotation
from .criteria import fill_records
from .engine import clinical_scopes
from .exome_lof import projection
from .exome_population import annotation as population_fields
from .exome_splice import apply as apply_splice
from .gene_catalog import get_gene_catalog
from .model import Variant


def coding_edit(model, ref, allele):
    p = allele.pos
    last = p + len(allele.ref) - 1
    if not any(a <= p and last <= b for a, b, _ in model["CDS"]):
        return None
    if not model["complete_cds"]:
        return None
    sequence = "".join(
        ref.sequence(allele.chrom, a, b) for a, b, _ in sorted(model["CDS"])
    )
    alt = allele.alt
    if model["strand"] == "-":
        sequence = _orient(sequence[::-1], model)
        alt = _orient(alt[::-1], model)
        p = last
    offset = _coding_index(model, p)
    old = sequence[offset : offset + len(allele.ref)]
    if len(alt) != len(old) and any(
        p0 in (allele.pos, last) for a, b, _ in model["CDS"] for p0 in (a, b)
    ):
        return None
    return sequence, sequence[:offset] + alt + sequence[offset + len(old) :]


def consequence(before, after):
    if len(before) != len(after):
        if (len(before) - len(after)) % 3:
            return "frameshift_variant"
        if len(before) > len(after):
            return "inframe_deletion"
        return "inframe_insertion"
    aa = lambda s: "".join(
        _CODE.get(s[i : i + 3], "?") for i in range(0, len(s), 3)
    )
    old, new = aa(before), aa(after)
    if old == new:
        return "synonymous_variant"
    if old[0] == "M" and new[0] != "M":
        return "start_lost"
    if "*" in new[:-1] and "*" not in old[:-1]:
        return "stop_gained"
    if old.endswith("*") and not new.endswith("*"):
        return "stop_lost"
    return "missense_variant"


def project(engine, allele):
    store = engine.panel_mane or engine.mane
    ref = store.reference
    if not ref:
        return []
    last = allele.pos + len(allele.ref) - 1
    if engine.panel:
        interval = engine.panel.interval(allele.chrom, allele.pos)
        if not interval or interval[1] < last:
            return []
    if ref.sequence(allele.chrom, allele.pos, last) != allele.ref:
        raise ValueError("Allèle REF discordant avec GRCh38.")
    return project_models(store, ref, allele)


def project_models(store, ref, allele):
    rows = []
    for model in store._records(allele):
        edit = coding_edit(model, ref, allele)
        effect = projection(model, ref, allele, edit, consequence)
        if effect:
            rows.append(
                dict(
                    effect,
                    gene=model["gene"],
                    transcript=model["transcript"],
                    source="MANE GRCh38",
                )
            )
    return rows


def extended_report(engine, ann, ctx):
    records = fill_records({})
    if "inframe" in ann.get("consequence", ""):
        records["BP3"].update(
            status="not_evaluable",
            reason="Vérifier répétition et fonction de la région.",
        )
    context, card = get_gene_catalog().prefill(ctx, ann.get("gene"))
    context["transcript"] = ann.get("transcript")
    return {
        "annotation": ann,
        "context": context,
        "gene_catalog": card,
        "status": "screening_only",
        "criteria": list(records.values()),
        "score": None,
        "classification": None,
        "alerts": [
            "Projection exploratoire, validation de la conséquence requise."
        ],
    }


def merge_effects(rows, native):
    valid = [r for r in rows if r.get("gene") and r.get("consequence")]
    for model in native:
        matches = [
            row
            for row in valid
            if row["gene"] == model["gene"]
            and row.get("transcript") == model["transcript"]
        ]
        if not matches:
            valid.append(model)
        for row in matches:
            if model["consequence"] in row["consequence"].split("&"):
                row.update({k: v for k, v in model.items() if k not in row})
            else:
                row["projection_conflict"] = True
    return valid


def extended(engine, allele, line, csq):
    rows = parse_vcf_annotation(allele, line, csq) if csq else []
    native = project(engine, allele)
    for ann in merge_effects(rows, native):
        ctx = {"gene": ann.get("gene"), "inheritance": ""}
        # Enumerate associations even for consequences outside the SNV engine.
        scopes = clinical_scopes([ann], engine.evidence, include_all=True)
        for scope in scopes or [ctx]:
            r = extended_report(engine, ann, ctx | scope)
            if ann.get("projection_conflict"):
                r["alerts"].append("Désaccord MANE et VEP, vérifier l’effet.")
            r["reference_checked"] = bool(native)
            yield r


def intronic(engine, allele):
    store = engine.panel_mane or engine.mane
    if store.connection is None:
        return
    for model in store._records(allele):
        sites = list(_intronic_sites(model, allele.pos))
        if not sites:
            continue
        _, offset, _ = min(sites, key=lambda x: abs(x[1]))
        ann = {
            "transcript": model["transcript"],
            "gene": model["gene"],
            "consequence": "intron_variant",
            "splice_offset": offset,
            "source": "Géométrie MANE, séquence intronique non vérifiée",
        }
        ctx = {"gene": model["gene"], "inheritance": ""}
        r = extended_report(engine, ann, ctx)
        r["alerts"] = [
            f"Jonction la plus proche à {abs(offset)} bases.",
            "Allèle REF à vérifier avec le FASTA complet.",
        ]
        yield r


def reports(
    engine, allele, line, csq, site=None, splice=None, hide=False, alpha=None
):
    if allele.kind == "SNV":
        v = Variant(allele.chrom, allele.pos, allele.ref, allele.alt)
        ann = parse_vcf_annotation(v, line, csq) if csq else []
        report = engine.classify(
            v, {}, ann or None,
            local_population={} if hide else population_fields(site),
            local_splice=splice,
            local_site=site,
            local_alpha=alpha,
        )
        if not report.get("annotation") and not report.get("disease_reports"):
            geometry = list(intronic(engine, allele))
            if geometry:
                for r in geometry:
                    apply_splice(r["annotation"], splice or {})
                    yield r
                return
        yield from report.get("disease_reports", [report])
    elif allele.kind != "other":
        for r in extended(engine, allele, line, csq):
            apply_splice(r["annotation"], splice or {})
            yield r
