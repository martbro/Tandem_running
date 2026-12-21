"""Reconstruct transcript outcomes and label conditional review suggestions."""

from itertools import accumulate
from types import SimpleNamespace

from .ann_mane import _intronic_effect, _intronic_sites, _orient
from .rule_lof import donor_loss, splice_change
from .transcript_geometry import (
    STOPS, geometry, nmd_geometry, nmd_note, tx_offset,
)

CANONICAL = {"splice_donor_variant", "splice_acceptor_variant"}
LOSS = CANONICAL | {"stop_gained", "frameshift_variant", "start_lost"}


def edited_transcript(model, ref, allele):
    strand = model["strand"]
    reverse = strand == "-"
    exons = sorted(model["exon"], reverse=reverse)
    sizes = [b - a + 1 for a, b in exons]
    seq = "".join(ref.sequence(allele.chrom, a, b) for a, b in sorted(exons))
    first = allele.pos
    last = first + len(allele.ref) - 1
    pos = tx_offset(exons, strand, last if reverse else first)
    cds = model["CDS"][0][1 if reverse else 0]
    start = tx_offset(exons, strand, cds)
    exon = next(i for i, (a, b) in enumerate(exons) if a <= first <= last <= b)
    sizes[exon] += len(allele.alt) - len(allele.ref)
    alt = allele.alt
    if reverse:
        seq = _orient(seq[::-1], model)
        alt = _orient(alt[::-1], model)
    mutated = seq[:pos] + alt + seq[pos + len(allele.ref) :]
    return start, mutated, list(accumulate(sizes)), exon + 1


def stop_location(seq, start):
    for i in range(start, len(seq) - 2, 3):
        codon = seq[i : i + 3]
        if set(codon) - set("ACGT"):
            return None
        if codon in STOPS:
            return i
    return None


def truncation(model, ref, allele, term):
    start, seq, ends, exon = edited_transcript(model, ref, allele)
    size = sum(b - a + 1 for a, b, _ in model["CDS"])
    length = size // 3 - 1
    meta = {
        "exon_number": exon,
        "exon_count": len(ends),
        "strand": model["strand"],
        "transcript": model["transcript"],
        "terms": [term],
        "protein_length": length,
    }
    if seq[start : start + 3] != "ATG" or length <= 0:
        meta["start_uncertain"] = True
        return meta
    stop = stop_location(seq, start)
    if stop is None:
        meta["stop_unresolved"] = True
        return meta
    return annotate_stop(meta, stop, start, ends, length)


def annotate_stop(meta, stop, start, ends, length):
    aa = (stop - start) // 3
    meta.update(
        cds_stop_start=stop - start + 1,
        stop_residue=aa + 1,
        last_junction_distance=ends[-2] - stop if len(ends) > 1 else None,
    )
    if aa < length:
        fields = nmd_geometry(ends, stop, start)
        fields["protein_fraction_lost"] = 1 - aa / length
        meta["computed_lof"] = fields
        meta["nmd_note"] = nmd_note(ends, stop, start, fields)
    return meta


def changed_span(a):
    ref, alt, pos = a.ref, a.alt, a.pos
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return pos, pos + len(ref) - 1


def between_bases(model, left, right):
    sites = list(_intronic_sites(model, left))
    for term, offset, anchor in sites:
        if abs(offset) > 2:
            continue
        for other, value, end in _intronic_sites(model, right):
            if (other, end) == (term, anchor) and abs(value) <= 2:
                return True
    return False


def junction(model, ref, a):
    first, last = changed_span(a)
    if last < first:
        if not between_bases(model, last, first):
            return None
        last = first
    for pos in range(first, last + 1):
        sites = list(_intronic_sites(model, pos))
        if not any(abs(offset) <= 2 for _, offset, _ in sites):
            continue
        v = SimpleNamespace(pos=pos, ref="N", alt="N")
        effect = _intronic_effect(model, v, sites)
        effect.pop("hgvsc", None)
        meta = geometry(model, ref, v, effect)
        meta["junction_overlap"] = True
        return dict(effect, transcript_geometry=meta)
    return None


def projection(model, ref, a, edit, consequence):
    if not edit:
        return junction(model, ref, a)
    term = consequence(*edit)
    result = {"consequence": term}
    if term in {"frameshift_variant", "stop_gained"}:
        result["transcript_geometry"] = truncation(model, ref, a, term)
    return result


def excluded(context, ann):
    lof = ann.get("lof") or {}
    mechanism = str(context.get("mechanism", "")).upper()
    if mechanism in {"GOF", "GAIN_OF_FUNCTION", "DOMINANT_NEGATIVE", "DN"}:
        return "Mécanisme hors perte de fonction."
    if lof.get("rescue_possible") or lof.get("transcript_relevant") is False:
        return "Sauvetage possible ou transcrit non pertinent."
    change = splice_change(lof, ann)
    if change == "+2C>T":
        return "Donneur +2C>T, perte du site non établie."
    dl = donor_loss(lof, ann)
    if change == "+2T>C" and not lof.get("rna_confirmed") and (dl or 0) < 0.8:
        return "Donneur GC résiduel possible, perte du donneur à vérifier."
    return ""


def scenario(ann, terms):
    meta = ann.get("transcript_geometry") or {}
    if not terms.intersection(meta.get("terms", [])):
        return {}, "Projection de l’effet à compléter."
    if terms & CANONICAL:
        skip = meta.get("exon_skip_prediction", {})
        label = "Saut d’exon hypothétique"
        if "splice_out_of_frame" in skip:
            label += (
                " hors cadre" if skip["splice_out_of_frame"] else " en phase"
            )
        return skip, label + ". Vérifier sites cryptiques et ARN."
    return meta.get("computed_lof", {}), "Projection MANE."


def review(context, ann, terms):
    blocked = excluded(context, ann)
    if blocked:
        return 0, blocked
    fields, why = scenario(ann, terms)
    return strength_hint(context, terms, fields, why)


def strength_hint(context, terms, fields, why):
    validity = context.get("gene_disease_validity")
    known = context.get("mechanism") == "LOF" and validity in {
        "moderate",
        "strong",
        "definitive",
    }
    if fields.get("predicted_nmd") is True:
        if known:
            return (
                3,
                why
                + " NMD prédit. Vérifier transcrit et sauvetage avant PVS1.",
            )
        return 1, why + " NMD prédit, mécanisme ou association à confirmer."
    if fields.get("predicted_nmd") is False:
        return 1, why + " Échappement au NMD. Vérifier les domaines perdus."
    if fields.get("nmd_region") == "5prime_escape" or "start_lost" in terms:
        return 1, why + " Vérifier les initiateurs et transcrits alternatifs."
    if fields.get("splice_out_of_frame") is False:
        return 1, why + " Examiner le rôle fonctionnel de l’exon."
    return (2 if known else 1), why + " Dégradation de l’ARN indéterminée."
