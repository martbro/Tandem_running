"""PVS1 transcript coordinates. Keep predictions separate from observations."""

STOPS = {"TGA", "TAA", "TAG"}


def tx_offset(exons, strand, pos):
    offset = 0
    for start, end in exons:
        if start <= pos <= end:
            return offset + (pos - start if strand == "+" else end - pos)
        offset += end - start + 1
    return None


def nmd_geometry(ends, stop, cds_start):
    """Use the zero-based coordinate of the first base of the new stop."""
    first = 0
    for number, end in enumerate(ends, 1):
        if stop < end:
            break
        first = end
    else:
        return {}
    # Do not decide a boundary-straddling codon or an uncertain 5' window.
    if stop + 2 >= end:
        return {}
    if number == len(ends) or ends[-2] - stop <= 50:
        return {"nmd_region": "3prime_escape", "predicted_nmd": False}
    if ends[-2] - stop <= 55:
        return {}
    if stop - cds_start < 100:
        return {"nmd_region": "5prime_escape"}
    if stop - cds_start < 200 or end - first > 400:
        return {}
    return {"nmd_region": "standard", "predicted_nmd": True}


def nmd_note(ends, stop, start, fields):
    distance = ends[-2] - stop if len(ends) > 1 else None
    if distance is None:
        return "Transcrit mono-exon, échappement au NMD prédit."
    if distance <= 0:
        return "Arrêt dans le dernier exon, échappement au NMD prédit."
    label = f"Arrêt à {distance} nt de la dernière jonction."
    end = next(e for e in ends if e > stop)
    if stop + 2 >= end:
        return label + " Codon partagé entre exons, NMD indéterminé."
    if distance <= 50:
        return label + " Échappement au NMD prédit."
    if distance <= 55:
        return label + " Zone limite de 51 à 55 nt, NMD indéterminé."
    if stop - start < 200:
        return label + " Arrêt précoce, réinitiation à examiner."
    if fields.get("predicted_nmd") is True:
        return label + " NMD prédit."
    return label + " Exon de plus de 400 nt, NMD indéterminé."


def splice_motif(record, ref, pos, offset):
    if offset not in (-2, -1, 1, 2):
        return
    step = 1 if record["strand"] == "+" else -1
    anchor = pos - offset * step
    sites = (1, 2) if offset > 0 else (-2, -1)
    bases = "".join(ref.base(record["chrom"], anchor + step * n) for n in sites)
    if step == -1:
        return bases.translate(str.maketrans("ACGT", "TGCA"))
    return bases


def transcript(record, reference, exons):
    chunks = []
    for a, b in exons:
        seq = reference.sequence(record["chrom"], a, b)
        if record["strand"] == "-":
            seq = seq[::-1].translate(str.maketrans("ACGT", "TGCA"))
        chunks.append(seq)
    return "".join(chunks)


def skipped(meta, seq, start, size, ends):
    exon = meta["exon_number"]
    a = ends[exon - 2] if exon > 1 else 0
    b = ends[exon - 1]
    if a < start + 3 or b >= start + size - 3 or exon == len(ends):
        return
    length = b - a
    skip = {"splice_out_of_frame": bool(length % 3)}
    meta["exon_skip_prediction"] = skip
    if not length % 3:
        skip["protein_fraction_lost"] = length / (size - 3)
        return
    sequence = seq[:a] + seq[b:]
    remaining = ends[:exon - 1] + [e - length for e in ends[exon:]]
    for i in range(start + (a - start) // 3 * 3, len(sequence) - 2, 3):
        if set(codon := sequence[i:i + 3]) - set("ACGT"):
            return
        if codon in STOPS:
            skip.update(nmd_geometry(remaining, i, start))
            if i < start + size - 3:
                skip["stop_residue"] = (i - start) // 3 + 1
                skip["nmd_note"] = nmd_note(remaining, i, start, skip)
                skip["protein_fraction_lost"] = 1 - (i - start) / (size - 3)
            return


def sequence_effects(meta, seq, pos, start, size, ends):
    terms = meta["terms"]
    if "stop_lost" in terms:
        utr = seq[start + size:]
        if any(utr[i:i + 3] in STOPS for i in range(0, len(utr) - 2, 3)):
            meta["computed_lof"]["stop_before_polya"] = True
        elif set(utr) <= set("ACGT"):
            meta["no_stop_in_annotated_utr"] = True
    if pos is not None and {"start_lost", "stop_gained"}.intersection(terms):
        meta["downstream_in_frame_atg_residues"] = [
            i // 3 + 1
            for i in range((pos - start) // 3 * 3 + 3, size - 3, 3)
            if seq[start + i:start + i + 3] == "ATG"
        ]
    if {"splice_donor_variant", "splice_acceptor_variant"}.intersection(terms):
        skipped(meta, seq, start, size, ends)


def stop_effect(meta, pos, start, size, ends):
    codon = (pos - start) // 3
    stop = start + codon * 3
    fields = meta["computed_lof"]
    fields.update(nmd_geometry(ends, stop, start))
    fields["protein_fraction_lost"] = 1 - codon / (size // 3 - 1)
    meta.update(
        nmd_note=nmd_note(ends, stop, start, fields),
        first_lost_residue=codon + 1,
        protein_length=size // 3 - 1,
        cds_stop_start=codon * 3 + 1,
        last_junction_distance=(ends[-2] - stop if len(ends) > 1 else None),
    )


def project(meta, record, reference, variant, exons):
    strand = record["strand"]
    ends = []
    for a, b in exons:
        ends.append((ends[-1] if ends else 0) + b - a + 1)
    cds = record["CDS"]
    start = tx_offset(exons, strand, cds[0][0 if strand == "+" else 1])
    size = sum(b - a + 1 for a, b, _ in cds)
    pos = tx_offset(exons, strand, variant.pos)
    meta["computed_lof"] = {"last_exon": meta["exon_number"] == len(exons)}
    terms = meta["terms"]
    stop = pos is not None and "stop_gained" in terms
    if stop:
        stop_effect(meta, pos, start, size, ends)
    special = {
        "stop_lost", "start_lost", "splice_donor_variant",
        "splice_acceptor_variant",
    }
    if special.intersection(terms) or (stop and pos - start < 200):
        seq = transcript(record, reference, exons)
        sequence_effects(meta, seq, pos, start, size, ends)


def geometry(record, reference, variant, effect):
    strand = record["strand"]
    exons = sorted(record["exon"], reverse=strand == "-")
    offset = effect.get("splice_offset") or 0
    pos = variant.pos - offset * (1 if strand == "+" else -1)
    sites = [n for n, (a, b) in enumerate(exons, 1) if a <= pos <= b]
    if len(sites) != 1:
        return {}
    meta = {
        "exon_number": sites[0],
        "exon_count": len(exons),
        "strand": strand,
        "transcript": record["transcript"],
        "terms": effect["consequence"].split("&"),
    }
    if abs(offset) in {1, 2} and hasattr(reference, "base"):
        meta["splice_motif"] = splice_motif(
            record, reference, variant.pos, offset
        )
    if record["complete_cds"]:
        project(meta, record, reference, variant, exons)
    return meta
