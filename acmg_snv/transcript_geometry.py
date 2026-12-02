"""Transcript coordinates for PVS1. Sequence predictions remain separate from observations."""

STOPS = {"TGA", "TAA", "TAG"}


def tx_offset(exons, strand, pos):
    offset = 0
    for start, end in exons:
        if start <= pos <= end:
            return offset + (pos - start if strand == "+" else end - pos)
        offset += end - start + 1
    return None


def nmd_geometry(ends, stop, cds_start):
    """All coordinates are zero-based. Use the first nucleotide of the new stop."""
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
    if number == len(ends) or (number == len(ends) - 1 and end - stop <= 50):
        return {"nmd_region": "3prime_escape", "predicted_nmd": False}
    if stop - cds_start < 100:
        return {"nmd_region": "5prime_escape"}
    if stop - cds_start < 200 or end - first > 400:
        return {}
    return {"nmd_region": "standard", "predicted_nmd": True}


def geometry(record, reference, variant, effect):
    exons = sorted(record["exon"], reverse=record["strand"] == "-")
    strand = record["strand"]
    sites = [(n, a, b) for n, (a, b) in enumerate(exons, 1) if a <= variant.pos <= b]
    if not sites and effect.get("splice_offset"):
        anchor = variant.pos - effect["splice_offset"] * (1 if strand == "+" else -1)
        sites = [(n, a, b) for n, (a, b) in enumerate(exons, 1) if a <= anchor <= b]
    if len(sites) != 1:
        return {}
    exon, _, _ = sites[0]
    meta = {
        "exon_number": exon,
        "exon_count": len(exons),
        "strand": strand,
        "transcript": record["transcript"],
        "terms": effect["consequence"].split("&"),
    }
    if not record["complete_cds"]:
        return meta
    ends = []
    for a, b in exons:
        ends.append((ends[-1] if ends else 0) + b - a + 1)
    cds = record["CDS"]
    start = tx_offset(exons, strand, cds[0][0 if strand == "+" else 1])
    size = sum(b - a + 1 for a, b, _ in cds)
    pos = tx_offset(exons, strand, variant.pos)
    fields = {"last_exon": exon == len(exons)}
    terms = effect["consequence"].split("&")
    if pos is not None and "stop_gained" in terms:
        codon = (pos - start) // 3
        stop = start + codon * 3
        fields.update(nmd_geometry(ends, stop, start))
        fields["protein_fraction_lost"] = 1 - codon / (size // 3 - 1)
        meta.update(
            first_lost_residue=codon + 1,
            protein_length=size // 3 - 1,
            cds_stop_start=codon * 3 + 1,
            last_junction_distance=(ends[-2] - stop if len(ends) > 1 else None),
        )
    sequence_terms = {"stop_lost", "start_lost", "splice_donor_variant", "splice_acceptor_variant"}
    early_stop = "stop_gained" in terms and pos is not None and pos - start < 200
    if sequence_terms.intersection(terms) or early_stop:
        seq = "".join(
            reference.sequence(record["chrom"], a, b)
            if strand == "+"
            else reference.sequence(record["chrom"], a, b)[::-1].translate(
                str.maketrans("ACGT", "TGCA")
            )
            for a, b in exons
        )
        if "stop_lost" in terms:
            utr = seq[start + size :]
            codons = [utr[i : i + 3] for i in range(0, len(utr) - 2, 3)]
            if any(c in STOPS for c in codons):
                fields["stop_before_polya"] = True
            elif set(utr) <= set("ACGT"):
                meta["no_stop_in_annotated_utr"] = True
        if "start_lost" in terms or early_stop:
            meta["downstream_in_frame_atg_residues"] = [
                i // 3 + 1
                for i in range((pos - start) // 3 * 3 + 3, size - 3, 3)
                if seq[start + i : start + i + 3] == "ATG"
            ]
        if sequence_terms.intersection(terms) - {"stop_lost", "start_lost"}:
            # One possible event only. A reviewed record must identify exon skipping.
            a = ends[exon - 2] if exon > 1 else 0
            b = ends[exon - 1]
            if start + 3 <= a and b < start + size - 3 and exon < len(ends):
                length = b - a
                skip = {"splice_out_of_frame": bool(length % 3)}
                if length % 3:
                    sequence = seq[:a] + seq[b:]
                    for i in range(start + (a - start) // 3 * 3, len(sequence) - 2, 3):
                        codon = sequence[i : i + 3]
                        if set(codon) - set("ACGT"):
                            break
                        if codon in STOPS:
                            new_ends = ends[: exon - 1] + [e - length for e in ends[exon:]]
                            skip.update(nmd_geometry(new_ends, i, start))
                            if i < start + size - 3:
                                skip["protein_fraction_lost"] = 1 - (i - start) / (size - 3)
                            break
                else:
                    skip["protein_fraction_lost"] = length / (size - 3)
                meta["exon_skip_prediction"] = skip
    return meta | {"computed_lof": fields}
