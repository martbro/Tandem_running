"""Show transcript-specific leads without inferring clinical evidence."""

from .exome_lof import LOSS


def domains(db, gene, tx, first, last):
    sql = """SELECT DISTINCT f.uniprot,f.kind,f.start,f.end
        FROM mapping m JOIN feature f
        ON f.gene=m.gene AND f.uniprot=m.uniprot
        WHERE m.gene=? AND m.tx=? AND f.end>=? AND f.start<=?
        AND f.kind IN ('DOMAIN','DNA_BIND','ZN_FING','ACT_SITE','BINDING')
        ORDER BY f.start,f.end,f.kind,f.uniprot"""
    return [
        f"{acc} {kind} {a}-{b}"
        for acc, kind, a, b in db.execute(sql, (gene, tx, first, last))
    ]


def interval(meta, term, length):
    if term == "start_lost":
        starts = meta.get("downstream_in_frame_atg_residues") or []
        if starts and 1 < starts[0] <= length:
            return 1, starts[0] - 1
    if term in {"frameshift_variant", "stop_gained"}:
        pos = meta.get("first_lost_residue") or meta.get("stop_residue")
        if meta.get("protein_length") == length and pos and 1 <= pos <= length:
            return pos, length


def rescue(db, ann, ctx):
    term = ann.get("consequence")
    if term not in LOSS or ann.get("projection_conflict"):
        return {}
    meta = ann.get("transcript_geometry") or {}
    gene, tx = ctx.get("gene"), ctx.get("transcript")
    scope = ann.get("gene"), ann.get("transcript")
    if not gene or not tx or (gene, tx) != scope:
        return {}
    if tx != meta.get("transcript") or term not in meta.get("terms", []):
        return {}
    rows = dict(db.execute(
        "SELECT tx,length(seq) FROM mane WHERE gene=? AND seq IS NOT NULL",
        (gene,),
    ))
    if not rows.get(tx):
        return {}
    result = {"other_mane": sorted(set(rows) - {tx})}
    span = interval(meta, term, rows[tx])
    if span:
        result["span"] = span
        result["regions"] = domains(db, gene, tx, *span)
    return result


def loss_note(ann, rescue):
    notes = []
    nmd = (ann.get("transcript_geometry") or {}).get("nmd_note")
    other = rescue.get("other_mane")
    if other:
        notes.append("Autres transcrits MANE à vérifier " + ", ".join(other))
    regions = rescue.get("regions")
    if regions:
        prefix = "Perte potentielle de séquence de référence"
        if ann["consequence"] == "start_lost":
            prefix = "Si réinitiation au premier ATG en phase"
        notes.append(prefix + " · " + ", ".join(regions[:4]))
    call = ann.get("loftee")
    if call:
        notes.append("LOFTEE " + " ".join(filter(None, [
            call["call"], call["filters"], call["flags"], call["source"]
        ])))
    if notes:
        notes.append("Sauvetage et rôle critique à vérifier.")
    if nmd and not ann.get("projection_conflict"):
        notes.insert(0, nmd)
    return " · ".join(notes)


def references(criteria):
    pmids, comparisons = set(), set()
    for c in criteria:
        for article in c.get("reviewed_publications", []):
            status = "utilisé" if article["used"] else "à revoir"
            pmids.add(f"{c['code']} PMID {article['pmid']} ({status})")
        for item in c.get("comparator_candidates", []):
            comparisons.add(
                f"{c['code']} {item['allele']} {item['classification']} "
                f"{item['url']}"
            )
    return sorted(pmids), sorted(comparisons)


def review_fields(row):
    pmids, comparisons = references(row["criteria"])
    ann = row.get("annotation") or {}
    links = row.get("literature", [])
    alpha = ann.get("alphamissense")
    if alpha is None:
        alpha = row["observations"].get("alpha")
    return dict(
        pvs1_review=row["observations"].get("pvs1_review", ""),
        reviewed_publications=pmids,
        comparators=comparisons,
        varaico=sorted({x["url"] for x in links if x["gene"] == row["gene"]}),
        alphamissense=alpha,
        panel_review=row["observations"].get("panel_review"),
        mechanism_note=row["observations"].get("mechanism_note"),
        window_note=row["observations"].get("window_note"),
        cadd_phred=ann.get("cadd_phred"),
        revel=ann.get("revel"),
        revel_source=ann.get("revel_source"),
    )
