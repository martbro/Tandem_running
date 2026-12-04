"""Generate review leads for human paralogs and untranslated regions."""

import csv
import gzip
from collections import defaultdict


def add_paralogs(db, mane, compara):
    with gzip.open(mane, "rt") as src:
        ensembl = {
            r["Ensembl_Gene"].split(".")[0]: r["RefSeq_nuc"]
            for r in csv.DictReader(src, delimiter="\t")
            if r["MANE_status"] == "MANE Select"
        }
    pairs = {}
    with gzip.open(compara, "rt") as src:
        for r in csv.DictReader(src, delimiter="\t"):
            if (
                r["homology_type"] != "within_species_paralog"
                or r["species"] != "homo_sapiens"
                or r["homology_species"] != "homo_sapiens"
            ):
                continue
            left, right = (
                ensembl.get(r["gene_stable_id"]),
                ensembl.get(r["homology_gene_stable_id"]),
            )
            if left and right and left != right:
                pairs[left, right] = pairs[right, left] = r["homology_id"]
    seqs = dict(db.execute("SELECT tx,seq FROM mane"))
    windows = defaultdict(list)
    for tx, pos in db.execute(
        "SELECT DISTINCT tx,pos FROM clinical WHERE significance='P'"
    ):
        seq = seqs[tx]
        mer = seq[max(0, pos - 8) : pos + 7]
        if len(mer) == 15 and len(set(mer)) >= 7 and seq.find(mer) == seq.rfind(mer):
            windows[mer].append((tx, pos))
    db.execute(
        "CREATE TABLE paralog(tx,pos INTEGER,source_tx,source_pos INTEGER,homology_id, motif)"
    )
    targets = {a for a, _ in pairs}
    for tx in sorted(targets & seqs.keys()):
        seq = seqs[tx]
        for offset in range(len(seq) - 14):
            mer = seq[offset : offset + 15]
            matches = windows.get(mer)
            if matches:
                for source_tx, source_pos in matches:
                    homology = pairs.get((tx, source_tx))
                    if homology and seq.find(mer) == seq.rfind(mer):
                        db.execute(
                            "INSERT INTO paralog VALUES (?,?,?,?,?,?)",
                            (tx, offset + 8, source_tx, source_pos, homology, mer),
                        )
    db.execute("CREATE INDEX paralog_site ON paralog(tx,pos)")


def add_regulatory(db):
    db.execute(
        "CREATE TABLE regulatory(gene,tx,hgvs_type,start INTEGER,end INTEGER,spec,note)"
    )
    db.executemany(
        "INSERT INTO regulatory VALUES ('HNF1A','NM_000545.8','c.',?,?,'GN017@3.1',?)",
        [
            (-195, -187, "AP1"),
            (-227, -209, "HNF3 / NF-Y"),
            (-259, -238, "HNF1A"),
            (-288, -276, "HNF4A"),
        ],
    )
    db.execute(
        "INSERT INTO regulatory VALUES ('HBB','NM_000518.5','c.',-80,-76,'GN170@1.0','Boîte TATA')"
    )
    # Germline SNVs cannot fulfill this published insertion/duplication condition.
    db.execute(
        "INSERT INTO regulatory VALUES ('RMRP',NULL,'n.',-32,4,'GN088@1.3','Insertions ou duplications ; hors périmètre SNV')"
    )


def add_alleles(db, data_dir):
    """Enumerate possible missense SNVs on the forward strand of GRCh38."""
    import json
    from contextlib import closing
    from acmg_snv.ann_mane import _CODE, _genomic_position, _orient, _read_codon
    from acmg_snv.annotations import readonly_db
    from acmg_snv.model import Variant
    from acmg_snv.panel_reference import PanelReference

    db.execute("""CREATE TABLE allele_map(tx,allele,pos INTEGER,refaa,altaa,
                  PRIMARY KEY(tx,allele)) WITHOUT ROWID""")
    positions = defaultdict(set)
    for tx, start, end in db.execute("SELECT tx,start,end FROM region"):
        positions[tx].update(range(start, end + 1))
    sequences = dict(db.execute("SELECT tx,seq FROM mane"))
    with (
        closing(readonly_db(data_dir / "mane-v1.5.sqlite")) as mane,
        closing(PanelReference(data_dir / "mane-grch38-bases.sqlite")) as ref,
    ):
        for (payload,) in mane.execute("SELECT payload FROM transcript"):
            model = json.loads(payload)
            tx = model["transcript"]
            if tx not in positions:
                continue
            if not model["complete_cds"]:
                raise ValueError(f"CDS incomplet pour {tx}")
            for pos in sorted(positions.pop(tx)):
                start = 3 * (pos - 1)
                codon = _read_codon(ref, model, start)
                refaa = _CODE[codon]
                if sequences[tx][pos - 1] != refaa:
                    raise ValueError(f"Codon discordant pour {tx} au résidu {pos}")
                if pos == 1:
                    continue
                for offset, base in enumerate(codon):
                    coordinate = _genomic_position(model, start + offset)
                    for alt in "ACGT":
                        altaa = _CODE[codon[:offset] + alt + codon[offset + 1 :]]
                        if altaa in (refaa, "*"):
                            continue
                        allele = Variant(
                            model["chrom"],
                            coordinate,
                            _orient(base, model),
                            _orient(alt, model),
                        )
                        db.execute(
                            "INSERT INTO allele_map VALUES (?,?,?,?,?)",
                            (tx, allele.key, pos, refaa, altaa),
                        )
    if positions:
        raise ValueError(f"Transcrits absents de l’index génomique : {list(positions)}")
