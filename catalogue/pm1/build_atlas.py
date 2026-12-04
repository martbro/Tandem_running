"""Build the human PM1 atlas using local public source files and Tandem's catalogue."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from acmg_snv.annotations import new_db
from acmg_snv.model import Variant
from acmg_snv.rule_comparison import protein
from acmg_snv.vcep import Catalog
from context_evidence import add_alleles, add_paralogs, add_regulatory

DATA = ROOT / "acmg_snv/data"
GENES = ROOT / "catalogue/genes-maladies/genes_maladies.tsv.gz"
RULES = Path(__file__).with_name("regles.json")
SCHEMA = """
CREATE TABLE gene(symbol TEXT PRIMARY KEY, hgnc TEXT UNIQUE, name TEXT, type TEXT);
CREATE TABLE indication(gene,disease,mode,mechanism, PRIMARY KEY(gene,disease,mode,mechanism)) WITHOUT ROWID;
CREATE TABLE mane(tx TEXT PRIMARY KEY,gene,protein,ensembl_tx,seq);
CREATE TABLE feature(gene,uniprot,kind,start INTEGER,end INTEGER,note,evidence);
CREATE TABLE mapping(gene,tx,uniprot, PRIMARY KEY(gene,tx,uniprot)) WITHOUT ROWID;
CREATE TABLE scope(gene,disease,mode,spec,rule_set,digest,status,url,details);
CREATE TABLE region(gene,spec,rule_set,digest,mode,tx,aa,start INTEGER,end INTEGER,strength,complete INTEGER);
CREATE TABLE clinical(gene,tx,pos INTEGER,allele,variation_id INTEGER,significance,phenotypes,
                      PRIMARY KEY(tx,allele)) WITHOUT ROWID;
CREATE TABLE noncoding(gene,allele,variation_id INTEGER,hgvs,significance,phenotypes);
CREATE TABLE resource(source PRIMARY KEY,sha256) WITHOUT ROWID;
"""
TYPES = {
    "ACT_SITE",
    "BINDING",
    "DISULFID",
    "DOMAIN",
    "MOTIF",
    "REPEAT",
    "ZN_FING",
    "DNA_BIND",
    "SITE",
}
STARS = {
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline",
}
CLASSES = {
    "Pathogenic": "P",
    "Likely pathogenic": "P",
    "Pathogenic/Likely pathogenic": "P",
    "Benign": "B",
    "Likely benign": "B",
    "Benign/Likely benign": "B",
}


def fasta(path):
    proteins = {}
    with gzip.open(path, "rt") as src:
        for record in src.read().split(">")[1:]:
            title, *seq = record.splitlines()
            proteins[title.split()[0]] = "".join(seq)
    return proteins


def load_genes(db, args):
    with gzip.open(GENES, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gene = r["gene"]
            db.execute(
                "INSERT OR IGNORE INTO gene VALUES (?,?,?,?)",
                (gene, r["hgnc_id"], r["nom_gene"], r["type_locus"]),
            )
            if r["disease_id"]:
                db.execute(
                    "INSERT OR IGNORE INTO indication VALUES (?,?,?,?)",
                    (
                        gene,
                        r["disease_id"],
                        r["inheritance"],
                        r["mecanismes_rapportes"],
                    ),
                )
    genes = dict(db.execute("SELECT hgnc,symbol FROM gene"))
    proteins = fasta(args.proteins)
    by_tx = {}
    with gzip.open(args.mane, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gene = genes.get(r["HGNC_ID"])
            seq = proteins.get(r["RefSeq_prot"])
            if gene and seq:
                tx = r["RefSeq_nuc"]
                by_tx[tx] = (gene, seq)
                db.execute(
                    "INSERT INTO mane VALUES (?,?,?,?,?)",
                    (tx, gene, r["RefSeq_prot"], r["Ensembl_nuc"], seq),
                )
    return genes, by_tx


def features(db, path, genes, by_tx):
    sequences = defaultdict(list)
    for tx, (gene, seq) in by_tx.items():
        sequences[gene, seq].append(tx)
    with gzip.open(path, "rt") as src:
        record = []
        for line in src:
            if not line.startswith("//"):
                if line.startswith(("ID   ", "AC   ", "DR   HGNC;", "FT   ", "     ")):
                    record.append(line.rstrip())
                continue
            entry = "\n".join(record)
            record.clear()
            names = {
                genes[h]
                for h in re.findall(r"^DR   HGNC; (HGNC:\d+);", entry, re.M)
                if h in genes
            }
            if len(names) != 1 or "Reviewed;" not in entry.split("\n", 1)[0]:
                continue
            gene = names.pop()
            acc = re.search(r"^AC   ([\w]+);", entry, re.M)[1]
            seq = "".join(re.findall(r"^     ([ A-Z]+)$", entry, re.M)).replace(" ", "")
            for tx in sequences.get((gene, seq), ()):
                db.execute("INSERT INTO mapping VALUES (?,?,?)", (gene, tx, acc))
            blocks = re.split(r"^FT   (?=\w)", entry, flags=re.M)[1:]
            for block in blocks:
                lines = block.splitlines()
                kind, location = lines[0].split()[:2]
                hit = re.fullmatch(r"(\d+)(?:\.\.(\d+))?", location)
                if kind not in TYPES or not hit:
                    continue
                start, end = int(hit[1]), int(hit[2] or hit[1])
                attrs = dict(
                    re.findall(
                        r'/(\w+)="([^"]*)"',
                        " ".join(
                            l[5:].strip() for l in lines[1:] if l.startswith("FT")
                        ),
                    )
                )
                note = attrs.get("note") or attrs.get("ligand") or ""
                intervals = [(start, end)]
                if kind == "DISULFID":
                    intervals = [(p, p) for p in sorted({start, end})]
                    note = f"{start}–{end} " + note
                for a, b in intervals:
                    db.execute(
                        "INSERT INTO feature VALUES (?,?,?,?,?,?,?)",
                        (gene, acc, kind, a, b, note, attrs.get("evidence", "")),
                    )


def specifications(db, by_tx):
    catalog = Catalog()
    rules = json.loads(RULES.read_text())
    for gene, scopes in catalog.scopes.items():
        for scope in scopes:
            guide = catalog.guides.get((scope["key"], scope["rule_set"]), {})
            criterion = guide.get("criteria", {}).get("PM1", {})
            levels = criterion.get("strengths", {})
            ranks = [
                levels.get(x, {}).get("applicability", "").lower()
                for x in ("supporting", "moderate", "strong", "verystrong")
            ]
            status = (
                "excluded"
                if all(v.startswith("not applicable") for v in ranks)
                else "review"
            )
            if (
                scope["key"] == "GN005@2.0"
                and gene != "KCNQ4"
                and "KCNQ4" in levels.get("moderate", {}).get("description", "")
            ):
                status = "no_gene_rule"
            if scope[
                "key"
            ] == "GN023@1.0" and "None defined for OTOF and MYO15A" in levels.get(
                "moderate", {}
            ).get("description", ""):
                status = "no_gene_rule"
            db.execute(
                "INSERT INTO scope VALUES (?,?,?,?,?,?,?,?,?)",
                (
                    gene,
                    scope["disease"],
                    scope["inheritance"],
                    scope["key"],
                    scope["rule_set"],
                    guide.get("detail_sha256", ""),
                    status,
                    scope["source"],
                    json.dumps(criterion, ensure_ascii=False),
                ),
            )
    for r in rules:
        gene, seq = by_tx[r["transcript"]]
        identity = db.execute(
            "SELECT protein FROM mane WHERE tx=?", (r["transcript"],)
        ).fetchone()[0]
        if (
            gene != r["gene"]
            or identity != r["protein"]
            or not db.execute(
                "SELECT 1 FROM scope WHERE gene=? AND spec=? AND rule_set=? AND digest=?",
                (gene, r["spec"], r["rule_set"], r["sha256"]),
            ).fetchone()
        ):
            raise ValueError(f"Vérifier la source et le transcrit : {gene}")
        for pos, ref in r.get("anchors", {}).items():
            if seq[int(pos) - 1] != ref:
                raise ValueError(f"{gene}: résidu discordant à la position {pos}")
        for level, locations in r["ranges"].items():
            for location in locations:
                hit = re.fullmatch(r"([A-Z]?)(\d+)(?:-(\d+))?", location)
                aa, start, end = hit[1], int(hit[2]), int(hit[3] or hit[2])
                if not 1 <= start <= end <= len(seq) or aa and aa != seq[start - 1]:
                    raise ValueError(f"Coordonnée discordante : {gene} {location}")
                db.execute(
                    "INSERT INTO region VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                    (
                        gene,
                        r["spec"],
                        r["rule_set"],
                        r["sha256"],
                        r["mode"],
                        r["transcript"],
                        aa,
                        start,
                        end,
                        level,
                        r["complete_missense"],
                    ),
                )


def clinical(db, path, genes, by_tx):
    with gzip.open(path, "rt") as src:
        for r in csv.DictReader(src, delimiter="\t"):
            cl = CLASSES.get(r["ClinicalSignificance"])
            if (
                not cl
                or r["ReviewStatus"] not in STARS
                or r["Assembly"] != "GRCh38"
                or r["Type"] != "single nucleotide variant"
                or r["OriginSimple"] != "germline"
            ):
                continue
            gene = genes.get(r["HGNC_ID"])
            if not gene or r["GeneSymbol"] != gene:
                continue
            try:
                key = Variant(
                    r["Chromosome"],
                    int(r["PositionVCF"]),
                    r["ReferenceAlleleVCF"],
                    r["AlternateAlleleVCF"],
                ).key
            except ValueError:
                continue
            name = r["Name"]
            tx = name.split("(", 1)[0]
            match = re.search(r"\((p\.\w+)\)$", name)
            aa = protein({"hgvsp": match[1]}) if match else None
            if tx in by_tx and aa:
                owner, seq = by_tx[tx]
                if gene == owner and aa[1] <= len(seq) and seq[aa[1] - 1] == aa[0]:
                    db.execute(
                        "INSERT INTO clinical VALUES (?,?,?,?,?,?,?)",
                        (
                            gene,
                            tx,
                            aa[1],
                            key,
                            int(r["VariationID"]),
                            cl,
                            r["PhenotypeIDS"],
                        ),
                    )
            elif re.match(
                r"^(NR_\d+\.\d+\([^)]+\):n\.|NM_\d+\.\d+\([^)]+\):c\.[*\-])", name
            ):
                db.execute(
                    "INSERT INTO noncoding VALUES (?,?,?,?,?,?)",
                    (gene, key, int(r["VariationID"]), name, cl, r["PhenotypeIDS"]),
                )


def build(args):
    with new_db(args.output) as db:
        db.executescript(SCHEMA)
        genes, by_tx = load_genes(db, args)
        specifications(db, by_tx)
        features(db, args.uniprot, genes, by_tx)
        clinical(db, args.clinvar, genes, by_tx)
        db.executescript("""
            CREATE INDEX feature_at ON feature(gene,uniprot,start,end);
            CREATE INDEX clin_res ON clinical(tx,pos,significance);
            CREATE INDEX scope_lookup ON scope(gene,disease,spec);
            CREATE INDEX region_lookup ON region(gene,spec,tx);
            CREATE INDEX mane_gene ON mane(gene);
            CREATE INDEX nc_site ON noncoding(allele,gene);
            CREATE TABLE regional AS SELECT f.rowid AS feature_id,m.tx,
               count(CASE WHEN c.significance='P' THEN 1 END) AS p,
               count(CASE WHEN c.significance='B' THEN 1 END) AS b
               FROM feature f JOIN mapping m ON m.gene=f.gene AND m.uniprot=f.uniprot
               LEFT JOIN clinical c ON c.tx=m.tx AND c.pos BETWEEN f.start AND f.end
               GROUP BY f.rowid,m.tx;
            CREATE UNIQUE INDEX regional_key ON regional(feature_id,tx);
            CREATE TABLE total AS SELECT tx,count(CASE WHEN significance='P' THEN 1 END) AS p,
               count(CASE WHEN significance='B' THEN 1 END) AS b FROM clinical GROUP BY tx;
            CREATE UNIQUE INDEX total_tx ON total(tx);
        """)
        add_paralogs(db, args.mane, args.paralogs)
        add_regulatory(db)
        add_alleles(db, DATA)
        for label, path in [
            ("GRCh38 exonic reference", DATA / "mane-grch38-bases.sqlite"),
            ("MANE genomic models", DATA / "mane-v1.5.sqlite"),
            ("Ensembl Compara 115", args.paralogs),
            ("HGNC catalogue", GENES),
            ("ClinGen CSpec", DATA / "clingen_cspec.json.gz"),
            ("MANE summary", args.mane),
            ("MANE proteins", args.proteins),
            ("Swiss-Prot human", args.uniprot),
            ("ClinVar variant_summary", args.clinvar),
            ("rules", RULES),
        ]:
            digest = hashlib.sha256()
            with open(path, "rb") as src:
                for chunk in iter(lambda: src.read(1048576), b""):
                    digest.update(chunk)
            db.execute("INSERT INTO resource VALUES (?,?)", (label, digest.hexdigest()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mane", "proteins", "uniprot", "clinvar", "paralogs", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    build(parser.parse_args())
