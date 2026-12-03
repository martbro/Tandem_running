"""Compile reusable evidence from a release of the ClinGen expert repository."""

import hashlib
import json
import re
from pathlib import Path

from .model import Variant
from .rule_comparison import protein

STUDY = Path(__file__).with_name("data") / "gjb2-shen-2019.json"
SOURCE = "https://erepo.clinicalgenome.org/evrepo/api/summary/classifications/download"
VARIATION = re.compile(r"(NM_\d+\.\d+)\(([^)]+)\):c\.[^ ]+ \((p\.[A-Za-z]+\d+[A-Za-z]+)\)")


def create_tables(db):
    db.execute("CREATE TABLE residue(gene,tx,disease,mode,ref,pos,alt,allele,uuid,url,class)")
    db.execute("CREATE TABLE study(allele,gene,tx,disease,mode,payload, PRIMARY KEY(allele,gene,tx,disease,mode))")
    db.execute("CREATE TABLE precalc_source(url,sha256)")


def index_residue(db, row, allele, disease, mode):
    if row["Assertion"].strip().lower() not in {"pathogenic", "likely pathogenic"}:
        return
    hit = VARIATION.fullmatch(row.get("Variation", "").strip())
    if not hit or hit[2] != row["HGNC Gene Symbol"]:
        return
    aa = protein({"hgvsp": hit[3]})
    if aa:
        db.execute("INSERT INTO residue VALUES (?,?,?,?,?,?,?,?,?,?,?)", (
            hit[2], hit[1], disease, mode, *aa, allele, row["Uuid"], row["Evidence Repo Link"], row["Assertion"]
        ))


def complete_index(db, path):
    with open(path, "rb") as stream:
        checksum = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    db.execute("INSERT INTO precalc_source VALUES (?,?)", (SOURCE, checksum.hexdigest()))
    db.execute("CREATE INDEX residue_lookup ON residue(gene,tx,mode,ref,pos)")
    for r in json.loads(STUDY.read_text(encoding="utf-8")):
        db.execute("INSERT INTO study VALUES (?,?,?,?,?,?)", (
            Variant.parse(r["variant"]).key, r["gene"], r["transcript"], r["disease"], r["inheritance"],
            json.dumps(r, ensure_ascii=False)))


def residue_candidates(db, ann, ctx, diseases):
    aa = protein(ann)
    if not aa or ann.get("consequence") != "missense_variant":
        return []
    query = ("SELECT disease,alt,allele,uuid,url,class FROM residue "
             "WHERE gene=? AND tx=? AND mode=? AND ref=? AND pos=? AND allele<>? ORDER BY allele,uuid")
    rows = db.execute(query, (ctx["gene"], ctx["transcript"], ctx["inheritance"], *aa[:2], ann["key"]))
    return [dict(code="PS1" if alt == aa[2] else "PM5", allele=key, classification=cl,
                 disease=disease, url=url, id=uid)
            for disease, alt, key, uid, url, cl in rows if disease in diseases]


def study_facts(db, ann, ctx, spec):
    row = db.execute("SELECT payload FROM study WHERE allele=? AND gene=? AND tx=? AND disease=? AND mode=?",
                     (ann["key"], ctx["gene"], ctx["transcript"], ctx["disease"], ctx["inheritance"])).fetchone()
    if not row:
        return None
    facts = json.loads(row[0])
    if facts["specification"] != spec or ann.get("consequence") != "missense_variant":
        return None
    # The GRCh38 allele and versioned transcript identify the observation even when
    # a user's CSQ omits HGVS. Reject an explicitly discordant annotation.
    coding = (ann.get("hgvsc") or "").split(":")[-1]
    if coding and coding != facts["hgvsc"]:
        return None
    if ann.get("hgvsp") and protein(ann) != protein(facts):
        return None
    return facts
