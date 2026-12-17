"""Public reference sets. The prediction steps receive only allele keys."""

import gzip
import json
from collections import defaultdict
from contextlib import closing
from itertools import zip_longest

from acmg_snv.annotations import readonly_db
from acmg_snv.exome_input import Allele
from catalogue.exome.validation import DATA, checked

from .common import fingerprint, label, pilot
from .criteria import decode

DB = DATA.parents[1] / "acmg_snv/data/clingen-evidence.sqlite"
DB_SHA = "192a38fa9724560da82bd91a8a96d5e1a77b86e0b26a3689ce335541d51bb11a"
PUBLIC = {
    s: h
    for h, s in (
        line.split()
        for line in (DATA / "sources.sha256").read_text().splitlines()
    )
}


def panels():
    query = "SELECT allele,gene,disease,mode,payload FROM expert"
    with closing(readonly_db(checked(DB, DB_SHA))) as db:
        for key, gene, disease, mode, payload in db.execute(query):
            data = json.loads(payload)
            yield dict(
                key=key,
                gene=gene,
                disease=disease,
                mode=mode,
                truth=label(data["classification"]),
                id=data["id"],
                date=data["date"],
                met=decode(data["reported_met"]),
                negative=sorted(decode(data["reported_not_met"])),
            )


def records(path):
    with gzip.open(path, "rt", encoding="utf-8") as src:
        head = next(src)
        if not head.startswith("##fileformat=VCF"):
            raise ValueError("VCF ClinVar requis.")
        header = set()
        for line in src:
            if line.startswith("#CHROM"):
                break
            if line.startswith(("##reference=", "##source=", "##fileDate=")):
                header.add(line.strip())
        if not {"##reference=GRCh38", "##source=ClinVar"} <= header:
            raise ValueError("ClinVar GRCh38 requis.")
        (date,) = (s.split("=")[1] for s in header if "fileDate" in s)
        for line in src:
            chrom, pos, uid, ref, alt, _, flt, info = line.rstrip().split("\t")
            if flt in (".", "PASS"):
                yield (
                    date,
                    Allele(chrom.removeprefix("chr"), int(pos), ref, alt),
                    uid,
                    info,
                )


def clinical(date, a, uid, info, review="reviewed_by_expert_panel"):
    if f"CLNREVSTAT={review}" not in info or a.kind == "other":
        return
    tags = dict(v.split("=", 1) for v in info.split(";") if "=" in v)
    gene = tags.get("GENEINFO", "")
    if not gene or "|" in gene or tags.get("CLNREVSTAT") != review:
        return
    if not int(tags.get("ORIGIN", "0")) & 1:
        return
    try:
        truth = label(tags.get("CLNSIG"))
    except KeyError:
        return
    if truth:
        effect = tags.get("MC", "").partition("|")[2].split(",")[0]
        return dict(
            key=a.key,
            gene=gene.split(":")[0],
            truth=truth,
            effect=effect or a.kind,
            id=uid,
            date=date,
        )


def clinvar(path):
    for record in records(checked(path, PUBLIC["clinvar.vcf.gz"])):
        row = clinical(*record)
        if row:
            yield row


def sample(rows, excluded, limit):
    grouped = defaultdict(list)
    for row in rows:
        if row["key"] not in excluded:
            grouped[row["key"]].append(row)
    bins = defaultdict(list)
    for key in sorted(grouped, key=fingerprint):
        if len(grouped[key]) == 1:
            row = grouped[key][0]
            bins[row["truth"], row.get("effect", "")].append(row)
    groups = [bins[k] for k in sorted(bins)]
    draws = (r for group in zip_longest(*groups) for r in group if r)
    return [r for _, r in zip(range(limit), draws)]


def cohort(args):
    if args.series == "pilot":
        return list(pilot())
    excluded = {r["key"] for r in pilot()}
    if args.series == "clingen":
        return sample(panels(), excluded, args.limit)
    if args.series == "clinvar":
        excluded.update(r["key"] for r in panels())
        return sample(clinvar(args.clinvar), excluded, args.limit)
    raise ValueError(args.series)
