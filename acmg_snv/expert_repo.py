"""Public ClinGen expert assessments keyed to an unambiguous GRCh38 SNV."""

import csv
import json
import re

from .annotations import new_db, text_input
from .gene_catalog import disease_token
from .model import Variant
from .precompute import complete_index, create_tables, index_residue

MODES = {
    "Autosomal dominant inheritance": "AD",
    "Autosomal recessive inheritance": "AR",
    "X-linked inheritance": "XL",
    "X-linked recessive inheritance": "XLR",
    "X-linked dominant inheritance": "XLD",
    "Y-linked inheritance": "YL",
}


def build_expert_repo(path, output):
    with new_db(output) as db, text_input(path) as src:
        reader = csv.DictReader(src, delimiter="\t")
        required = {
            "Uuid",
            "Retracted",
            "Published Date",
            "HGVS Expressions",
            "HGNC Gene Symbol",
            "Mondo Id",
            "Mode of Inheritance",
            "Applied Evidence Codes (Met)",
            "Applied Evidence Codes (Not Met)",
            "Assertion",
            "PubMed Articles",
            "Evidence Repo Link",
            "Expert Panel",
        }
        if not required <= set(reader.fieldnames or ()):
            raise ValueError("En-tête de l’export ClinGen Evidence Repository incomplet.")
        db.execute("CREATE TABLE expert(allele,gene,disease,mode,payload)")
        create_tables(db)
        for r in reader:
            if r["Retracted"].lower() != "false" or not r["Published Date"]:
                continue
            keys = set()
            for item in r["HGVS Expressions"].split(","):
                if not item.strip().startswith("NC_"):
                    continue
                try:
                    keys.add(Variant.parse(item.strip()).key)
                except ValueError:
                    continue
            if len(keys) != 1:
                continue
            mode = MODES.get(r["Mode of Inheritance"])
            if not mode or not r["Mondo Id"]:
                continue
            allele = keys.pop()
            disease = disease_token(r["Mondo Id"])
            index_residue(db, r, allele, disease, mode)
            entry = {
                "summary": r.get("Summary of interpretation", ""),
                "guideline_url": r.get("Guideline", ""),
                "panel": r["Expert Panel"],
                "date": r["Published Date"],
                "id": r["Uuid"],
                "source": r["Evidence Repo Link"],
                "classification": r["Assertion"],
                "reported_met": r["Applied Evidence Codes (Met)"].split(","),
                "reported_not_met": r["Applied Evidence Codes (Not Met)"].split(","),
                "pmids": sorted(set(re.findall(r"\d+", r["PubMed Articles"]))),
            }
            db.execute(
                "INSERT INTO expert VALUES (?,?,?,?,?)",
                (
                    allele,
                    r["HGNC Gene Symbol"],
                    disease,
                    mode,
                    json.dumps(entry),
                ),
            )
        complete_index(db, path)
        db.execute("CREATE INDEX expert_variant ON expert(allele,gene,mode)")


def expert_records(db, annotation, ctx, aliases):
    if not ctx.get("disease"):
        return []
    diseases = {disease_token(x) for x in [ctx["disease"], *aliases]}
    return [
        json.loads(payload)
        for disease, payload in db.execute(
            "SELECT disease,payload FROM expert WHERE allele=? AND gene=? AND mode=?",
            (annotation["key"], ctx["gene"], ctx["inheritance"]),
        )
        if disease in diseases
    ]


def add_expert_observations(report, records):
    if not records:
        return
    report["expert_observations"] = records
    for criterion in report["criteria"]:
        for record in records:
            for field in ("reported_met", "reported_not_met"):
                for label in record[field]:
                    if label.strip().partition("_")[0] == criterion["code"]:
                        criterion.setdefault("published_assessments", []).append(
                            {
                                "assessment": field,
                                "code": label.strip(),
                                "id": record["id"],
                                "panel": record["panel"],
                                "date": record["date"],
                                "url": record["source"],
                            }
                        )
