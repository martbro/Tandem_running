"""Rank one case on disk and evaluate budgets on independent solved cases."""

import csv
import json
import math
import sqlite3
import statistics
from contextlib import closing
from itertools import islice
from pathlib import Path

from .model import Variant
from .screening import POLICY, weight_counts

FIELDS = (
    "allele",
    "gene",
    "disease",
    "inheritance",
    "transcript",
    "level",
    "reason",
    "source",
    "baseline",
    "points",
    "additional",
    "rank_score",
    "tie_break",
    "policy",
    "counts_mode",
)
# Keep the best complete indication. Baseline rank is independently calculated for the same allele.
RANKED = """
WITH contexts AS (
 SELECT *, max(coalesce(baseline,0)) OVER (PARTITION BY allele) AS best_base,
 row_number() OVER (PARTITION BY allele ORDER BY rank_score DESC,tie_break DESC,
 coalesce(baseline,0) DESC, gene,disease,inheritance,transcript,level,reason,source) AS choice FROM candidate
), unique_alleles AS (SELECT * FROM contexts WHERE choice=1)
SELECT allele,gene,disease,inheritance,transcript,level,reason,source,baseline,points,additional,
 rank_score,tie_break,policy,counts_mode,best_base AS baseline_best,
 row_number() OVER (ORDER BY best_base DESC,allele) AS baseline_rank,
 row_number() OVER (ORDER BY rank_score DESC,tie_break DESC,best_base DESC,allele) AS review_rank
FROM unique_alleles ORDER BY review_rank
"""


def ranked(reports, mode=None):
    with closing(sqlite3.connect("")) as db:
        db.row_factory = sqlite3.Row
        db.execute("CREATE TABLE candidate(" + ",".join(FIELDS) + ")")
        insert_sql = (
            "INSERT INTO candidate VALUES (" + ",".join(["?"] * len(FIELDS)) + ")"
        )
        sample = None
        for number, line in enumerate(reports, 1):
            report = json.loads(line)
            if not isinstance(report, dict):
                raise ValueError(f"Ligne {number} : rapport JSON attendu.")
            vcf = report.get("vcf", {})
            if "sample" in vcf:
                if sample is not None and sample != vcf["sample"]:
                    raise ValueError(
                        "Plusieurs patients dans le même rapport de classement."
                    )
                sample = vcf["sample"]
            if vcf.get("sample_count", 0) > 1 and "sample" not in vcf:
                raise ValueError(
                    "VCF multi-échantillons : sélectionner le patient avec vcf --sample."
                )
            if vcf.get("carries_alt") is False:
                continue
            for r in report.get("disease_reports", [report]):
                s = r.get("screening")
                if not s:
                    if r.get("status") == "out_of_scope":
                        continue
                    raise ValueError(
                        f"Ligne {number} : régénérer le rapport VCF avec le tri régional."
                    )
                if s.get("policy") != POLICY:
                    raise ValueError(f"Ligne {number} : barème incompatible.")
                if not s["eligible"]:
                    continue
                if mode is not None:
                    s = weight_counts(s, mode)
                context = r["context"]
                fields = (
                    r["variant"]["key"],
                    *(
                        context.get(key) or ""
                        for key in ("gene", "disease", "inheritance", "transcript")
                    ),
                    *(s[key] for key in FIELDS[5:]),
                )
                db.execute(insert_sql, fields)
        yield from (dict(row) for row in db.execute(RANKED))


def extra_candidate(row, baseline_size):
    return row["baseline_rank"] > baseline_size and (
        row["additional"] > 0 or row["tie_break"]
    )


def write_queue(rows, out, top, baseline_size, extra):
    if extra is None:
        selected = rows if top is None else islice(rows, top)
    else:

        def shortlist():
            added = 0
            for row in rows:
                if row["baseline_rank"] <= baseline_size:
                    yield row
                elif added < extra and extra_candidate(row, baseline_size):
                    added += 1
                    yield row

        selected = shortlist()
    names = ("review_rank", "baseline_rank", *FIELDS, "baseline_best")
    writer = csv.DictWriter(out, fieldnames=names, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(selected)


def measure(rows, truth, budgets, baseline_size):
    max_k = max(budgets)
    baseline_hits = set()
    initial_ranks = {}
    new_ranks = {}
    extra_ranks = {}
    n_extra = 0
    for row in rows:
        allele = row["allele"]
        if allele in truth:
            initial_ranks[allele] = row["baseline_rank"]
            new_ranks[allele] = row["review_rank"]
            if row["baseline_rank"] <= baseline_size:
                baseline_hits.add(allele)
        if n_extra < max_k and extra_candidate(row, baseline_size):
            n_extra += 1
            if allele in truth:
                extra_ranks[allele] = n_extra
    results = {}
    for k in budgets:
        baseline_complete = all(initial_ranks.get(a, math.inf) <= k for a in truth)
        ranked_complete = all(new_ranks.get(a, math.inf) <= k for a in truth)
        extra_hits = {a for a in truth if extra_ranks.get(a, math.inf) <= k}
        results[k] = (
            baseline_complete,
            ranked_complete,
            baseline_complete and not ranked_complete,
            ranked_complete and not baseline_complete,
            baseline_hits != truth and baseline_hits | extra_hits == truth,
            min(n_extra, k),
        )
    return results


def calibrate(manifest, open_report, budgets, baseline_size, mode="tie"):
    cases = json.loads(Path(manifest).read_text(encoding="utf-8-sig"))
    if not isinstance(cases, list) or not cases:
        raise ValueError("Liste non vide de dossiers résolus requise.")
    groups = {}
    seen = set()
    paths = set()
    for case in cases:
        if not isinstance(case, dict) or not all(
            isinstance(case.get(k), str) and case[k].strip()
            for k in ("case", "report", "assay")
        ):
            raise ValueError("Chaque dossier exige case, report et assay.")
        label = case["case"]
        path = (Path(manifest).parent / case["report"]).resolve()
        if label in seen or path in paths or case["assay"] not in ("exome", "genome"):
            raise ValueError("Dossier ou rapport dupliqué, ou type d’analyse inconnu.")
        seen.add(label)
        paths.add(path)
        keys = case.get("causal")
        if (
            not isinstance(keys, list)
            or not keys
            or not all(isinstance(k, str) for k in keys)
        ):
            raise ValueError("Un ou plusieurs allèles causaux sont requis.")
        truth = {Variant.parse(k).key for k in keys}
        with open_report(str(path)) as source, closing(ranked(source, mode)) as rows:
            result = measure(rows, truth, budgets, baseline_size)
        groups.setdefault(case["assay"], []).append(result)
    summary = {}
    for assay, cases in groups.items():
        stats = []
        for k in budgets:
            base, new, lost, gained, added, loads = zip(*(case[k] for case in cases))
            stats.append(
                {
                    "k": k,
                    "cases": len(cases),
                    "baseline_solved_at_k": sum(base),
                    "ranked_solved_at_k": sum(new),
                    "baseline_recall": sum(base) / len(cases),
                    "ranked_recall": sum(new) / len(cases),
                    "lost_at_k": sum(lost),
                    "gained_at_k": sum(gained),
                    "additional_solved": sum(added),
                    "additional_reviews": sum(loads),
                    "median_additional_reviews": statistics.median(loads),
                    "p90_additional_reviews": sorted(loads)[
                        math.ceil(0.9 * len(loads)) - 1
                    ],
                }
            )
        summary[assay] = stats
    return {
        "policy": POLICY,
        "counts_mode": mode,
        "baseline_size": baseline_size,
        "results": summary,
    }
