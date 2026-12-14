"""Experimental, indication-specific regional review priority, independent of ACMG points."""

import csv
import gzip
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .selection import CODING, SPLICE

POLICY = "regional-v1"
ALPORT = "https://doi.org/10.1038/s41431-021-00858-1"
ALPORT_MODES = {
    "MONDO:0008762": {"AR"},
    "MONDO:0007086": {"AD"},
    "MONDO:0010520": {"XL", "XLR", "XLD"},
    "MONDO:0957811": {"AR"},
    "MONDO:0018965": {"AD", "AR", "SEMIDOMINANT", "XL", "XLD", "XLR"},
}


@lru_cache(maxsize=1)
def collagen_sites():
    with gzip.open(
        Path(__file__).with_name("data") / "alport-screening.tsv.gz",
        "rt",
        encoding="utf-8",
    ) as file:
        return {(r["tx"], r["allele"]): r for r in csv.DictReader(file, delimiter="\t")}


def load_replications(path, atlas):
    """Only locally reviewed, disease-specific replicated intervals are accepted."""
    regions = defaultdict(list)
    if not path:
        return regions
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise ValueError("Liste de régions répliquées attendue.")  # noqa: TRY004 (malformed JSON input)
    for row in data:
        if not isinstance(row, dict) or not all(
            isinstance(row.get(k), str) and row[k].strip()
            for k in (
                "gene",
                "transcript",
                "protein",
                "disease",
                "inheritance",
                "reviewer",
                "release",
            )
        ):
            raise ValueError(
                "Identité, indication, relecteur et version requis pour une région répliquée."
            )
        a, b = row.get("start"), row.get("end")
        length = atlas.db.execute(
            "SELECT length(seq) FROM mane WHERE gene=? AND tx=? AND protein=?",
            (row["gene"], row["transcript"], row["protein"]),
        ).fetchone()
        sources = row.get("cohort_sources")
        if (
            not length
            or type(a) != int
            or type(b) != int
            or not 1 <= a <= b <= length[0]
            or row.get("independence_reviewed") is not True
            or not isinstance(sources, list)
            or not all(isinstance(s, str) and s.strip() for s in sources)
            or len({s.strip() for s in sources}) < 2
        ):
            raise ValueError(
                "Vérifier intervalle MANE et sources de deux cohortes indépendantes."
            )
        regions[
            row["gene"], row["transcript"], row["disease"], row["inheritance"]
        ].append(row)
    return regions


def signal(level, points, reason, source="", tie=False):
    return {
        "level": level,
        "points": points,
        "tie_break": tie,
        "reason": reason,
        "source": source,
    }


def regional_signal(report, replicated, pm1):
    obs = report.get("pm1_atlas") or {}
    ctx = report["context"]
    ann = report.get("annotation") or {}
    if pm1.get("status") == "applied" and pm1.get("origin") == "pm1_atlas":
        return signal("expert", 2, pm1["reason"], pm1["source"])
    if pm1.get("status") == "not_applicable":
        return signal("none", 0, pm1["reason"], pm1.get("source", ""))
    if (
        ann.get("consequence") != "missense_variant"
        or not obs.get("position")
        or report.get("vcep", {}).get("other_scopes")
        and not ctx.get("vcep_exclusion_reason")
    ):
        return signal("none", 0, "Aucun signal régional exploitable dans ce contexte.")
    gene, tx, pos = obs["gene"], obs["transcript"], obs["position"]
    disease = (report.get("gene_catalog") or {}).get("canonical_disease") or ctx.get(
        "disease"
    )
    mode = ctx.get("inheritance")
    for row in replicated.get((gene, tx, disease, mode), ()):
        if row["start"] <= pos <= row["end"]:
            return signal(
                "replicated",
                1,
                f"Enrichissement répliqué, {tx} résidus {row['start']}–{row['end']} · {row['release']}.",
                " | ".join(row["cohort_sources"]),
            )
    site = collagen_sites().get((tx, report["variant"]["key"]))
    if (
        site
        and site["gene"] == gene
        and site["protein"] == obs["protein"]
        and pos == int(site["pos"])
        and obs["ref"] == "G"
        and obs["alt"] == site["alt"]
        and mode in ALPORT_MODES.get(disease, ())
        and ((gene == "COL4A5") == (mode in ("XL", "XLR", "XLD")))
    ):
        nearby = min(pos - int(site["start"]), int(site["end"]) - pos) <= 2
        reason = f"Gly{pos}, premier résidu du triplet {site['triplet']}, segment collagénique {site['start']}–{site['end']}."
        if nearby:
            return signal(
                "boundary", 0, reason + " Triplet en bordure, à examiner.", ALPORT, True
            )
        return signal("motif", 1, reason, ALPORT)
    for f in obs["features"]:
        n = f["clinvar"]
        if n["region_plp"] >= 5 and n["region_blb"] == 0:
            return signal(
                "regional_counts",
                0,
                f"{f['note'] or f['kind']} ({f['start']}–{f['end']}) : {n['region_plp']} P/LP et 0 B/LB ; "
                f"hors région {n['outside_plp']} P/LP et {n['outside_blb']} B/LB. Concentration exploratoire.",
                f"UniProt {f['uniprot']} · ClinVar, allèle interrogé retiré",
                True,
            )
    return signal("none", 0, "Aucun signal régional retenu par le barème de dépistage.")


COUNT_MODES = ("off", "tie", "point")


def counts_mode(value):
    if value not in COUNT_MODES:
        raise ValueError("screening_counts requiert off, tie ou point.")
    return value


def weight_counts(result, mode):
    """Replay the same observed signal under an alternative screening policy."""
    result = dict(result, counts_mode=counts_mode(mode))
    if result["level"] == "regional_counts":
        point = int(mode == "point")
        extra = 0 if result["pm1_counted"] else point
        result.update(
            points=point,
            additional=extra,
            rank_score=(result["baseline"] or 0) + extra,
            tie_break=mode == "tie" and not result["pm1_counted"],
        )
    return result


def screening(report, replicated, mode="tie"):
    pm1 = next((c for c in report["criteria"] if c["code"] == "PM1"), {})
    result = regional_signal(report, replicated, pm1)
    # A regional clinical score already in the baseline must not buy another rank increase.
    baseline = report.get("score")
    counted = (
        baseline is not None
        and pm1.get("status") == "applied"
        and bool(pm1.get("points"))
    )
    additional = 0 if counted else result["points"]
    eligible = (
        report.get("status") not in {"out_of_scope", "needs_context"}
        and bool(report.get("annotation"))
        and (
            baseline is not None
            or result["level"] != "none"
            or (report.get("annotation") or {}).get("consequence") in (CODING | SPLICE)
        )
        and not (
            (report.get("vcep") or {}).get("other_scopes")
            and not report["context"].get("vcep_exclusion_reason")
        )
    )
    if report.get("classification") in {"B", "LB"} or report.get(
        "provisional_classification"
    ) in {"B", "LB"}:
        eligible = False
    return weight_counts(
        dict(
            result,
            policy=POLICY,
            pm1_counted=counted,
            baseline=baseline,
            additional=additional,
            rank_score=(baseline or 0) + additional,
            eligible=eligible,
            tie_break=result["tie_break"] and not counted,
        ),
        mode,
    )
