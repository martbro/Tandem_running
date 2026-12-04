"""Offline transcript-specific PM1 review. Only pinned ClinGen rules can award points."""

import math
import re
from pathlib import Path

from .annotations import readonly_db
from .model import STRENGTHS
from .rule_comparison import protein
from .rule_prediction import splice_effect_predicted

DATABASE = Path(__file__).with_name("data") / "pm1-atlas.sqlite"


def counts(local_p, local_b, total_p, total_b):
    other_p, other_b = total_p - local_p, total_b - local_b
    values = dict(
        region_plp=local_p, region_blb=local_b, outside_plp=other_p, outside_blb=other_b
    )
    if min(local_p, local_b, other_p, other_b) >= 5:
        odds = local_p * other_b / (local_b * other_p)
        width = 1.96 * math.sqrt(
            sum(1 / n for n in (local_p, local_b, other_p, other_b))
        )
        values.update(
            odds_ratio=odds,
            approximate_ci95=[odds * math.exp(-width), odds * math.exp(width)],
        )
    return values


class PM1Atlas:
    def __init__(self):
        self.db = readonly_db(DATABASE)

    def close(self):
        self.db.close()

    def observations(self, ann, ctx, key):
        gene = ctx.get("gene") or ann.get("gene")
        tx = ctx.get("transcript") or ann.get("transcript")
        result = {"gene": gene, "transcript": tx, "features": []}
        nc = self.db.execute(
            "SELECT gene,hgvs,variation_id,significance FROM noncoding WHERE allele=?",
            (key,),
        )
        result["noncoding_clinvar"] = [
            dict(gene=g, hgvs=h, variation_id=i, clinical_group=c)
            for g, h, i, c in nc
            if not gene or g == gene
        ]
        hgvs = re.search(
            r"(?:^|:)([cn]\.)(-?\d+)[ACGT]>[ACGT]$", ann.get("hgvsc") or ""
        )
        if gene and hgvs:
            query = """SELECT start,end,spec,note FROM regulatory WHERE gene=? AND tx=? AND hgvs_type=?
                       AND ? BETWEEN start AND end"""
            result["regulatory_candidates"] = [
                dict(start=a, end=b, spec=k, note=n)
                for a, b, k, n in self.db.execute(
                    query, (gene, tx, hgvs[1], int(hgvs[2]))
                )
            ]
        aa = protein(ann)
        if (
            not aa
            or not tx
            or not gene
            or ann.get("gene") not in (None, "", gene)
            or ann.get("transcript") not in (None, "", tx)
            or ann.get("key") not in (None, "", key)
        ):
            return result
        ref, pos, alt = aa
        record = self.db.execute(
            "SELECT protein,substr(seq,?,1) FROM mane WHERE tx=? AND gene=?",
            (pos, tx, gene),
        ).fetchone()
        if not record or record[1] != ref:
            return result
        prefix = str(ann.get("hgvsp") or "").partition(":")[0]
        if prefix.startswith("NP_") and prefix != record[0]:
            return result
        result.update(protein=record[0], position=pos, ref=ref, alt=alt)
        parallels = """SELECT m.gene,p.source_tx,p.source_pos,p.homology_id,p.motif,c.variation_id,c.allele,c.phenotypes
                        FROM paralog p JOIN mane m ON m.tx=p.source_tx JOIN clinical c ON c.tx=p.source_tx
                        AND c.pos=p.source_pos AND c.significance='P' WHERE p.tx=? AND p.pos=?
                        ORDER BY m.gene,c.variation_id"""
        result["paralog_candidates"] = [
            dict(
                gene=g,
                tx=t,
                pos=i,
                homology_id=h,
                window=w,
                variation_id=v,
                allele=a,
                phenotypes=d,
            )
            for g, t, i, h, w, v, a, d in self.db.execute(parallels, (tx, pos))
        ]
        own = self.db.execute(
            "SELECT significance,pos FROM clinical WHERE tx=? AND allele=?", (tx, key)
        ).fetchone()
        total = self.db.execute(
            "SELECT p,b FROM total WHERE tx=?", (tx,)
        ).fetchone() or (0, 0)
        query = """SELECT f.uniprot,f.kind,f.start,f.end,f.note,f.evidence,r.p,r.b
                     FROM feature f JOIN regional r ON f.rowid=r.feature_id
                    WHERE f.gene=? AND r.tx=? AND f.start<=? AND f.end>=? ORDER BY f.start,f.end,f.kind"""
        for acc, kind, start, end, note, evidence, p, b in self.db.execute(
            query, (gene, tx, pos, pos)
        ):
            own_p = int(own is not None and own[0] == "P")
            own_b = int(own is not None and own[0] == "B")
            in_region = own is not None and start <= own[1] <= end
            result["features"].append(
                dict(
                    uniprot=acc,
                    kind=kind,
                    start=start,
                    end=end,
                    note=note,
                    evidence=evidence,
                    clinvar=counts(
                        p - own_p * in_region,
                        b - own_b * in_region,
                        total[0] - own_p,
                        total[1] - own_b,
                    ),
                )
            )
        return result

    def evaluate(self, report, ann, rows, allowed):
        ctx = report["context"]
        observation = self.observations(ann, ctx, report["variant"]["key"])
        report["pm1_atlas"] = observation
        row = rows["PM1"]
        if row["status"] != "not_evaluable":
            return
        guides = [
            g
            for g in report["vcep"]["guidance"]
            if g["exact"]
            and (
                not ctx.get("vcep_specification")
                or ctx["vcep_specification"] == g["key"]
            )
        ]
        if len(guides) != 1:
            row["reason"] = (
                "Aucune règle régionale PM1 exécutable univoque pour cette indication. Examiner les preuves disponibles."
            )
            return
        guide = guides[0]
        gene, tx = observation["gene"], observation["transcript"]
        identity = (
            gene,
            guide["key"],
            guide["rule_set"],
            guide.get("detail_sha256", ""),
        )
        scope = self.db.execute(
            "SELECT status FROM scope WHERE gene=? AND spec=? AND rule_set=? AND digest=? AND disease=?",
            (*identity, guide["disease"]),
        ).fetchone()
        if not scope:
            return
        row["source"] = guide["source"]
        if scope[0] == "excluded":
            row.update(
                status="not_applicable",
                reason=f"PM1 exclu par le panel dans {guide['key']}.",
            )
            return
        if scope[0] == "no_gene_rule":
            row.update(
                status="not_applicable",
                reason=f"Aucune région PM1 définie pour {gene} dans {guide['key']}.",
            )
            return
        if (
            ann.get("consequence") != "missense_variant"
            or "position" not in observation
        ):
            row["reason"] = (
                "Vérifier la conséquence, le transcrit versionné et le résidu de référence ; les règles protéiques de l’atlas couvrent les faux-sens."
            )
            return
        splice_terms = str(
            ann.get("all_consequences") or ann.get("consequence")
        ).lower()
        if (
            "splice" in splice_terms
            or splice_effect_predicted(ann)
            or (ann.get("lof") or {}).get("rna_confirmed")
            or rows["PVS1"]["status"] == "applied"
        ):
            row["reason"] = (
                "Effet d’épissage à examiner ou PVS1 retenu. Cotation régionale PM1 suspendue."
            )
            return
        query = """SELECT aa,start,end,strength,complete FROM region WHERE gene=? AND spec=? AND rule_set=?
                     AND digest=? AND mode=? AND tx=?"""
        regions = self.db.execute(query, (*identity, ctx["inheritance"], tx)).fetchall()
        pos, ref = observation["position"], observation["ref"]
        candidates = [
            r for r in regions if r[1] <= pos <= r[2] and (not r[0] or r[0] == ref)
        ]
        allele = self.db.execute(
            "SELECT pos,refaa,altaa FROM allele_map WHERE tx=? AND allele=?",
            (tx, report["variant"]["key"]),
        ).fetchone()
        if (candidates or allele) and (
            not allele or tuple(allele) != (pos, ref, observation["alt"])
        ):
            row["reason"] = (
                "La substitution génomique GRCh38 ne confirme pas le changement protéique à ce site."
            )
            return
        if not candidates:
            if regions and all(r[4] for r in regions):
                row.update(
                    status="not_met",
                    reason=f"{tx}, {ref}{pos} : hors des résidus ou intervalles faux-sens définis par {guide['key']}.",
                )
            else:
                row["reason"] = (
                    "Aucune correspondance exécutable vérifiée pour ce transcrit et cette indication. Consulter le texte PM1 du panel."
                )
            return
        aa, start, end, level, _ = max(candidates, key=lambda r: STRENGTHS[r[3]])
        if not allowed("PM1", level) or any(
            rows[c]["status"] == "applied" for c in ("PM5", "PP2")
        ):
            row["reason"] = (
                "Région PM1 reconnue. Vérifier la force permise et l’indépendance avec les autres critères."
            )
            return
        row.update(
            status="applied",
            strength=level,
            origin="pm1_atlas",
            reason=f"{gene} {tx}, {ref}{pos}{observation['alt']} : correspondance avec {aa}{start}–{end} dans {guide['key']} ({ctx['inheritance']}).",
            evidence_ids=[f"PM1:{guide['key']}:{gene}:{tx}:{start}-{end}"],
        )
