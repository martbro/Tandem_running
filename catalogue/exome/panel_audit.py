"""Measure rule coverage against archived ClinGen assertions by indication."""

import json
from collections import Counter, defaultdict
from contextlib import closing

from acmg_snv.engine import Classifier
from acmg_snv.exome_mechanism import profiles
from acmg_snv.exome_discordance import DEFAULT, codes
from acmg_snv.model import Variant


def compare(report, record, results):
    met = dict(codes(record["reported_met"]))
    negative = dict(codes(record["reported_not_met"]))
    for row in (r for r in report["criteria"] if r["code"] in DEFAULT):
        code = row["code"]
        counter = results[code]
        if code in met:
            counter["reported"] += 1
            if row.get("comparator_candidates"):
                counter["candidate"] += 1
        if row.get("proposed_strength"):
            counter["suspended"] += 1
            if code in negative:
                counter["veto_negative"] += 1
            if code in met and met[code] != row["proposed_strength"]:
                counter["veto_strength"] += 1
        if row["status"] != "applied":
            continue
        counter["proposed"] += 1
        if code in met:
            key = "same" if met[code] == row["strength"] else "different"
        else:
            key = "reported_not_met" if code in negative else "unreported"
        counter[key] += 1


def run(engine):
    results = defaultdict(Counter)
    sql = """SELECT allele,payload FROM expert
             WHERE gene=? AND disease=? AND mode=? ORDER BY allele"""
    total = 0
    for gene, disease, mode, tx in profiles():
        ctx = dict(gene=gene, disease=disease, inheritance=mode, transcript=tx)
        scope = gene, disease.lower(), mode
        for key, raw in engine.experts.execute(sql, scope):
            v = Variant.parse(key)
            if not engine.panel.interval(v.chrom, v.pos):
                continue
            report = engine.classify(v, ctx)
            if not report.get("mechanism_profile"):
                continue
            total += 1
            compare(report, json.loads(raw), results)
    return dict(records=total, criteria=results)


if __name__ == "__main__":
    with closing(Classifier()) as engine:
        if engine.resources:
            raise ValueError("Utiliser le kit seul.")
        print(json.dumps(run(engine), indent=2))
