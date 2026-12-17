"""Replication on new solved SNVs from Phenopacket Store 0.1.28."""

import json
import zipfile

from catalogue.exome.masked import cases
from catalogue.exome.pair_trial import choose
from catalogue.exome.replay import site
from catalogue.exome.validation import NAMES, SHA, TARGETS, checked, read_labels

from .cohorts import PUBLIC, panels
from .common import pilot
from .exomes import verified

LATEST = "cfb9862b4bf8a3a681bbcc30325ff28f1b45518dcad115516fefe876fb154753"


def prior(path):
    used = {r["key"] for r in panels()} | {r["key"] for r in pilot()}
    for _, a, b in read_labels(checked(TARGETS, SHA)):
        used.update((a, b))
    papers = set()
    with zipfile.ZipFile(checked(path, PUBLIC["all_phenopackets.zip"])) as src:
        for name in src.namelist():
            if not name.endswith(".json"):
                continue
            row = json.loads(src.read(name))
            refs = row.get("metaData", {}).get("externalReferences", [])
            papers.update(
                r["id"] for r in refs if r.get("id", "").startswith("PMID:")
            )
            used.update(previous(row))
    return used, papers


def previous(row):
    for interp in row.get("interpretations", []):
        for i in interp.get("diagnosis", {}).get("genomicInterpretations", []):
            desc = i.get("variantInterpretation", {}).get(
                "variationDescriptor", {}
            )
            rec = desc.get("vcfRecord", {})
            if rec.get("genomeAssembly") in ("GRCh38", "hg38"):
                chrom = rec["chrom"].removeprefix("chr")
                yield (f"chr{chrom}:{rec['pos']}:{rec['ref']}:{rec['alt']}")


def external(study, old, new):
    verified(study)
    used, papers = prior(old)
    groups, occupied = backgrounds(study)
    groups["spikes"] = {}
    rows, collisions = [], 0
    for a, gt, gene, refs, _ in cases(checked(new, LATEST)):
        if a.kind != "SNV" or a.key in used or refs & papers:
            continue
        used.add(a.key)
        name = choose([a.key], occupied)
        if not name:
            collisions += 1
            continue
        case = dict(key=a.key, gene=gene, truth="P/LP", base=name)
        rows.append(dict(case, papers=sorted(refs)))
        groups["spikes"][a.key] = gt
    if not rows:
        raise ValueError("Aucun cas admissible.")
    return dict(cases=rows, groups=groups, collisions=collisions, source=LATEST)


def backgrounds(study):
    groups = {name: study["groups"][name] for name in NAMES}
    occupied = {name: set(map(site, group)) for name, group in groups.items()}
    return groups, occupied
