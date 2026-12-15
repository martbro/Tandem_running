"""Blind both background and spike-ins to allele-level clinical assertions."""

import argparse
import hashlib
import json
import sqlite3
import sys
import zipfile
from contextlib import closing
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from acmg_snv.ann_reference import primary_chromosome
from acmg_snv.engine import Classifier, clinical_scopes
from acmg_snv.exome import analyze
from acmg_snv.exome_data import Research
from acmg_snv.exome_effects import extended_report
from acmg_snv.exome_input import Allele
from catalogue.exome.benchmark import background, coding, intervals


class MaskedResources(Research):
    def lookup(self, key):
        return {"common": key in self.common, "internal": None, "public": []}


class Blind(Classifier):
    """Use only the portable transcript and gene-level context for effects."""

    def classify(self, variant, *args, **kwargs):
        rows = self.panel_mane.lookup(variant)
        reports = []
        for ann in rows:
            scopes = clinical_scopes([ann], self.evidence, include_all=True)
            for ctx in scopes:
                reports.append(extended_report(self, ann, ctx))
        return {"disease_reports": reports}


def causal(packet):
    interpretations = packet.get("interpretations", [])
    if len(interpretations) != 1:
        return
    case = interpretations[0]
    items = case.get("diagnosis", {}).get("genomicInterpretations", [])
    if case.get("progressStatus") != "SOLVED" or len(items) != 1:
        return
    if items[0].get("interpretationStatus") != "CAUSATIVE":
        return
    call = items[0].get("variantInterpretation", {})
    label = call.get("acmgPathogenicityClassification")
    if label in {"PATHOGENIC", "LIKELY_PATHOGENIC"}:
        return call.get("variationDescriptor")


def parse(desc, index):
    r = desc.get("vcfRecord", {})
    if r.get("genomeAssembly") not in {"GRCh38", "hg38"}:
        return
    chrom = primary_chromosome(r.get("chrom", ""))
    if not chrom or not chrom.isdigit():
        return
    try:
        v = Allele(chrom, int(r["pos"]), r["ref"].upper(), r["alt"].upper())
    except (ValueError, TypeError, KeyError):
        return
    state = desc.get("allelicState", {}).get("label")
    gt = {"heterozygous": "0/1", "homozygous": "1/1"}.get(state)
    if gt and v.kind != "other" and coding(index, chrom, v.pos):
        return v, gt


def cases(path):
    index = intervals()
    with zipfile.ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            if not name.endswith(".json"):
                continue
            p = json.loads(archive.read(name))
            desc = causal(p)
            parsed = parse(desc, index) if desc else None
            if not parsed:
                continue
            gene = desc.get("geneContext", {}).get("symbol")
            refs = p.get("metaData", {}).get("externalReferences", [])
            pubs = {
                x["id"] for x in refs if x.get("id", "").startswith("PMID:")
            }
            terms = {
                x["type"]["id"]
                for x in p.get("phenotypicFeatures", [])
                if not x.get("excluded") and x.get("type", {}).get("id")
            }
            if gene and pubs:
                yield *parsed, gene, pubs, sorted(terms)


def heldout(path, dev):
    initial = {x.split()[0] for x in dev.read_text().splitlines()}
    rows = list(cases(path))
    genes, papers = set(), set()
    for a, _, gene, refs, _ in rows:
        if a.key in initial:
            genes.add(gene)
            papers.update(refs)
    unique = {}
    for a, gt, gene, refs, hpo in rows:
        if a.key in initial or gene in genes or papers & refs:
            continue
        unique.setdefault(a.key, (a, gt, gene, sorted(refs), hpo))
    return unique


def inputs(folder, packets, dev):
    rows = heldout(packets, dev)
    write_vcf(folder, rows)
    save_labels(folder, rows)


def write_vcf(folder, rows):
    with (folder / "spikes.vcf").open("w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCASE\n"
        )
        for a, gt, _, _, _ in rows.values():
            fields = [
                a.chrom,
                str(a.pos),
                ".",
                a.ref,
                a.alt,
                ".",
                "PASS",
                ".",
                "GT",
                gt,
            ]
            out.write("\t".join(fields) + "\n")


def save_labels(folder, rows):
    labels = {
        k: [a.kind, gt, gene, pubs, terms]
        for k, (a, gt, gene, pubs, terms) in rows.items()
    }
    (folder / "labels.json").write_text(json.dumps(labels))
    print("Cibles distinctes", len(labels))


def cache(path, folder, resources):
    name = path.name.split(".")[0]
    if (folder / (name + ".db")).exists():
        raise ValueError(f"Cache déjà présent pour {name}.")
    with (
        closing(Blind()) as engine,
        path.open() as stream,
        closing(sqlite3.connect(folder / (name + ".db"))) as db,
    ):
        if engine.resources or engine.evidence.db:
            raise ValueError("Évaluation masquée avec le kit sans manifeste.")
        stats = analyze(
            db,
            engine,
            stream,
            {"directory": resources},
            provider=MaskedResources,
        )
    stats["alpha_sha256"] = alpha_hash(resources)
    (folder / (name + ".json")).write_text(json.dumps(stats))
    print(name, stats.get("alternatives"), stats.get("unprojected"))


def alpha_hash(resources):
    path = resources / "alpha.sqlite"
    if path.exists():
        with path.open("rb") as f:
            return hashlib.file_digest(f, "sha256").hexdigest()


def prepare_giab(paths, folder, resources):
    index = intervals()
    for path in paths:
        name = path.name.split("_")[0].split(".")[0]
        dest = folder / (name + ".coding.vcf")
        if dest.exists():
            raise ValueError(f"Fond déjà présent : {name}")
        background(path, index, dest)
        cache(dest, folder, resources)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--packets", type=Path)
    p.add_argument("--dev", type=Path)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--giab", type=Path, nargs="+")
    p.add_argument("--coding", type=Path, nargs="+")
    args = p.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    if args.packets and not args.dev:
        p.error("--dev est requis avec --packets")
    if args.giab:
        prepare_giab(args.giab, args.folder, args.directory)
    if args.packets:
        if (args.folder / "spikes.db").exists():
            p.error("Utiliser un nouveau dossier pour les cibles.")
        inputs(args.folder, args.packets, args.dev)
        cache(args.folder / "spikes.vcf", args.folder, args.directory)
    for path in args.coding or []:
        cache(path, args.folder, args.directory)
