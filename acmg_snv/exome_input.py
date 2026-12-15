"""Patient and allele selection from a GRCh38 VCF."""

import math
import re
from dataclasses import dataclass

from .ann_reference import primary_chromosome
from .ann_vcf import csq_columns
from .vcf import _check_columns, _check_metadata, _fields


@dataclass(frozen=True)
class Allele:
    chrom: str
    pos: int
    ref: str
    alt: str

    @property
    def key(self):
        return f"chr{self.chrom}:{self.pos}:{self.ref}:{self.alt}"

    @property
    def kind(self):
        if not primary_chromosome(self.chrom):
            return "other"
        if not re.fullmatch("[ACGT]+", self.ref + self.alt):
            return "other"
        limit = 50 if len(self.ref) == len(self.alt) else 51
        if max(len(self.ref), len(self.alt)) > limit or self.ref == self.alt:
            return "other"
        if len(self.ref) == len(self.alt):
            return "SNV" if len(self.ref) == 1 else "MNV"
        return "indel"


def header(stream):
    csq = ()
    for n, line in enumerate(stream, 1):
        line = line.rstrip("\r\n")
        if n == 1 and not line.startswith("##fileformat=VCFv4."):
            raise ValueError("En-tête VCF version 4 attendu.")
        if line.startswith("##INFO=<ID=CSQ,"):
            csq = csq_columns(line)
        if line.startswith("##"):
            _check_metadata(line, n)
            continue
        _check_columns(line, n)
        return line.split("\t")[9:], csq, n
    raise ValueError("VCF sans en-tête.")


def family(samples, options):
    patient = options.get("sample") or (samples[0] if len(samples) == 1 else "")
    if samples and patient not in samples:
        raise ValueError("Sélectionnez le proposant du VCF.")
    parents = [options.get("father"), options.get("mother")]
    for line in (options.get("ped") or "").splitlines():
        if line.strip() and not line.startswith("#"):
            fields = line.split()
            if len(fields) < 6:
                raise ValueError("Le PED nécessite six colonnes.")
            if fields[1] == patient:
                parents = [x if x != "0" else "" for x in fields[2:4]]
                options.setdefault("sex", fields[4])
    ids = [x for x in [patient, *parents] if x]
    if len(set(ids)) != len(ids) or set(ids) - set(samples):
        raise ValueError("Parent absent du VCF ou identifiant dupliqué.")
    return [samples.index(x) + 9 if x else None for x in [patient, *parents]]


def number(value):
    if value in ("", None, "."):
        return None
    v = float(value)
    if not math.isfinite(v) or v < 0:
        raise ValueError("Mesure VCF invalide.")
    return v


def fraction(values, alt):
    depth = [number(v) for v in values.get("AD", ".").split(",")]
    if len(depth) > alt and None not in depth and sum(depth):
        return depth[alt] / sum(depth)


def read_call(row, index, alt):
    if index is None:
        return {}
    values = dict(zip(row[8].split(":"), row[index].split(":")))
    gt = values.get("GT", ".")
    copies = re.split("[/|]", gt)
    if any(
        v != "." and (not v.isdecimal() or int(v) > len(row[4].split(",")))
        for v in copies
    ):
        raise ValueError("Génotype incompatible avec les ALT.")
    return {
        "gt": gt,
        "copies": copies.count(str(alt)),
        "called": "." not in copies,
        "dp": number(values.get("DP")),
        "gq": number(values.get("GQ")),
        "vaf": fraction(values, alt),
        "ps": values.get("PS"),
        "index": alt,
        "callers": {k: v for k, v in values.items() if k.endswith("_GT")},
    }


def flags(call, filt, options):
    warnings = [] if filt in {".", "PASS"} else [filt]
    for key in ("dp", "gq"):
        value = call.get(key)
        if value is not None and value < options["min_" + key]:
            warnings.append(key.upper() + " faible")
    if len(set(call.get("callers", {}).values()) - {"./.", "."}) > 1:
        warnings.append("Génotypes discordants")
    if call.get("vaf") is not None and call["vaf"] < options["mosaic"]:
        warnings.append("Faible fraction allélique, mosaïque à vérifier")
    if call and not call["called"]:
        warnings.append("Génotype incomplet")
    return warnings


def alleles(stream, options, stats):
    samples, csq, n = header(stream)
    indexes = family(samples, options)
    for num, line in enumerate(stream, n + 1):
        row = _fields(line, 9 + len(samples) if samples else 8, num)
        chrom = primary_chromosome(row[0]) or row[0]
        for i, alt in enumerate(row[4].upper().split(","), 1):
            stats["alternatives"] += 1
            calls = [read_call(row, j, i) for j in indexes]
            if calls[0] and "," in row[4]:
                calls[0]["multi_record"] = num
            if calls[0] and not calls[0]["copies"]:
                cause = "absent" if calls[0]["called"] else "missing_gt"
                stats[cause] += 1
                continue
            allele = Allele(chrom, int(row[1]), row[3].upper(), alt)
            warnings = flags(calls[0], row[6], options)
            yield allele, calls, warnings, line, csq


def parse_options(settings):
    options = dict(settings)
    for key, default in [("min_dp", 10), ("min_gq", 20), ("mosaic", 0.2)]:
        options[key] = number(options.get(key, default))
        if options[key] is None:
            raise ValueError("Seuil manquant.")
    if options["mosaic"] > 1:
        raise ValueError("Fraction allélique supérieure à 1.")
    for key in ("hpo", "panel", "secondary"):
        tokens = re.split(r"[,\s]+", options.get(key, "").strip().upper())
        options[key] = set(filter(None, tokens))
    if any(not re.fullmatch("HP:[0-9]{7}", v) for v in options["hpo"]):
        raise ValueError("Format HPO attendu HP:0000000.")
    return options
