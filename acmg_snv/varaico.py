"""Offline, allele-specific literature backlinks from the official Varaico GRCh38 VCF."""

import gzip
import hashlib
import io
import json
import os
import re
import sqlite3
import tempfile
import zlib
from collections import defaultdict
from datetime import date
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

from .annotations import readonly_db
from .model import CHROMOSOMES

DEFAULT_DB = Path(__file__).with_name("data") / "varaico-hg38.sqlite"
APPLICATION_ID = 0x56415241
WINDOW = 4096
SOURCE = "https://varaico.com/downloads"
# Article types to look for, never assertions about the content of a cited paper.
LEADS = {
    "PS2": "Cas de novo avec filiation confirmée",
    "PM6": "Cas de novo présumé",
    "PP1": "Coségrégation familiale",
    "BS4": "Non-ségrégation informative",
    "PS3": "Essai fonctionnel délétère validé",
    "BS3": "Essai fonctionnel normal validé",
    "PS4": "Cas indépendants ou enrichissement cas–témoins",
    "PM3": "Observations en trans",
    "PVS1": "Étude ARN ou observation documentant la perte de fonction",
}


def backlink(info, chrom, pos, ref, alt):
    urls = [x[4:] for x in info.split(";") if x.startswith("URL=")]
    if len(urls) != 1:
        raise ValueError("INFO/URL absent ou dupliqué.")
    url = urls[0]
    parsed = urlsplit(url)
    if parsed.scheme != "https" or parsed.netloc != "varaico.com":
        raise ValueError("Le lien doit pointer vers https://varaico.com.")
    query = parse_qs(parsed.query)
    expected = {"assembly": "hg38", "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
    if any(query.get(k) != [v] for k, v in expected.items()):
        raise ValueError("Discordance entre le lien Varaico et l’allèle GRCh38.")
    genes = query.get("gene", [""])
    if len(genes) != 1:
        raise ValueError("Gène ambigu dans le lien Varaico.")
    return genes[0], url


def populate(db, stream):
    db.execute(
        "CREATE TABLE blocks(chrom TEXT, bin INTEGER, payload BLOB,"
        " PRIMARY KEY(chrom,bin)) WITHOUT ROWID"
    )
    db.execute("CREATE TABLE metadata(payload TEXT NOT NULL)")
    build = source = url_header = columns = False
    current = None
    block = defaultdict(list)
    total = retained = 0

    def flush():
        if block:
            data = json.dumps(block, ensure_ascii=False, separators=(",", ":")).encode()
            db.execute("INSERT INTO blocks VALUES(?,?,?)", (*current, zlib.compress(data)))
            block.clear()

    for number, line in enumerate(stream, 1):
        line = line.rstrip("\r\n")
        if not columns:
            if line.startswith("##reference="):
                if line.partition("=")[2] not in {"hg38", "GRCh38"}:
                    raise ValueError("Télécharger l’export Varaico GRCh38/hg38.")
                build = True
            elif line == "##source=Varaico":
                source = True
            elif line.startswith("##INFO=<ID=URL,"):
                url_header = True
            elif line.startswith("#CHROM\t"):
                if not (build and source and url_header) or line.split("\t")[:8] != [
                    "#CHROM",
                    "POS",
                    "ID",
                    "REF",
                    "ALT",
                    "QUAL",
                    "FILTER",
                    "INFO",
                ]:
                    raise ValueError("En-tête VCF Varaico GRCh38 incomplet.")
                columns = True
            elif not line.startswith("##"):
                raise ValueError("En-tête VCF Varaico attendu.")
            continue
        fields = line.split("\t")
        if (
            len(fields) < 8
            or not fields[1].isascii()
            or not fields[1].isdecimal()
            or int(fields[1]) < 1
        ):
            raise ValueError(f"Ligne VCF invalide ({number}).")
        chrom, pos, _, ref, alt = fields[:5]
        total += 1
        name = chrom.removeprefix("chr")
        if (
            name not in CHROMOSOMES
            or not re.fullmatch("[ACGT]", ref)
            or not re.fullmatch("[ACGT]", alt)
            or ref == alt
        ):
            continue
        try:
            link = backlink(fields[7], chrom, pos, ref, alt)
        except ValueError as exc:
            raise ValueError(f"Ligne {number} : {exc}") from exc
        slot = (name, int(pos) // WINDOW)
        if current != slot:
            flush()
            current = slot
        key = f"{pos}:{ref}:{alt}"
        if link not in block[key]:
            block[key].append(link)
            retained += 1
    flush()
    if not retained:
        raise ValueError("Aucun SNV nucléaire Varaico GRCh38 importé.")
    return total, retained


def update_varaico(input_path, output=DEFAULT_DB, release=None):
    """Build and validate a snapshot beside its destination, then atomically publish it."""
    path, target = Path(input_path), Path(output)
    if path.resolve() == target.resolve():
        raise ValueError("Le VCF et l’index doivent être deux fichiers distincts.")
    if target.exists():
        existing = readonly_db(target)
        try:
            if existing.execute("PRAGMA application_id").fetchone()[0] != APPLICATION_ID:
                raise ValueError(f"Destination déjà occupée par un autre fichier : {target}")
        finally:
            existing.close()
    with tempfile.NamedTemporaryFile(dir=target.parent, prefix=".varaico-", delete=False) as tmp:
        staged = Path(tmp.name)
    try:
        db = sqlite3.connect(staged)
        try:
            with path.open("rb") as raw, db:
                original = os.fstat(raw.fileno())
                digest = hashlib.sha256()
                for chunk in iter(lambda: raw.read(1024 * 1024), b""):
                    digest.update(chunk)
                checksum = digest.hexdigest()
                raw.seek(0)
                compressed = raw.read(2) == b"\x1f\x8b"
                raw.seek(0)
                binary = gzip.GzipFile(fileobj=raw) if compressed else raw
                with io.TextIOWrapper(binary, encoding="utf-8-sig") as src:
                    db.execute(f"PRAGMA application_id={APPLICATION_ID}")
                    total, retained = populate(db, src)
                    final = os.fstat(raw.fileno())
                    if (original.st_mtime_ns, original.st_size) != (
                        final.st_mtime_ns,
                        final.st_size,
                    ):
                        raise ValueError(
                            "Le VCF a changé pendant l’import. Relancez la mise à jour."
                        )
                meta = {
                    "source": SOURCE,
                    "assembly": "GRCh38",
                    "sha256": checksum,
                    "release": release or checksum[:12],
                    "imported": date.today().isoformat(),
                    "vcf_records": total,
                    "snv_links": retained,
                }
                db.execute("INSERT INTO metadata VALUES(?)", (json.dumps(meta),))
        finally:
            db.close()
        os.replace(staged, target)
        return meta
    finally:
        staged.unlink(missing_ok=True)


class LiteratureIndex:
    def __init__(self, path):
        self.db = readonly_db(path)
        self.snapshot = json.loads(self.db.execute("SELECT payload FROM metadata").fetchone()[0])

    def lookup(self, variant):
        row = self.db.execute(
            "SELECT payload FROM blocks WHERE chrom=? AND bin=?",
            (variant.chrom, variant.pos // WINDOW),
        ).fetchone()
        key = f"{variant.pos}:{variant.ref}:{variant.alt}"
        links = json.loads(zlib.decompress(row[0])).get(key, []) if row else []
        return {
            "variant": variant.key,
            "snapshot": self.snapshot,
            "indexed": bool(links),
            "links": [{"gene": gene, "url": url} for gene, url in links],
        }

    def close(self):
        self.db.close()


def reviewed_codes(record, context):
    """Associate a reviewed article with the kinds of observation actually entered."""
    codes = defaultdict(set)
    identifier = record["evidence_id"]
    if "evaluation" in record:
        codes[record["evaluation"]["code"]].add(identifier)
    if "functional_ps3" in record:
        codes["PS3"].add(identifier)
    if "lof" in record:
        for code in ("PVS1", "PM4"):
            codes[code].add(identifier)
    family = record.get("family", {})
    for case in family.get("denovo", []):
        if case not in (context.get("denovo") or []):
            continue
        for code in ("PS2", "PM6"):
            codes[code].add("denovo:" + case["case_id"])
    for case in family.get("phase", []):
        if case in (context.get("phase") or []):
            codes["PM3"].add("biallelic:" + case["family_id"])
    segregation = family.get("segregation_evidence")
    clinical = context.get("segregation_evidence")
    families = segregation.get("families") if isinstance(segregation, dict) else None
    for case in families or []:
        if (
            isinstance(case, dict)
            and case.get("family_id")
            and isinstance(clinical, dict)
            and case in (clinical.get("families") or [])
        ):
            codes["PP1"].add("segregation:" + case["family_id"])
    return codes


def annotate_report(report, literature):
    report["varaico"] = literature
    ctx = report["context"]
    matched = [
        link["url"] for link in literature["links"]
        if link["gene"] and link["gene"].upper() == ctx.get("gene", "").upper()
    ]
    articles = defaultdict(list)
    for record in report.get("local_evidence", []):
        if record.get("pmid"):
            for code, ids in reviewed_codes(record, ctx).items():
                articles[code].append((record, ids))
    consequence = (report.get("annotation") or {}).get("consequence", "")
    for criterion in report["criteria"]:
        code = criterion["code"]
        refs = []
        for record, ids in articles[code]:
            used = criterion["status"] == "applied" and bool(
                ids.intersection(criterion["evidence_ids"])
            )
            refs.append(
                {
                    "pmid": str(record["pmid"]),
                    "source": record["source"],
                    "evidence_id": record["evidence_id"],
                    "used": used,
                }
            )
        facts = report.get("precomputed_variables", {})
        if criterion.get("origin") == "precomputed" and facts.get("study_url") in (criterion.get("source") or "").split(" | "):
            for identifier in criterion["evidence_ids"]:
                refs.append({"pmid": facts["study"].split(":")[1], "source": facts["study_url"],
                             "evidence_id": identifier, "used": criterion["status"] == "applied"})
        if refs:
            criterion["reviewed_publications"] = refs
        if not matched or criterion["status"] == "not_applicable":
            continue
        lead = LEADS.get(code)
        if code == "PM3" and ctx.get("inheritance") not in {"AR", "XLR"}:
            lead = None
        if (
            code == "PVS1"
            and "splice" not in consequence
            and consequence not in {"stop_gained", "start_lost", "stop_lost"}
        ):
            lead = None
        if lead or refs:
            criterion["varaico"] = {
                "urls": matched,
                "observation_to_check": lead,
                "indexed_variant": True,
            }
