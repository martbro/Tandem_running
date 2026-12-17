"""Freeze VUS predictions before a later public expert review."""

from datetime import datetime

from catalogue.exome.validation import checked, digest

from .cohorts import PUBLIC, clinical, panels, records, sample
from .common import now, read, save

REVIEW = "criteria_provided,_multiple_submitters,_no_conflicts"


def candidates(path):
    for record in records(checked(path, PUBLIC["clinvar.vcf.gz"])):
        if (
            record[1].kind != "SNV"
            or "CLNSIG=Uncertain_significance;" not in record[-1]
        ):
            continue
        row = clinical(*record, review=REVIEW)
        if (
            row
            and row["truth"] == "VUS"
            and row["effect"] == "missense_variant"
        ):
            yield row


def baseline(path, limit):
    return sample(candidates(path), {r["key"] for r in panels()}, limit)


def seal(folder, solo=False):
    refs = read(folder / "references.json")
    if not refs or any(r["truth"] != "VUS" for r in refs):
        raise ValueError("Cohorte prospective VUS requise.")
    hashes = {}
    names = ["references", "tandem"] + ([] if solo else ["genebe"])
    for name in names:
        path = folder / f"{name}.json"
        if name != "references":
            doc = read(path)
            if doc["tool"].lower() != name or doc["build"] != "GRCh38":
                raise ValueError("Moteur ou assemblage incompatible.")
            if set(doc["calls"]) != {r["key"] for r in refs}:
                raise ValueError("Prédictions incomplètes.")
        hashes[name] = digest(path)
    file = "tandem-freeze.json" if solo else "freeze.json"
    save(folder / file, dict(created=now(), hashes=hashes))


def followup(folder, path, solo=False):
    file = "tandem-freeze.json" if solo else "freeze.json"
    frozen = read(folder / file)
    expected = {"references", "tandem"} | (set() if solo else {"genebe"})
    if set(frozen["hashes"]) != expected:
        raise ValueError("Gel incomplet.")
    for name, sha in frozen["hashes"].items():
        checked(folder / f"{name}.json", sha)
    cutoff = datetime.fromisoformat(frozen["created"]).date()
    refs = read(folder / "references.json")
    index = {r["key"]: r for r in refs}
    found = []
    for record in records(path):
        if record[1].key not in index:
            continue
        row = clinical(*record)
        if not row or row["gene"] != index[row["key"]]["gene"]:
            continue
        if datetime.strptime(row["date"], "%Y-%m-%d").date() <= cutoff:
            raise ValueError("Instantané antérieur ou égal au gel.")
        found.append(row)
    if not found or len({r["key"] for r in found}) != len(found):
        raise ValueError("Aucune réévaluation experte ou doublon.")
    return found


def available(folder, refs):
    """Freeze a complete paired prefix without changing the planned series."""
    from .common import fingerprint, keys, snapshot
    from .genebe import collect

    second = collect(keys(refs), folder / "cache", offline=True)
    inputs = second["calls"]
    if len(inputs) >= len(refs):
        raise ValueError("Série complète. Utiliser freeze sans --available.")
    first = read(folder / "tandem.json")
    calls = {k: first["calls"][k] for k in inputs}
    reduced = snapshot(first["tool"], inputs, calls, source=fingerprint(first))
    kept = [r for r in refs if r["key"] in inputs]
    out = folder / f"paired-{len(kept)}"
    out.mkdir()
    save(out / "references.json", kept)
    save(out / "tandem.json", reduced)
    save(out / "genebe.json", second)
    seal(out)


def is_followup(refs):
    return (
        isinstance(refs, list)
        and refs
        and all(r.get("truth") == "VUS" for r in refs)
    )
