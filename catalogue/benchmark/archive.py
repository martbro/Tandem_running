"""Publish only aggregate metrics and fingerprints, never service responses."""

import argparse
from pathlib import Path

from .common import read, save
from .public import PUBLIC


def aggregate(folder, series):
    data = read(folder / series / "compare/resultats.json")
    if data["cohort"] != PUBLIC[series] or len(data["sources"]) != 2:
        raise ValueError(f"Série incomplète ou modifiée {series}.")
    for item in data["sources"]:
        meta = item["resources"]
        for log in meta.get("logs", {}).values():
            log.pop("details", None)
            log.pop("exploratory", None)
        batches = meta.pop("batches", [])
        if batches:
            dates = [entry[0] for entry in batches]
            meta["period"] = [min(dates), max(dates)]
    return data


def archive(folder, output):
    output.mkdir(exist_ok=False)
    for name in ("pilot", "clingen", "clinvar", "exome", "external"):
        save(output / f"{name}.json", aggregate(folder, name))
    for file in sorted((folder / "prospective").rglob("*freeze.json")):
        name = f"{file.parent.name}-{file.name}"
        save(output / name, read(file))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    arguments = cli.parse_args()
    archive(arguments.folder, arguments.output)
