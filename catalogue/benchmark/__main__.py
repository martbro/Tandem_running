"""Research benchmark, separate offline and public-network commands."""

import argparse
from pathlib import Path
from urllib.error import HTTPError

from . import exomes, genebe, prospective, tandem
from .cohorts import cohort
from .common import fingerprint, keys, read, save, snapshot
from .external import external
from .public import PUBLIC, pinned, public_keys
from .report import report


def prepare(args):
    needed = dict(
        external=["study", "old", "new"],
        exome=["giab"],
        prospective=["clinvar"],
        clinvar=["clinvar"],
    )
    for opt in needed.get(args.series, []):
        if not getattr(args, opt):
            raise ValueError(f"--{opt} requis")
    args.limit = 5000
    if args.series == "external":
        refs = external(read(args.study), args.old, args.new)
    elif args.series == "exome":
        refs = exomes.build(args.giab)
    elif args.series == "prospective":
        refs = prospective.baseline(args.clinvar, args.limit)
    else:
        refs = cohort(args)
    if pinned(refs) != args.series:
        raise ValueError("Mauvaise série.")
    args.folder.mkdir(parents=True, exist_ok=False)
    save(args.folder / "references.json", refs)


def learn(args, refs):
    if isinstance(refs, dict):
        if not args.directory:
            raise ValueError("--directory requis pour le tri exomique.")
        result = exomes.local(refs, args.directory, args.no_gnomad)
    else:
        result = tandem.classify(keys(refs), args.directory, args.no_gnomad)
    save(args.output or args.folder / "tandem.json", result)


def download(args, refs):
    variants = public_keys(refs)
    cache = args.cache or args.folder / "cache"
    path = args.folder / "genebe.json"
    if path.exists():
        raise ValueError("Instantané GeneBe déjà présent.")
    try:
        if args.reuse:
            if not isinstance(refs, dict):
                raise ValueError("--reuse réservé au tri.")
            result = genebe.reuse(variants, cache, read(args.reuse))
        else:
            result = genebe.collect(
                variants, cache, compact=isinstance(refs, dict)
            )
    except HTTPError as exc:
        if exc.code != 429:
            raise
        raise ValueError(
            "Quota GeneBe atteint. Conservez le cache et "
            "relancez après renouvellement."
        ) from exc
    save(path, result)


def compare(args, refs):
    if args.solo and (args.second or args.partial_cache):
        raise ValueError("Retirez --second avec --solo.")
    if args.partial_cache:
        return partial(args, refs)
    first = read(args.first or args.folder / "tandem.json")
    path = args.second or args.folder / "genebe.json"
    second = None
    if not args.solo and (args.second or path.exists()):
        second = read(path)
    follow = None
    if prospective.is_followup(refs):
        if not args.later or args.first or args.second:
            raise ValueError("Gel et --later requis pour le suivi.")
        follow = prospective.followup(args.folder, args.later, args.solo)
    elif args.later:
        raise ValueError("--later réservé au suivi prospectif.")
    report(args.output, refs, first, second, follow)


def partial(args, refs):
    if pinned(refs) != "clinvar" or args.second or args.later:
        raise ValueError("Comparaison partielle réservée au lot ClinVar.")
    first = read(args.first or args.folder / "tandem.json")
    second = genebe.collect(public_keys(refs), args.partial_cache, offline=True)
    inputs = second["calls"]
    calls = {k: first["calls"][k] for k in inputs}
    subset = snapshot(first["tool"], inputs, calls, source=fingerprint(first))
    kept = [r for r in refs if r["key"] in inputs]
    report(args.output, kept, subset, second, partial=len(refs))


def command(action, parser):
    cmd = parser.add_parser(action)
    cmd.add_argument("folder", type=Path)
    if action == "freeze":
        cmd.add_argument("--available", action="store_true")
    if action in ("freeze", "report"):
        cmd.add_argument("--solo", action="store_true")
    if action == "prepare":
        cmd.add_argument("series", choices=PUBLIC)
        for option in ("clinvar", "giab", "study", "old", "new"):
            cmd.add_argument("--" + option, type=Path)
    if action == "tandem":
        cmd.add_argument("--directory", type=Path)
        cmd.add_argument("--no-gnomad", action="store_true")
        cmd.add_argument("--output", type=Path)
    if action == "genebe":
        cmd.add_argument("--cache", type=Path)
        cmd.add_argument("--reuse", type=Path)
    if action == "report":
        cmd.add_argument("output", type=Path)
        for option in ("first", "second", "later", "partial-cache"):
            cmd.add_argument("--" + option, type=Path)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    subs = cli.add_subparsers(dest="action", required=True)
    for action in ("prepare", "tandem", "genebe", "report", "freeze"):
        command(action, subs)
    args = cli.parse_args()
    try:
        if args.action == "prepare":
            return prepare(args)
        refs = read(args.folder / "references.json")
        if args.action == "freeze":
            if pinned(refs) != "prospective":
                raise ValueError("Série prospective attendue.")
            if args.available and not args.solo:
                return prospective.available(args.folder, refs)
            return prospective.seal(args.folder, args.solo)
        actions = dict(tandem=learn, genebe=download, report=compare)
        actions[args.action](args, refs)
    except (ValueError, OSError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
