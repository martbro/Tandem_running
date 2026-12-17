"""Build portable archives from committed distribution files. Requires Python 3.12+ and Git."""

import argparse
import hashlib
import json
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LINUX_URL = (
    "https://github.com/astral-sh/python-build-standalone/releases/download/20261201/"
    "cpython-3.13.18%2B20261201-x86_64-unknown-linux-gnu-install_only_stripped.tar.gz"
)
LINUX_SHA = "6b9a3ca15bd1a14613d89ad374d7bd2e020e7a5ac7df2ad0159fd10d8605a182"
BASE = ["acmg_snv", "catalogue", "docs", "examples", "License.txt", "README.md", "packaging/portable.py"]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def build(args, tmp):
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
    name = f"Tandem-{args.platform}-{revision[:12]}"
    windows = args.platform == "windows-x64"
    suffix = "zip" if windows else "tar.gz"
    destination = args.output.resolve() / f"{name}.{suffix}"
    if destination.exists():
        raise ValueError(f"Archive déjà présente : {destination}")
    root = tmp / name
    root.mkdir()
    platform_files = ["runtime", "packaging/Tandem.cmd"] if windows else [
        "packaging/tandem", "packaging/licences-python-linux"
    ]
    source_tar = tmp / "source.tar"
    subprocess.run(["git", "archive", "-o", str(source_tar), revision, "--", *BASE, *platform_files,
                    ":(exclude)**/__pycache__/**"],
                   cwd=REPO, check=True)
    with tarfile.open(source_tar) as archive:
        archive.extractall(root, filter="data")
    for item in (root / "packaging").iterdir():
        item.rename(root / item.name)
    (root / "packaging").rmdir()
    if not windows:
        runtime = args.linux_runtime
        if runtime is None:
            runtime = tmp / "python.tar.gz"
            with urllib.request.urlopen(LINUX_URL, timeout=120) as source, runtime.open("wb") as target:
                shutil.copyfileobj(source, target)
        if digest(runtime) != LINUX_SHA:
            raise ValueError("Empreinte SHA-256 du runtime Linux incorrecte.")
        with tarfile.open(runtime, "r:gz") as archive:
            archive.extractall(root, filter="data")
        (root / "python").rename(root / "runtime")
    required = root / ("runtime/python.exe" if windows else "runtime/bin/python3")
    if not required.is_file():
        raise ValueError(f"Interpréteur manquant : {required}")
    if args.bench:
        if not windows:
            raise ValueError("Le lanceur SSD nécessite le kit Windows.")
        from ssd_kit import include

        include(root, args.bench)
    inventory = {"platform": args.platform, "revision": revision, "files": {}, "links": {}}
    for path in sorted(root.rglob("*")):
        relative = path.relative_to(root).as_posix()
        if path.is_symlink():
            inventory["links"][relative] = path.readlink().as_posix()
        elif path.is_file():
            inventory["files"][relative] = digest(path)
    (root / "kit.json").write_text(json.dumps(inventory, indent=2) + "\n", encoding="utf-8")
    (root / "ressources").mkdir()
    result = shutil.make_archive(str(tmp / name), "zip" if windows else "gztar", tmp, name)
    # Stage beside the destination so an interrupted copy cannot leave a partial kit.
    with tempfile.TemporaryDirectory(dir=args.output) as stage:
        copied = Path(stage) / destination.name
        shutil.copyfile(result, copied)
        copied.replace(destination)
    checksum = digest(destination)
    destination.with_name(destination.name + ".sha256").write_text(
        f"{checksum}  {destination.name}\n", encoding="ascii"
    )
    print(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=["windows-x64", "linux-x86_64"])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--linux-runtime", type=Path, help="Archive CPython épinglée, déjà téléchargée")
    parser.add_argument("--bench", type=Path, help="Séries figées du kit SSD")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temporary:
        build(args, Path(temporary))
