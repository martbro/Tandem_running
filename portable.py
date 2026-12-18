"""Entry point installed beside the private interpreter in a portable kit."""

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
os.environ["TANDEM_PORTABLE_ROOT"] = str(ROOT)

from acmg_snv.cli import main
from acmg_snv.kit import verify_main

if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["verifier"]:
        raise SystemExit(verify_main(ROOT, args[1:]))
    raise SystemExit(main(args or ["web"]))
