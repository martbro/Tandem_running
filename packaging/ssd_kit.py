"""Bundle only validated public snapshots with a private Windows kit."""

import shutil
import sys

START = r"""@echo off
setlocal
call "%~dp0Tandem.cmd" verifier
if errorlevel 1 goto done
set "out=D:\Tandem\bench-015"
if exist "%out%" set "out=%out%-%RANDOM%"
call "%~dp0Tandem.cmd" benchmark-ssd --bench "%~dp0bench" ^
 --source "D:\Gnomad.exomes.v4.1.1" ^
 --directory "D:\Tandem\ressources" -o "%out%" {option}
:done
set "rc=%ERRORLEVEL%"
if "%rc%"=="0" echo OK
pause
exit /b %rc%
"""


def include(root, folder):
    sys.path.insert(0, str(root))
    from catalogue.benchmark.ssd import SERIES, inputs

    for name in SERIES:
        inputs(folder, name)
        dest = root / "bench" / name
        dest.mkdir(parents=True)
        for f in ("references.json", "genebe.json"):
            shutil.copyfile(folder / name / f, dest / f)
    for name, option in (("Verifier", "--check"), ("Comparer", "")):
        path = root / f"{name}-SSD.cmd"
        text = START.format(option=option).replace("\n", "\r\n")
        path.write_bytes(text.encode("ascii"))
