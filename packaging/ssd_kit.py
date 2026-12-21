"""Bundle only validated public snapshots with a private Windows kit."""

import shutil
import sys

START = r"""@echo off
setlocal
call "%~dp0Tandem.cmd" verifier
if errorlevel 1 goto done
set "data=D:\Tandem\ressources"
{action}
:done
set "rc=%ERRORLEVEL%"
if "%rc%"=="0" echo OK
pause
exit /b %rc%
"""
COMPARE = r"""set "out=D:\Tandem\bench-020"
if exist "%out%" set "out=%out%-%RANDOM%"
call "%~dp0Tandem.cmd" benchmark-ssd --bench "%~dp0bench" ^
 --source "D:\Gnomad.exomes.v4.1.1" ^
 --directory "%data%" -o "%out%" {option}"""
ACTIONS = {
    "Verifier-SSD": COMPARE.format(option="--check"),
    "Comparer-SSD": COMPARE.format(option="").rstrip(),
    "Comparer-indexes": COMPARE.format(option="--indexed"),
    "Installer-ressources": (
        "echo Recherche non commerciale. AlphaMissense CC BY-NC-SA 4.0.\n"
        'call "%~dp0Tandem.cmd" setup-ssd --directory "%data%"'
    ),
}


def include(root, folder):
    sys.path.insert(0, str(root))
    from catalogue.benchmark.ssd import SERIES, inputs

    for name in SERIES:
        inputs(folder, name)
        dest = root / "bench" / name
        dest.mkdir(parents=True)
        for f in ("references.json", "genebe.json"):
            shutil.copyfile(folder / name / f, dest / f)
    for name, action in ACTIONS.items():
        path = root / f"{name}.cmd"
        text = START.format(action=action).replace("\n", "\r\n")
        path.write_bytes(text.encode("ascii"))
