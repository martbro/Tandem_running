@echo off
setlocal
call "%~dp0Tandem.cmd" verifier
if errorlevel 1 goto done
set "out=D:\Tandem\bench-015"
if exist "%out%" set "out=%out%-%RANDOM%"
call "%~dp0Tandem.cmd" benchmark-ssd --bench "%~dp0bench" ^
 --source "D:\Gnomad.exomes.v4.1.1" ^
 --directory "D:\Tandem\ressources" -o "%out%" --check
:done
set "rc=%ERRORLEVEL%"
if "%rc%"=="0" echo OK
pause
exit /b %rc%
