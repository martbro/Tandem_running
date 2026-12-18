@echo off
setlocal
call "%~dp0Tandem.cmd" verifier
if errorlevel 1 goto done
set "data=D:\Tandem\ressources"
set "out=D:\Tandem\bench-017"
if exist "%out%" set "out=%out%-%RANDOM%"
call "%~dp0Tandem.cmd" benchmark-ssd --bench "%~dp0bench" ^
 --source "D:\Gnomad.exomes.v4.1.1" ^
 --directory "%data%" -o "%out%" --indexed
:done
set "rc=%ERRORLEVEL%"
if "%rc%"=="0" echo OK
pause
exit /b %rc%
