@echo off
setlocal
call "%~dp0Tandem.cmd" verifier
if errorlevel 1 goto done
set "data=D:\Tandem\ressources"
echo Recherche non commerciale. AlphaMissense CC BY-NC-SA 4.0.
call "%~dp0Tandem.cmd" setup-ssd --directory "%data%"
:done
set "rc=%ERRORLEVEL%"
if "%rc%"=="0" echo OK
pause
exit /b %rc%
