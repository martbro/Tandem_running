@echo off
setlocal
"%~dp0runtime\python.exe" -I -B -X utf8 "%~dp0portable.py" %*
set "TANDEM_EXIT=%ERRORLEVEL%"
if not "%TANDEM_EXIT%"=="0" if "%~1"=="" pause
exit /b %TANDEM_EXIT%
