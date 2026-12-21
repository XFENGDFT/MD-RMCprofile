@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "PY=%~dp0.venv\Scripts\python.exe"
if not exist "%PY%" goto missing
set "PYTHONUTF8=1"
set "PYTHONHOME="
set "PYTHONPATH="
if "%~1"=="" goto demo
"%PY%" "%~dp0md_rmc.py" %*
exit /b %ERRORLEVEL%

:demo
"%PY%" "%~dp0demo.py"
set "CODE=%ERRORLEVEL%"
if not defined MD_RMC_NO_PAUSE pause
exit /b %CODE%

:missing
echo Run install.bat first. See INSTALL.md.
if "%~1"=="" if not defined MD_RMC_NO_PAUSE pause
exit /b 2
