@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "CONDA_PREFIX=%~dp0.conda-env"
set "PY=%CONDA_PREFIX%\python.exe"
if not exist "%CONDA_PREFIX%\conda-meta\history" goto missing
if not exist "%PY%" goto missing
set "PATH=%CONDA_PREFIX%;%CONDA_PREFIX%\Library\bin;%CONDA_PREFIX%\Scripts;%PATH%"
set "PYTHONNOUSERSITE=1"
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
echo Project Conda environment missing. Run install.bat first. See INSTALL.md.
if "%~1"=="" if not defined MD_RMC_NO_PAUSE pause
exit /b 2
