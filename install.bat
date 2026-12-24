@echo off
setlocal EnableExtensions DisableDelayedExpansion
set "ROOT=%~dp0"
set "PACKAGE=python.3.13.17.nupkg"
set "DIGEST=dce409744b088f94c6e37ba41f8100c384c27e029e843237364c602d30d475e5"
set "RUNTIME=%ROOT%.python-3.13.17"
set "PY=%ROOT%.conda-env\python.exe"
set "CODE=1"
if exist "%ROOT%.conda-env\conda-meta\history" if exist "%PY%" goto install
for %%A in (%*) do if /i "%%~A"=="--check" goto missing
if defined MD_RMC_PYTHON goto custom
if exist "%ROOT%conda-packages\%PACKAGE%" goto private
if exist "%RUNTIME%\tools\python.exe" goto private

py -3 -I -c "import sys; sys.exit(sys.version_info < (3,10) or sys.maxsize < 2**32)" >nul 2>&1
if not errorlevel 1 goto launcher
python -I -c "import sys; sys.exit(sys.version_info < (3,10) or sys.maxsize < 2**32)" >nul 2>&1
if not errorlevel 1 goto system
for %%A in (%*) do if /i "%%~A"=="--offline" goto missing

:private
set "PY=%RUNTIME%\tools\python.exe"
if exist "%PY%" if exist "%RUNTIME%\.complete" goto install
if exist "%RUNTIME%" goto incomplete
if /i not "%PROCESSOR_ARCHITECTURE%"=="AMD64" if /i not "%PROCESSOR_ARCHITEW6432%"=="AMD64" goto missing
set "ARCHIVE=%ROOT%conda-packages\%PACKAGE%"
if exist "%ARCHIVE%" goto verify
set "ARCHIVE=%ROOT%%PACKAGE%"
if exist "%ARCHIVE%" goto verify
echo Downloading CPython for the Conda installer from NuGet...
"%SystemRoot%\System32\curl.exe" -fSL --retry 2 --output "%ARCHIVE%.part" "https://api.nuget.org/v3-flatcontainer/python/3.13.17/%PACKAGE%"
if errorlevel 1 goto failed
move /y "%ARCHIVE%.part" "%ARCHIVE%" >nul
if errorlevel 1 goto failed

:verify
echo Checking CPython SHA-256...
"%SystemRoot%\System32\certutil.exe" -hashfile "%ARCHIVE%" SHA256 | "%SystemRoot%\System32\findstr.exe" /i /x "%DIGEST%" >nul
if errorlevel 1 goto failed
mkdir "%RUNTIME%"
if errorlevel 1 goto failed
"%SystemRoot%\System32\tar.exe" -xf "%ARCHIVE%" -C "%RUNTIME%" tools
if errorlevel 1 goto failed
if not exist "%PY%" goto failed
echo %DIGEST%>"%RUNTIME%\.complete"
goto install

:launcher
py -3 -I -X utf8 "%ROOT%install.py" %*
goto result
:system
set "PY=python"
goto install
:custom
set "PY=%MD_RMC_PYTHON%"
:install
"%PY%" -I -X utf8 "%ROOT%install.py" %*
:result
set "CODE=%ERRORLEVEL%"
goto done

:missing
echo Conda environment or installer missing. Run install.bat or use the complete offline ZIP.
goto failed
:incomplete
echo Incomplete private runtime. Extract the package to a new folder.
:failed
echo Setup failed. See INSTALL.md for troubleshooting.
:done
if "%~1"=="" if not defined MD_RMC_NO_PAUSE pause
exit /b %CODE%
