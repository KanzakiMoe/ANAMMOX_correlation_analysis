@echo off
setlocal
cd /d "%~dp0"
set "PYTHONUTF8=1"
set "MPLCONFIGDIR=%CD%\.mpl_cache"
set "PYEXE="
set "PYTHONIOENCODING=utf-8"
set "CHECK=import sys,numpy,pandas,scipy,matplotlib; sys.exit(0 if (3,8) <= sys.version_info[:2] <= (3,11) and (numpy.__version__,pandas.__version__,scipy.__version__,matplotlib.__version__)==('1.24.4','2.0.3','1.10.1','3.7.5') else 1)"
if exist ".venv\Scripts\python.exe" call :probe "%CD%\.venv\Scripts\python.exe"
if not defined PYEXE call :probe "python"
if not defined PYEXE if exist "%ProgramFiles%\python\python.exe" call :probe "%ProgramFiles%\python\python.exe"
if defined PYEXE goto ready
if not exist ".venv\Scripts\python.exe" py -3.11 -m venv .venv 2>nul
if not exist ".venv\Scripts\python.exe" python -m venv .venv
if not exist ".venv\Scripts\python.exe" goto fail
if exist "wheels\*.whl" (
  ".venv\Scripts\python.exe" -m pip install --no-index --find-links=wheels numpy==1.24.4 pandas==2.0.3 scipy==1.10.1 matplotlib==3.7.5
) else (
  ".venv\Scripts\python.exe" -m pip install numpy==1.24.4 pandas==2.0.3 scipy==1.10.1 matplotlib==3.7.5
)
if errorlevel 1 goto fail
call :probe "%CD%\.venv\Scripts\python.exe"
if not defined PYEXE goto fail
:ready
"%PYEXE%" -c "import sys;print('Verified dependencies. Python:',sys.executable)"
if "%~1"=="" (
  "%PYEXE%" -u run.py --resume
) else (
  "%PYEXE%" -u run.py %*
)
:done
if errorlevel 1 goto fail
echo Finished.
if "%~1"=="" pause
exit /b 0
:probe
"%~1" -c "%CHECK%" >nul 2>&1
if not errorlevel 1 set "PYEXE=%~1"
exit /b 0
:fail
echo Analysis stopped. See the message above.
if "%~1"=="" pause
exit /b 1
