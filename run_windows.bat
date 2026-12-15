@echo off
setlocal
cd /d "%~dp0"
if exist ".venv\Scripts\python.exe" goto install
py -3.11 -m venv .venv 2>nul
if not errorlevel 1 goto install
python -c "import sys; sys.exit(0 if (3,8) <= sys.version_info[:2] <= (3,11) else 1)"
if errorlevel 1 goto fail
python -m venv .venv
if errorlevel 1 goto fail
:install
".venv\Scripts\python.exe" -m pip install -r requirements.txt
if errorlevel 1 goto fail
if "%~1"=="" (
  ".venv\Scripts\python.exe" run.py
) else (
  ".venv\Scripts\python.exe" rebuild_062.py %*
)
if errorlevel 1 goto fail
echo Finished. Open results and figures.
pause
exit /b 0
:fail
echo Check Python 3.8-3.11, pip access, and the error above.
pause
exit /b 1
