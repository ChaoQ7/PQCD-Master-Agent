@echo off
setlocal
for %%I in ("%~dp0..") do set "CPQCD_SOURCE=%%~fI"
set "CPQCD_ROOT=%CPQCD_SOURCE%"
if exist "%CPQCD_SOURCE%\..\run.py" (
  for %%I in ("%CPQCD_SOURCE%\..") do set "CPQCD_ROOT=%%~fI"
)
cd /d "%CPQCD_ROOT%"
set "PYTHONHOME="
set "PYTHONPATH="
if exist "%CPQCD_ROOT%\runtime\pythonw.exe" (
  set "TCL_LIBRARY=%CPQCD_ROOT%\runtime\tcl\tcl8.6"
  set "TK_LIBRARY=%CPQCD_ROOT%\runtime\tcl\tk8.6"
  set "TCLLIBPATH="
  start "CPQCD Notebook" "%CPQCD_ROOT%\runtime\pythonw.exe" -B -X utf8 "%CPQCD_SOURCE%\pqcd_console\launch_notebook.py"
  exit /b
)
if exist "%CPQCD_ROOT%\.venv-cpqcd\Scripts\pythonw.exe" (
  start "CPQCD Notebook" "%CPQCD_ROOT%\.venv-cpqcd\Scripts\pythonw.exe" -B -X utf8 "%CPQCD_SOURCE%\pqcd_console\launch_notebook.py"
  exit /b
)
if exist "%CPQCD_ROOT%\..\.venv-cpqcd\Scripts\pythonw.exe" (
  start "CPQCD Notebook" "%CPQCD_ROOT%\..\.venv-cpqcd\Scripts\pythonw.exe" -B -X utf8 "%CPQCD_SOURCE%\pqcd_console\launch_notebook.py"
  exit /b
)
python -B -X utf8 "%CPQCD_SOURCE%\pqcd_console\launch_notebook.py"
if errorlevel 1 pause
