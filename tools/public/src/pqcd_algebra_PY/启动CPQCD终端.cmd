@echo off
setlocal
for %%I in ("%~dp0..\..") do set "ROOT=%%~fI"
cd /d "%ROOT%"
if exist "%ROOT%\.venv-cpqcd\Scripts\pythonw.exe" (
    start "CPQCD" "%ROOT%\.venv-cpqcd\Scripts\pythonw.exe" -B -X utf8 "%ROOT%\pqcd_terminal.py"
    exit /b
)
if exist "%ROOT%\..\.venv-cpqcd\Scripts\pythonw.exe" (
    start "CPQCD" "%ROOT%\..\.venv-cpqcd\Scripts\pythonw.exe" -B -X utf8 "%ROOT%\pqcd_terminal.py"
    exit /b
)
where pythonw >nul 2>nul
if errorlevel 1 (
    python -B -X utf8 "%ROOT%\pqcd_terminal.py"
    pause
) else (
    start "CPQCD" pythonw -B -X utf8 "%ROOT%\pqcd_terminal.py"
)
