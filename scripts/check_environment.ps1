$ErrorActionPreference = 'Stop'
$dataRoot = if ($env:PQCD_DATA_DIR) { $env:PQCD_DATA_DIR } else { Join-Path $env:USERPROFILE 'PQCD_Master_Data' }
$candidates = @($env:PQCD_PYTHON, (Join-Path $dataRoot 'environment/runtime-v1/python.exe'), (Join-Path $dataRoot '.venv/Scripts/python.exe'))
foreach ($python in $candidates) {
    if ($python -and (Test-Path -LiteralPath $python)) { & $python -B (Join-Path $PSScriptRoot 'check_environment.py'); exit $LASTEXITCODE }
}
$python = Get-Command python.exe -ErrorAction SilentlyContinue
if ($python -and $python.Source -notlike '*WindowsApps*') { & $python.Source -B (Join-Path $PSScriptRoot 'check_environment.py'); exit $LASTEXITCODE }
'{"status":"needs_setup","reason":"No dedicated Python found. Ask the user before running install.cmd."}'
