$ErrorActionPreference = 'Stop'
$dataRoot = if ($env:PQCD_DATA_DIR) { $env:PQCD_DATA_DIR } else { Join-Path $env:USERPROFILE 'PQCD_Master_Data' }
$python = $env:PQCD_PYTHON
$config = Join-Path $dataRoot 'config.json'
if (-not $python -and (Test-Path -LiteralPath $config)) {
    $python = (Get-Content -LiteralPath $config -Raw -Encoding UTF8 | ConvertFrom-Json).python
}
if (-not $python) {
    foreach ($candidate in @((Join-Path $dataRoot 'environment/runtime-v1/python.exe'), (Join-Path $dataRoot '.venv/Scripts/python.exe'))) {
        if (Test-Path -LiteralPath $candidate) { $python = $candidate; break }
    }
}
if (-not $python) {
    $found = Get-Command python.exe -ErrorAction SilentlyContinue
    if ($found) { $python = $found.Source }
}
if (-not $python -or -not (Test-Path -LiteralPath $python)) {
    [Console]::Error.WriteLine('Please run install.cmd before starting the agent.')
    exit 2
}
$env:PYTHONUTF8 = '1'
& $python -B (Join-Path $PSScriptRoot 'scripts/launch_agent.py') @args
exit $LASTEXITCODE
