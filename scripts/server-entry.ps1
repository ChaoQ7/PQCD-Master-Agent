$ErrorActionPreference = 'Stop'
$dataRoot = if ($env:PQCD_DATA_DIR) { $env:PQCD_DATA_DIR } else { Join-Path $env:USERPROFILE 'PQCD_Master_Data' }
$config = Join-Path $dataRoot 'config.json'
$python = $env:PQCD_PYTHON
if (-not $python -and (Test-Path -LiteralPath $config)) { $python = (Get-Content -LiteralPath $config -Raw -Encoding UTF8 | ConvertFrom-Json).python }
if (-not $python -or -not (Test-Path -LiteralPath $python)) {
    [Console]::Error.WriteLine('PQCD environment is missing. Ask the user before running install.cmd.')
    exit 2
}
$env:PYTHONUTF8 = '1'
& $python -B (Join-Path $PSScriptRoot 'launch.py') @args
exit $LASTEXITCODE
