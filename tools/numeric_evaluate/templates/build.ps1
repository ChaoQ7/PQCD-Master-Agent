param([switch]$Run)
$ErrorActionPreference = 'Stop'
$data = if ($env:PQCD_DATA_DIR) { $env:PQCD_DATA_DIR } else { Join-Path $env:USERPROFILE 'PQCD_Master_Data' }
$settingsPath = Join-Path $data 'config.json'
if (Test-Path -LiteralPath $settingsPath) {
    $settings = Get-Content -LiteralPath $settingsPath -Raw -Encoding UTF8 | ConvertFrom-Json
    $env:PATH = ($settings.path_entries -join ';') + ';' + $env:PATH
    foreach ($property in $settings.runtime_env.PSObject.Properties) { [Environment]::SetEnvironmentVariable($property.Name, [string]$property.Value, 'Process') }
}
if (-not $env:PQCD_CXX_JSON -or -not $env:PQCD_GSL_FLAGS_JSON) { throw 'Run PQCD install.cmd first, or set PQCD_CXX_JSON and PQCD_GSL_FLAGS_JSON.' }
$manifest = Get-Content -LiteralPath (Join-Path $PSScriptRoot 'manifest.json') -Raw -Encoding UTF8 | ConvertFrom-Json
foreach ($group in @($manifest.inputs, $manifest.sources)) {
    foreach ($property in $group.PSObject.Properties) {
        $sha = [Security.Cryptography.SHA256]::Create()
        try { $actual = ([BitConverter]::ToString($sha.ComputeHash([IO.File]::ReadAllBytes((Join-Path $PSScriptRoot $property.Name))))).Replace('-', '').ToLowerInvariant() }
        finally { $sha.Dispose() }
        if ($actual -ne $property.Value) { throw "Stale source/config: $($property.Name)" }
    }
}
$compiler = @($env:PQCD_CXX_JSON | ConvertFrom-Json)
$flags = @($env:PQCD_GSL_FLAGS_JSON | ConvertFrom-Json)
$source = Join-Path $PSScriptRoot '04数值程序/calc/main.cpp'
$binary = Join-Path $PSScriptRoot '04数值程序/calc/main.exe'
$extra = @($compiler | Select-Object -Skip 1)
& $compiler[0] @extra '-std=c++17' '-O2' $source @flags '-o' $binary
if ($LASTEXITCODE -ne 0) { throw 'C++ compilation failed.' }
if ($Run) {
    & $binary (Join-Path $PSScriptRoot '04数值程序/results/integrals.json')
    if ($LASTEXITCODE -ne 0) { throw 'Numerical program failed.' }
}
