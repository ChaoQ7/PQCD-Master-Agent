param([switch]$SkipInstall)
$ErrorActionPreference = 'Stop'
if (-not [Environment]::Is64BitOperatingSystem -or $env:PROCESSOR_ARCHITECTURE -eq 'ARM64') { throw 'Windows x64 is required.' }
$pluginRoot = Split-Path $PSScriptRoot -Parent
$dataRoot = if ($env:PQCD_DATA_DIR) { $env:PQCD_DATA_DIR } else { Join-Path $env:USERPROFILE 'PQCD_Master_Data' }
$dataRoot = [IO.Path]::GetFullPath($dataRoot)
if ($dataRoot -match '[^\x20-\x7E]') { throw 'The Windows environment manager requires an ASCII data path. Set PQCD_DATA_DIR to a path such as C:\PQCD_Master_Data. The plugin itself may remain in a Chinese folder.' }
$env:PQCD_DATA_DIR = $dataRoot
$managerDir = Join-Path $dataRoot 'environment/bootstrap'
$prefix = Join-Path $dataRoot 'environment/runtime-v1'
New-Item -ItemType Directory -Force -Path $managerDir | Out-Null
$lockPath = Join-Path $dataRoot 'environment/install-windows.lock'
$lock = $null
try {
    $lock = [IO.File]::Open($lockPath, [IO.FileMode]::OpenOrCreate, [IO.FileAccess]::ReadWrite, [IO.FileShare]::None)
    $manager = Join-Path $managerDir 'micromamba.exe'
    $archive = Join-Path $managerDir 'micromamba-2.5.0-1.tar.bz2'
    $checksum = '01a89be3d83786b1258ff388f70e641b036852f7cac0a0f6fd051889f21962ea'
    $env:MAMBA_ROOT_PREFIX = Join-Path $dataRoot 'environment/manager'
    $python = Join-Path $prefix 'python.exe'
    $prefixReady = $false
    if (Test-Path -LiteralPath $python) {
        & $python -B (Join-Path $PSScriptRoot 'runtime_inventory.py') --prefix $prefix
        $prefixReady = $LASTEXITCODE -eq 0
    }
    if (-not $SkipInstall -and -not $prefixReady -and -not (Test-Path -LiteralPath $manager)) {
        Write-Host 'Downloading the pinned Windows environment manager...'
        & curl.exe --fail --location --retry 2 --connect-timeout 20 --max-time 300 'https://conda.anaconda.org/conda-forge/win-64/micromamba-2.5.0-1.tar.bz2' -o $archive
        if ($LASTEXITCODE -ne 0) { throw 'Environment manager download failed.' }
        $sha = [Security.Cryptography.SHA256]::Create()
        try { $actual = ([BitConverter]::ToString($sha.ComputeHash([IO.File]::ReadAllBytes($archive)))).Replace('-', '').ToLowerInvariant() }
        finally { $sha.Dispose() }
        if ($actual -ne $checksum) { throw 'SHA256 mismatch.' }
        & tar.exe -xjf $archive -C $managerDir Library/bin/micromamba.exe
        if ($LASTEXITCODE -ne 0) { throw 'Cannot extract environment manager.' }
        Move-Item -LiteralPath (Join-Path $managerDir 'Library/bin/micromamba.exe') -Destination $manager
    }
    if (-not $SkipInstall -and -not $prefixReady) {
        Write-Host 'Preparing dedicated Python, GCC C++17 and GSL (no WSL required)...'
        $operation = if (Test-Path -LiteralPath (Join-Path $prefix 'conda-meta/history')) { 'install' } else { 'create' }
        $channel = if ($env:PQCD_CONDA_CHANNEL) { $env:PQCD_CONDA_CHANNEL } else { 'conda-forge' }
        & $manager $operation --yes --prefix $prefix --override-channels -c $channel 'python=3.13' pip 'gsl=2.8' 'gxx_win-64=14' pkg-config
        if ($LASTEXITCODE -ne 0) { throw 'Environment creation failed; rerun to retry.' }
    } elseif ($prefixReady) {
        Write-Host 'Reusing complete dedicated prefix; skipping conda network synchronization.'
    }
    $python = Join-Path $prefix 'python.exe'
    if (-not (Test-Path -LiteralPath $python)) { throw 'Dedicated Python is missing.' }
    $env:PYTHONUTF8 = '1'
    $setupArgs = @('-B', (Join-Path $PSScriptRoot 'setup.py'), '--managed-prefix', $prefix, '--data-dir', $dataRoot)
    if ($SkipInstall) { $setupArgs += '--skip-install' }
    # Do not use micromamba run: its generated cmd activation can corrupt
    # Unicode paths/codepage settings. All runtime paths stay process-local.
    $env:PATH = (@($prefix, (Join-Path $prefix 'Scripts'), (Join-Path $prefix 'Library/bin'), (Join-Path $prefix 'Library/mingw-w64/bin'), (Join-Path $prefix 'Library/usr/bin')) -join ';') + ';' + $env:PATH
    & $python @setupArgs
    if ($LASTEXITCODE -ne 0) { throw "Setup or acceptance failed. See $dataRoot/environment_check.json" }
    $accepted = Get-Content -LiteralPath (Join-Path $dataRoot 'environment_check.json') -Raw -Encoding UTF8 | ConvertFrom-Json
    if ($accepted.status -ne 'ok' -or -not (Test-Path -LiteralPath (Join-Path $dataRoot 'config.json'))) { throw 'Acceptance report is missing or failed.' }
    & $python -B (Join-Path $PSScriptRoot 'runtime_inventory.py') --prefix $prefix --record $dataRoot
    if ($LASTEXITCODE -ne 0) { throw 'Could not record installed package versions.' }
    Write-Host "Windows environment accepted: $prefix"
} finally {
    if ($lock) { $lock.Dispose() }
}
