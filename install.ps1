param([switch]$SkipInstall)
$ErrorActionPreference = 'Stop'
& (Join-Path $PSScriptRoot 'scripts/bootstrap.ps1') -SkipInstall:$SkipInstall
