#!/bin/bash
# Independent runtime; no system Python, Homebrew or administrator install.
set -euo pipefail
plugin_root="$(cd "$(dirname "$0")/.." && pwd)"
for arg in "$@"; do
 case "$arg" in --data-dir|--data-dir=*|--managed-prefix|--managed-prefix=*|--target|--target=*)
 echo 'Use PQCD_DATA_DIR to choose the automatic runtime directory; target and managed prefix are set by this entry.' >&2; exit 2;; esac
done
platform_name="$(uname -s)"; machine_name="$(uname -m)"
case "$platform_name/$machine_name" in
 Darwin/arm64) subdir=osx-arm64; checksum=1fb6b0c237ac6fa07b3d33baa56c08f51316564cd5cfa536d5ff5ecf114efadb ;;
 Darwin/x86_64) subdir=osx-64; checksum=a3b4390290481d5ea22fe8014cb99c857117013beea05ad95fd9268239e04a26 ;;
 Linux/x86_64) subdir=linux-64; checksum=4ae6e5cdff233616c94d4bb69cf77a572d67b0b227073de12c3aa0ff23795ded ;;
 Linux/aarch64|Linux/arm64) subdir=linux-aarch64; checksum=cbe498d65b4173d68875634985cad1b7f2561d4bee58126d084899d3ba3d9cd8 ;;
 *) echo 'Automatic installation currently supports macOS and Linux. Windows needs a separately tested installer.' >&2; exit 2 ;;
esac
for required in curl tar; do command -v "$required" >/dev/null || { echo "Missing system utility: $required" >&2; exit 2; }; done
if [ "$platform_name" = Darwin ]; then
 if ! xcrun --show-sdk-path >/dev/null 2>&1; then
  echo 'Apple SDK is missing. Opening the Apple developer tools installer; finish it and rerun this entry.' >&2
  xcode-select --install || true
  exit 2
 fi
fi
data_root="${PQCD_DATA_DIR:-$HOME/PQCD_Master_Data}"
mkdir -p "$data_root"
data_root="$(cd "$data_root" && pwd)"
export PQCD_DATA_DIR="$data_root"
export MAMBA_ROOT_PREFIX="$data_root/environment/manager"
env_prefix="$data_root/environment/runtime-v1"
manager_dir="$data_root/environment/bootstrap"
mkdir -p "$manager_dir"
# Serialize the two host installers sharing this environment.
lock_dir="$data_root/environment/.install-lock"
if ! mkdir "$lock_dir" 2>/dev/null; then echo "Another install is running (or interrupted): $lock_dir. Close it before retrying; remove a stale lock only after checking." >&2; exit 2; fi
scratch_dir="$(mktemp -d "$manager_dir/download.XXXXXX")"
trap 'rm -rf "$scratch_dir"; rmdir "$lock_dir"' EXIT
manager="$manager_dir/bin/micromamba"
if [ ! -x "$manager" ]; then
 echo 'Downloading the pinned environment manager (SHA-256 verified)...'
 curl --fail --location --silent --show-error --retry 2 --connect-timeout 20 --max-time 300 \
  "https://conda.anaconda.org/conda-forge/$subdir/micromamba-2.5.0-1.tar.bz2" -o "$scratch_dir/manager.tar.bz2"
 if command -v shasum >/dev/null; then actual="$(shasum -a 256 "$scratch_dir/manager.tar.bz2")";
 else actual="$(sha256sum "$scratch_dir/manager.tar.bz2")"; fi
 if [ "${actual%% *}" != "$checksum" ]; then echo 'Environment manager checksum mismatch; stopping.' >&2; exit 2; fi
 tar -xjf "$scratch_dir/manager.tar.bz2" -C "$scratch_dir" bin/micromamba
 mkdir -p "$manager_dir/bin"
 mv "$scratch_dir/bin/micromamba" "$manager"
fi
if [ ! -f "$env_prefix/conda-meta/history" ]; then
 echo 'Preparing dedicated Python 3.13, GSL 2.8 and compiler environment...'
 packages=('python=3.13' pip 'gsl=2.8' pkg-config)
 if [ "$platform_name" = Linux ]; then packages+=('gxx_linux-64=14');
  if [ "$subdir" = linux-aarch64 ]; then packages=('python=3.13' pip 'gsl=2.8' pkg-config 'gxx_linux-aarch64=14'); fi
 fi
 "$manager" create --yes --prefix "$env_prefix" --override-channels -c conda-forge \
  "${packages[@]}"
fi
# Avoid shell activation in GUI launchers: capture actual runtime settings in Python.
"$manager" run --prefix "$env_prefix" python -B "$plugin_root/scripts/setup.py" \
 --managed-prefix "$env_prefix" --data-dir "$data_root" "$@"
"$manager" list --prefix "$env_prefix" --explicit > "$data_root/environment/conda-explicit.txt"
"$env_prefix/bin/python" -m pip freeze > "$data_root/environment/python-packages.txt"
echo "Environment reused on future installs: $env_prefix"
