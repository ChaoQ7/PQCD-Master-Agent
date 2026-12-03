#!/bin/bash
# MCP transport entry. No installation or downloads without user consent.
set -eu
script_dir="$(cd "$(dirname "$0")" && pwd)"
data_root="${PQCD_DATA_DIR:-$HOME/PQCD_Master_Data}"
for candidate in "${PQCD_PYTHON:-}" "$data_root/environment/runtime-v1/bin/python" "$data_root/.venv/bin/python"; do
 if [ -n "$candidate" ] && [ -x "$candidate" ]; then exec "$candidate" -B "$script_dir/launch.py" "$@"; fi
done
if command -v python3 >/dev/null; then exec python3 -B "$script_dir/launch.py" "$@"; fi
echo 'PQCD environment is missing. Use the pqcd-master skill to check and ask the user for consent before running install.command. No installation was performed.' >&2
exit 2
