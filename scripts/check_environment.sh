#!/bin/bash
# Read-only: never downloads, installs, creates directories or starts a server.
set -eu
script_dir="$(cd "$(dirname "$0")" && pwd)"
data_root="${PQCD_DATA_DIR:-$HOME/PQCD_Master_Data}"
probe_python=""
for candidate in "${PQCD_PYTHON:-}" "$data_root/environment/runtime-v1/bin/python" "$data_root/.venv/bin/python"; do
 if [ -n "$candidate" ] && [ -x "$candidate" ]; then probe_python="$candidate"; break; fi
done
if [ -z "$probe_python" ]; then probe_python="$(command -v python3 || true)"; fi
if [ -z "$probe_python" ]; then
 echo '{"status":"needs_setup","reason":"No Python or dedicated environment found; ask user before installation."}'
 exit 0
fi
exec "$probe_python" -B "$script_dir/check_environment.py"
