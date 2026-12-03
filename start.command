#!/bin/bash
set -euo pipefail
agent_root="$(cd "$(dirname "$0")" && pwd)"
data_root="${PQCD_DATA_DIR:-$HOME/PQCD_Master_Data}"
for candidate in "${PQCD_PYTHON:-}" "$data_root/environment/runtime-v1/bin/python" "$data_root/.venv/bin/python"; do
    if [ -n "$candidate" ] && [ -x "$candidate" ]; then
        exec "$candidate" -B "$agent_root/scripts/launch_agent.py" "$@"
    fi
done
if command -v python3 >/dev/null; then
    exec python3 -B "$agent_root/scripts/launch_agent.py" "$@"
fi
echo 'Please run install.command before starting the agent.' >&2
exit 2
