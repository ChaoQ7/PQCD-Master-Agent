#!/usr/bin/env python3
"""Portable MCP bootstrap; stdout belongs exclusively to the MCP transport."""
import json
import os
from pathlib import Path
import sys


def main():
    plugin = Path(__file__).resolve().parents[1]
    data = Path(os.environ.get("PQCD_DATA_DIR") or str(Path.home() / "PQCD_Master_Data")).expanduser().resolve()
    interpreter = os.environ.get("PQCD_PYTHON")
    config = data / "config.json"
    settings = json.loads(config.read_text(encoding="utf-8")) if config.is_file() else {}
    if not interpreter:
        interpreter = settings.get("python")
    if not interpreter:
        candidate = data / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        if candidate.is_file():
            interpreter = str(candidate)
    if not interpreter or not Path(interpreter).is_file():
        print("PQCD 环境未配置。请运行：python3 " + str(plugin / "scripts/setup.py") + " --python /path/to/python3.10-3.14", file=sys.stderr)
        return 2
    environment = os.environ.copy()
    environment.update(settings.get("runtime_env", {}))
    environment.update(PQCD_DATA_DIR=str(data), PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1")
    # Desktop launches need the compiler/GSL paths captured during setup, even
    # when the GUI does not inherit the terminal's Homebrew PATH.
    entries = [str(Path(interpreter).parent), *settings.get("path_entries", [])]
    environment["PATH"] = os.pathsep.join(dict.fromkeys([*entries, *environment.get("PATH", "").split(os.pathsep)]))
    command = [interpreter, "-B", str(plugin / "server.py"), *sys.argv[1:]]
    if os.name == 'nt':
        # Preserve the MCP pipe handles in the original Python process.
        if Path(sys.executable).absolute() == Path(interpreter).absolute():
            import runpy
            os.environ.update(environment)
            sys.path.insert(0, str(plugin))
            sys.argv = [str(plugin/'server.py'), *sys.argv[1:]]
            runpy.run_path(str(plugin/'server.py'), run_name='__main__')
            return 0
        import subprocess
        return subprocess.call(command, env=environment)
    os.execve(interpreter, command, environment)


if __name__ == "__main__":
    sys.exit(main())
