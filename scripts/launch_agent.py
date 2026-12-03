#!/usr/bin/env python3
"""Start the standalone dialogue with this computer's configured environment."""
import json
import os
from pathlib import Path
import subprocess
import sys


def launch_settings(root):
    data = Path(os.environ.get("PQCD_DATA_DIR") or Path.home() / "PQCD_Master_Data").expanduser().absolute()
    path = data / "config.json"
    settings = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    interpreter = os.environ.get("PQCD_PYTHON") or settings.get("python") or sys.executable
    interpreter = Path(interpreter).expanduser().absolute()
    if not interpreter.is_file():
        raise ValueError("配置的 Python 不存在，请重新运行本包安装程序。")
    environment = os.environ.copy()
    environment.update(settings.get("runtime_env") or {})
    environment.update(PQCD_DATA_DIR=str(data), PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1")
    entries = [str(interpreter.parent), *settings.get("path_entries", []),
               *environment.get("PATH", "").split(os.pathsep)]
    environment["PATH"] = os.pathsep.join(dict.fromkeys(entries))
    return str(interpreter), environment


def main(argv=None):
    root = Path(__file__).resolve().parents[1]
    args = list(sys.argv[1:] if argv is None else argv)
    try:
        interpreter, environment = launch_settings(root)
    except (OSError, ValueError, TypeError) as exc:
        print("启动环境不可用（" + type(exc).__name__ + "）。请运行本包安装程序。", file=sys.stderr)
        return 2
    if args not in (["--help"], ["-h"]):
        # Only import packages: do not load credentials, call a model or compute.
        probe = subprocess.run([interpreter, "-B", "-c",
            "import sys,importlib,json\n"
            "errors=[]\n"
            "for name in ('openai','dotenv','yaml'):\n"
            " try: importlib.import_module(name)\n"
            " except Exception as exc: errors.append(name+' ('+type(exc).__name__+')')\n"
            "if not (3,10)<=sys.version_info[:2]<(3,15): errors.append('Python 3.10-3.14 required')\n"
            "print(json.dumps({'errors':errors}))\n"
            "sys.exit(bool(errors))"],
            env=environment, capture_output=True, text=True)
        if probe.returncode:
            try:
                errors = json.loads(probe.stdout)['errors']
            except (ValueError, KeyError):
                errors = ['配置的 Python 无法执行依赖检查']
            print("启动检查未通过：" + ', '.join(errors) + "。", file=sys.stderr)
            print("检查的 Python：" + interpreter, file=sys.stderr)
            print("请在该计算环境补齐缺少的依赖；首次安装可运行本包 install.command（macOS）或 install.cmd（Windows）。", file=sys.stderr)
            return 2
    if args == ["--check"]:
        print(json.dumps({"status": "ok", "python": interpreter,
            "engine": None, "algebra_backend": None,
            "selection": "Explicit request/current-session choices; no implicit default",
            "scope": "Startup imports only; no model request or decay calculation"}, ensure_ascii=False))
        return 0
    command = [interpreter, "-B", str(root / "pqcd_master.py"), *args]
    if os.name == "nt":
        return subprocess.call(command, env=environment)
    os.execve(interpreter, command, environment)


if __name__ == "__main__":
    sys.exit(main())
