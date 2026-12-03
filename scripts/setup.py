#!/usr/bin/env python3
"""Prepare a dedicated local environment; never reads model credentials."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from configure import configure_launchers
from verify_environment import verify


def prepare_dependencies(args, plugin, data):
    """A failed dependency installation also replaces a stale passed report."""
    data.mkdir(parents=True, exist_ok=True)
    report_path = data / "environment_check.json"
    report = {"status": "error", "phase": "dependency_setup",
              "checked_at": datetime.now(timezone.utc).isoformat(), "data_dir": str(data), "checks": [],
              "error": "Dependency setup has not completed; interruption or process termination may leave this marker."}
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    try:
        selected = shutil.which(args.python) or args.python
        version = json.loads(subprocess.check_output([selected, "-c", "import json,sys; print(json.dumps(list(sys.version_info[:2])))"], text=True))
        if not (3, 10) <= tuple(version) < (3, 15):
            raise ValueError("完整计算需要 Python 3.10–3.14")
        env_dir = args.managed_prefix.resolve() if args.managed_prefix else data / ".venv"
        interpreter = env_dir / ("python.exe" if os.name == "nt" and args.managed_prefix else "Scripts/python.exe" if os.name == "nt" else "bin/python")
        if args.managed_prefix and not interpreter.is_file():
            raise ValueError("Managed runtime Python is missing: " + str(interpreter))
        if not interpreter.exists():
            command = [selected, "-m", "venv", str(env_dir)]
            if args.system_site_packages:
                command.append("--system-site-packages")
            subprocess.run(command, check=True)
        subprocess.run([str(interpreter), "-m", "pip", "install", "--retries", "3", "--timeout", "30", "-r", str(plugin / "requirements.txt")], check=True, stdin=subprocess.DEVNULL)
        directories = [str(interpreter.parent)]
        runtime_env = {}
        if args.managed_prefix and os.name == 'nt':
            directories = [str(env_dir), str(env_dir/'Scripts'), str(env_dir/'Library/bin'),
                           str(env_dir/'Library/mingw-w64/bin'), str(env_dir/'Library/usr/bin')]
            search = os.pathsep.join(directories + [os.environ.get('PATH', '')])
            cxx = next((shutil.which(n, path=search) for n in ('x86_64-w64-mingw32-g++', 'g++', 'c++')
                        if shutil.which(n, path=search)), None)
            if not cxx:
                raise ValueError('Dedicated Windows environment has no GCC C++17 compiler')
            # JSON lists preserve Windows backslashes and spaces without a shell.
            runtime_env = {'PQCD_CXX_JSON': json.dumps([cxx]), 'PYTHONUTF8': '1'}
            runtime_env['PKG_CONFIG_PATH'] = os.pathsep.join([str(env_dir/'Library/lib/pkgconfig'), str(env_dir/'lib/pkgconfig')])
            libdir = env_dir/'Library/lib'
            gsl = next((p for p in (libdir/'gsl.lib', libdir/'libgsl.dll.a', libdir/'libgsl.a') if p.is_file()), None)
            cblas = next((p for p in (libdir/'gslcblas.lib', libdir/'cblas.lib', libdir/'libgslcblas.dll.a', libdir/'libcblas.dll.a') if p.is_file()), None)
            if not gsl or not cblas:
                raise ValueError('GSL/CBLAS import libraries missing under ' + str(libdir))
            runtime_env['PQCD_GSL_FLAGS_JSON'] = json.dumps(['-DGSL_DLL', '-I'+str(env_dir/'Library/include'), str(gsl), str(cblas)])
        elif args.managed_prefix:
            import shlex
            # Conda activation selects the Linux compiler and sysroot. Store a
            # c++ launcher plus the relevant environment for future GUI sessions.
            wrappers = data / "environment/bin"
            wrappers.mkdir(parents=True, exist_ok=True)
            cxx = os.environ.get("CXX") or shutil.which("c++")
            if not cxx:
                raise ValueError("Managed environment has no C++ compiler")
            if not Path(cxx).is_absolute():
                cxx = shutil.which(cxx)
            if not cxx:
                raise ValueError("Cannot locate the activated C++ compiler")
            wrapper = wrappers / "c++"
            if Path(cxx) == wrapper:
                raise ValueError("Compiler launcher cannot point to itself")
            wrapper.write_text("#!/bin/sh\nexec " + shlex.quote(str(cxx)) + ' ' + shlex.quote('-Wl,-rpath,' + str(env_dir / 'lib')) + ' "$@"\n')
            wrapper.chmod(0o755)
            directories.insert(0, str(wrappers))
            runtime_env = {k: v for k, v in os.environ.items()
                if k in {"CONDA_PREFIX", "CONDA_BUILD_SYSROOT", "SDKROOT", "MACOSX_DEPLOYMENT_TARGET",
                         "PKG_CONFIG_PATH", "PKG_CONFIG_LIBDIR", "LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH",
                         "CXX", "CC", "CXXFLAGS", "CFLAGS", "CPPFLAGS", "LDFLAGS"}}
            runtime_env["CXX"] = shlex.quote(str(wrapper))
            pkg_path = str(env_dir / "lib/pkgconfig")
            runtime_env["PKG_CONFIG_PATH"] = pkg_path + (os.pathsep + runtime_env["PKG_CONFIG_PATH"] if runtime_env.get("PKG_CONFIG_PATH") else "")
        for name in ("c++", "pkg-config"):
            location = shutil.which(name)
            if location:
                directories.append(str(Path(location).parent))
        settings = {"python": str(interpreter), "data_dir": str(data), "path_entries": list(dict.fromkeys(directories)), "runtime_env": runtime_env,
                    "managed_prefix": str(env_dir) if args.managed_prefix else None}
        (data / "config.json").write_text(json.dumps(settings, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        report["error"] = str(exc)
        report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print("依赖配置失败，未完成安装。报告：" + str(report_path), file=sys.stderr)
        raise


def record_accepted_requirements(plugin, data):
    import hashlib
    path = data / "config.json"
    settings = json.loads(path.read_text())
    settings["requirements_sha256"] = hashlib.sha256((plugin / "requirements.txt").read_bytes()).hexdigest()
    path.write_text(json.dumps(settings, ensure_ascii=False, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--managed-prefix", type=Path)
    parser.add_argument("--python", default=sys.executable, help="Python 3.10–3.14 executable")
    parser.add_argument("--data-dir", type=Path, default=Path(os.environ.get("PQCD_DATA_DIR", str(Path.home() / "PQCD_Master_Data"))))
    parser.add_argument("--system-site-packages", action="store_true", help="Reuse installed scientific packages from the selected interpreter")
    parser.add_argument("--skip-install", action="store_true", help="Skip dependency installation, but always run environment acceptance")
    args = parser.parse_args()
    plugin = Path(__file__).resolve().parents[1]
    data = args.data_dir.expanduser().resolve()
    if args.skip_install:
        result = verify(plugin, data)
        if not result:
            record_accepted_requirements(plugin, data)
            configure_launchers(plugin, data)
            print("环境验收通过，已按本机路径配置启动入口。")
        return result
    try:
        prepare_dependencies(args, plugin, data)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    result = verify(plugin, data)
    print("运行数据目录：" + str(data))
    if result:
        print("依赖安装已执行；环境验收未通过，请按报告补齐或修复依赖。", file=sys.stderr)
    else:
        record_accepted_requirements(plugin, data)
        configure_launchers(plugin, data)
        print("环境验收通过，已按本机路径配置独立 agent 的启动环境。")
    return result


if __name__ == "__main__":
    sys.exit(main())
