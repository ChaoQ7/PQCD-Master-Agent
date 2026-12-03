#!/usr/bin/env python3
"""Run installation acceptance checks in the configured target environment.

The coordinator uses only the standard library. Probes run in fresh target
Python processes; a previous successful report never bypasses a new check.
"""
import argparse
from datetime import datetime, timezone
import importlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.platform_support import compiler_command, gsl_flags


STAGES = ("X-diagram", "X-amplitude", "X-simplify", "X-resummation", "X-numerical")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def error_text(exc):
    children = getattr(exc, "exceptions", ())
    return f"{type(exc).__name__}: {exc}" + ("; " + "; ".join(error_text(e) for e in children) if children else "")


def run(command, *, env=None, timeout=45):
    """Bound checks, including descendants of an unresponsive MCP server."""
    process = subprocess.Popen(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, start_new_session=os.name != "nt")
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        if os.name == "nt":
            subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                           capture_output=True, timeout=5)
        else:
            os.killpg(process.pid, signal.SIGKILL)
        stdout, stderr = process.communicate(timeout=5)
        raise RuntimeError(f"检查超时（{timeout}s）：{command[0]}\n{stderr[-6000:]}")
    if process.returncode:
        raise RuntimeError(f"退出码 {process.returncode}：{stderr[-6000:]}\n{stdout[-6000:]}")
    return stdout


def packages_probe():
    require((3, 10) <= sys.version_info[:2] < (3, 15), "需要 Python 3.10–3.14")
    packages = {"mcp": "mcp", "yaml": "PyYAML", "sympy": "sympy",
                "symengine": "symengine", "flint": "python-flint", "mpmath": "mpmath",
                "certifi": "certifi", "numpy": "numpy", "scipy": "scipy",
                "vegas": "vegas", "gvar": "gvar", "matplotlib": "matplotlib"}
    if (Path(__file__).resolve().parents[1] / "agent_dialogue.py").is_file():
        packages.update({"openai": "openai", "dotenv": "python-dotenv"})
    imported, errors = {}, []
    for module, distribution in packages.items():
        try:
            importlib.import_module(module)
            imported[module] = importlib.metadata.version(distribution)
        except Exception as exc:
            errors.append(f"{module}: {type(exc).__name__}: {exc}")
    if not errors:
        # Exercise compiled scientific extensions and headless PDF generation.
        import numpy as np
        from scipy.special import jv
        require(int(np.dot([1, 2], [3, 4])) == 11, "NumPy 计算失败")
        require(abs(jv(0, 1) - 0.7651976865579666) < 1e-14, "SciPy Bessel 计算失败")
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib.figure import Figure
        with tempfile.TemporaryDirectory(prefix="pqcd-plot-") as directory:
            figure = Figure()
            figure.subplots().plot([0, 1], [0, 1])
            pdf = Path(directory) / "probe.pdf"
            figure.savefig(pdf)
            require(pdf.read_bytes().startswith(b"%PDF-"), "Matplotlib PDF 输出失败")
    return {"status": "error" if errors else "ok", "python": sys.executable,
            "python_version": platform.python_version(), "imports": imported, "errors": errors}


GSL_SOURCE = r'''
#include <cmath>
#include <iomanip>
#include <iostream>
#include <type_traits>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_monte_vegas.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_sf_bessel.h>
static_assert(std::is_same_v<decltype(1.0), double>);
double integrand(double* x, size_t, void*) { return x[0]*x[0]*x[1]; }
int main() {
    gsl_set_error_handler_off();
    gsl_rng* rng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_monte_vegas_state* state = gsl_monte_vegas_alloc(2);
    if (!rng || !state) return 2;
    gsl_rng_set(rng, 271828);
    gsl_monte_function f = {&integrand, 2, nullptr};
    double lower[2] = {0, 0}, upper[2] = {1, 1}, value = 0, error = 0;
    int status = gsl_monte_vegas_integrate(&f, lower, upper, 2, 20000, rng, state, &value, &error);
    double bessel = gsl_sf_bessel_J0(1.0);
    gsl_monte_vegas_free(state);
    gsl_rng_free(rng);
    if (status || !std::isfinite(value) || !std::isfinite(error) || error <= 0
        || std::abs(value-1.0/6.0) > std::fmax(8*error, 1e-4)
        || std::abs(bessel-0.7651976865579666) > 1e-14) return 3;
    std::cout << std::setprecision(17) << "{\"integral\":" << value
              << ",\"error\":" << error << ",\"expected\":" << 1.0/6.0
              << ",\"bessel_J0_1\":" << bessel << "}\n";
}
'''


def gsl_probe():
    command = compiler_command()
    compiler = shutil.which(command[0])
    pkg_config, formatter = (shutil.which(name) for name in ("pkg-config", "clang-format"))
    require(compiler, "缺少 C++17 编译器（c++）；macOS 可运行 xcode-select --install")
    require(pkg_config, "缺少 pkg-config；macOS 可运行 brew install gsl pkg-config")
    require(formatter, "缺少 clang-format；请重新运行 setup 安装 Python 依赖")
    gsl_version = run([pkg_config, "--modversion", "gsl"]).strip()
    flags = gsl_flags()
    compiler_version = run([compiler, "--version"]).splitlines()[0]
    format_version = run([formatter, "--version"]).strip()
    require("21.1.8" in format_version.split(), "需要 clang-format 21.1.8：" + format_version)
    with tempfile.TemporaryDirectory(prefix="pqcd-gsl-") as directory:
        source = Path(directory) / "probe.cpp"
        binary = Path(directory) / ("probe.exe" if os.name == "nt" else "probe")
        source.write_text(GSL_SOURCE, encoding="utf-8")
        require("int main()" in run([formatter, "--style=LLVM", str(source)], timeout=10),
                "clang-format 无法格式化 C++ 源码")
        # Argument lists preserve spaces in installation paths and never invoke a shell.
        run([*command, "-std=c++17", str(source), "-o", str(binary), *flags], timeout=40)
        result = json.loads(run([str(binary)], timeout=10))
    require(math.isfinite(result["integral"]) and abs(result["integral"] - 1/6) < 0.001,
            "GSL VEGAS 结果不符合已知积分")
    return {"status": "ok", "compiler": compiler, "compiler_version": compiler_version,
            "gsl_version": gsl_version, "clang_format": format_version, "vegas": result}


async def mcp_probe(plugin, data):
    import asyncio
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async def call(client, name, arguments):
        response = await asyncio.wait_for(client.call_tool(name, arguments), timeout=10)
        require(not response.isError, f"{name}: {response.content}")
        value = response.structuredContent or json.loads(response.content[0].text)
        require(value.get("status") != "error", f"{name}: {value}")
        return value

    environment = dict(os.environ, PQCD_DATA_DIR=str(data))
    # Check the saved configuration, not a developer's interpreter override.
    environment.pop("PQCD_PYTHON", None)
    parameters = StdioServerParameters(command=sys.executable,
        args=["-B", str(plugin / "scripts/launch.py")], env=environment, cwd=str(data))
    async with stdio_client(parameters) as (reader, writer):
        async with ClientSession(reader, writer) as client:
            print('MCP: initialize', file=sys.stderr, flush=True)
            await asyncio.wait_for(client.initialize(), timeout=10)
            print('MCP: list tools', file=sys.stderr, flush=True)
            listing = await asyncio.wait_for(client.list_tools(), timeout=10)
            tools = {tool.name: tool for tool in listing.tools}
            require(set(STAGES) <= tools.keys(), "五工具注册缺失：" + str(sorted(set(STAGES) - tools.keys())))
            for name in STAGES:
                schema = tools[name].inputSchema
                require(schema.get("properties", {}).get("run_id", {}).get("type") == "string"
                        and "run_id" in schema.get("required", []), name + " 输入接口不正确")
            doctor = await call(client, "pqcd_doctor", {})
            print('MCP: doctor returned', file=sys.stderr, flush=True)
            require(doctor["status"] == "ok" and Path(doctor["data_dir"]).resolve() == data,
                    "插件没有使用目标环境：" + str(doctor))
            require(Path(doctor["python"]).absolute() == Path(sys.executable).absolute(),
                    "插件启动了不同的 Python：" + doctor["python"])
            context = await call(client, "pqcd_context", {"states": ["B", "K"]})
            print('MCP: context returned', file=sys.stderr, flush=True)
            require({"B", "K"} <= {row["name"] for row in context["selected_projectors"]}, "LCDA 库读取不完整")

    # Use the same launch/configuration in disposable data for algebra tests.
    # Installation must not leave artificial calculations in the user's runs.
    checks = []
    with tempfile.TemporaryDirectory(prefix="pqcd-algebra-check-") as directory:
        scratch = Path(directory)
        settings = {"python": sys.executable, "runtime_env": {k:v for k,v in os.environ.items() if k.startswith('PQCD_') and k not in ('PQCD_DATA_DIR', 'PQCD_PYTHON')},
                    "path_entries": os.environ.get("PATH", "").split(os.pathsep)}
        (scratch / "config.json").write_text(json.dumps(settings), encoding="utf-8")
        parameters.env = dict(environment, PQCD_DATA_DIR=str(scratch))
        parameters.cwd = str(scratch)
        async with stdio_client(parameters) as (reader, writer):
            async with ClientSession(reader, writer) as client:
                await asyncio.wait_for(client.initialize(), timeout=10)
                for engine in ("native", "sympy"):
                    for mode in ("general", "helicity"):
                        try:
                            result = await call(client, "pqcd_algebra", {
                                "engine": engine, "algebra_backend": mode, "timeout_seconds": 8,
                                "code": "import sys\nx=Symbols('x')\nm=Matrix([[1,2],[3,4]])\n"
                                        "RESULT={'factor_residual':Expand(Factor(x*x-1)-(x*x-1)),"
                                        "'time_trace':DiracTrace(GA(0)*GA(0)),"
                                        "'space_trace':DiracTrace(GA(1)*GA(1)),"
                                        "'matrix':m*m,'mode':GetBackend(),'sympy_loaded':'sympy' in sys.modules}"})
                            value = result["result"]
                            require(value["factor_residual"]["plain"] == "0", "标量因式分解失败")
                            require(value["time_trace"]["plain"] == "4" and value["space_trace"]["plain"] == "-4",
                                    "Dirac 迹不符合度规")
                            require(value["matrix"]["shape"] == [2, 2] and
                                    [[x["plain"] for x in row] for row in value["matrix"]["entries"]]
                                    == [["7", "10"], ["15", "22"]], "矩阵乘法失败")
                            require(value["mode"] == mode and value["sympy_loaded"] == (engine == "sympy"),
                                    "引擎或 Dirac 模式未按指定生效")
                            checks.append({"engine": engine, "mode": mode, "status": "ok"})
                        except Exception as exc:
                            checks.append({"engine": engine, "mode": mode, "status": "error", "error": error_text(exc)})
    return {"status": "ok" if all(x["status"] == "ok" for x in checks) else "error",
            "tools": sorted(tools), "stage_schemas": list(STAGES), "doctor": doctor,
            "library_read": ["B", "K"], "algebra": checks,
            "scope": "MCP handshake, tool schemas, library reads and exact algebra examples; no decay calculation"}


def verify(plugin, data):
    data = Path(data).expanduser().resolve()
    plugin = Path(plugin).resolve()
    report = {"status": "error", "checked_at": datetime.now(timezone.utc).isoformat(),
              "platform": platform.platform(), "plugin": str(plugin), "data_dir": str(data), "checks": []}
    report_path = data / "environment_check.json"
    def save():
        temporary = report_path.with_suffix(".json.tmp")
        temporary.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        temporary.replace(report_path)
    try:
        data.mkdir(parents=True, exist_ok=True)
        # Invalidate any previous passed report immediately, including on failure.
        save()
        config = data / "config.json"
        settings = json.loads(config.read_text(encoding="utf-8")) if config.is_file() else {}
        candidate = data / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        interpreter = Path(settings.get("python") or candidate).expanduser().absolute()
        require(interpreter.is_file(), "计算环境未配置，请先运行 setup.py：" + str(interpreter))
        report["python"] = str(interpreter)
        environment = dict(os.environ, PQCD_DATA_DIR=str(data), PYTHONDONTWRITEBYTECODE="1")
        environment.pop("PQCD_PYTHON", None)
        environment.update(settings.get("runtime_env", {}))
        environment["PATH"] = os.pathsep.join(dict.fromkeys([
            str(interpreter.parent), *settings.get("path_entries", []), *os.environ.get("PATH", "").split(os.pathsep)]))
        runs = data / "runs"
        runs.mkdir(exist_ok=True)
        for location in (data, runs):
            with tempfile.TemporaryDirectory(prefix=".environment-check-", dir=location) as directory:
                probe = Path(directory) / "write-test"
                probe.write_bytes(b"pqcd")
                require(probe.read_bytes() == b"pqcd", "数据目录读写失败：" + str(location))
        report["checks"].append({"name": "data_directory", "status": "ok"})
        save()
        labels = {"packages": "计算库实际导入与 PDF 生成", "gsl": "C++17 编译、GSL 链接及 VEGAS 积分",
                  "mcp": "插件连接、五工具接口及四种代数组合"}
        for name, label in labels.items():
            print("验收：" + label, flush=True)
            started = time.monotonic()
            try:
                output = run([str(interpreter), "-B", str(plugin / "scripts/verify_environment.py"),
                              "--probe", name, "--data-dir", str(data)], env=environment, timeout=60)
                value = json.loads(output)
                require(value.get("status") in ("ok", "error"), "检查结果格式错误")
                check = {"name": name, **value}
            except Exception as exc:
                check = {"name": name, "status": "error", "error": str(exc)}
            check["seconds"] = round(time.monotonic() - started, 3)
            report["checks"].append(check)
            save()
            print(("通过：" if check["status"] == "ok" else "失败：") + label, flush=True)
        report["status"] = "ok" if all(c["status"] == "ok" for c in report["checks"]) else "error"
    except Exception as exc:
        report["error"] = str(exc)
    try:
        save()
    except OSError as exc:
        report["status"] = "error"
        report["report_error"] = str(exc)
    if report["status"] != "ok":
        print("环境验收失败，未完成安装。" + str(report.get("error", "")), file=sys.stderr)
        for check in report["checks"]:
            if check["status"] == "error":
                print(json.dumps(check, ensure_ascii=False, indent=2), file=sys.stderr)
    print("环境验收报告：" + str(report_path), flush=True)
    return 0 if report["status"] == "ok" else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path(os.environ.get("PQCD_DATA_DIR", str(Path.home() / "PQCD_Master_Data"))))
    parser.add_argument("--probe", choices=("packages", "gsl", "mcp"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    plugin = Path(__file__).resolve().parents[1]
    if args.probe:
        try:
            if args.probe == "mcp":
                import asyncio
                value = asyncio.run(mcp_probe(plugin, args.data_dir.expanduser().resolve()))
            else:
                value = {"packages": packages_probe, "gsl": gsl_probe}[args.probe]()
        except Exception as exc:
            import traceback
            traceback.print_exc(file=sys.stderr)
            value = {"status": "error", "error": error_text(exc), "traceback": traceback.format_exc()}
        print(json.dumps(value, ensure_ascii=False))
        return 0  # The coordinator records failed probes as well as successful ones.
    return verify(plugin, args.data_dir)


if __name__ == "__main__":
    sys.exit(main())
