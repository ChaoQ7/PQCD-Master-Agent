"""工具包共享的路径、路径守卫和本地 PQCD 子进程调用。"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE
SANDBOX = Path(os.environ.get("PQCD_RUNS_DIR", str(Path.home() / "PQCD_Master_Data/runs"))).expanduser().resolve()
SANDBOX.mkdir(parents=True, exist_ok=True)
PQCD = (HERE / "tools" / "public").resolve()
RESOURCES = (HERE / "resources").resolve()
FEYNMAN = (HERE / "library" / "feynman").resolve()
WORKERS = (HERE / "tools" / "subprocesses").resolve()
LCDA_LIBRARY = Path(os.getenv("PQCD_LCDA_LIBRARY", str(HERE / "library" / "lcda"))).resolve()


def _safe(path_str: str) -> Path:
    """把输入路径限制在 AItest 或本地 PQCD 内，并拒绝 .env。"""
    p = (ROOT / path_str).resolve() if not os.path.isabs(path_str) else Path(path_str).resolve()
    if not p.is_relative_to(ROOT) and not p.is_relative_to(PQCD) and not p.is_relative_to(SANDBOX) and not p.is_relative_to(LCDA_LIBRARY):
        raise PermissionError(f"越界访问：{path_str}")
    if p.name == ".env" or p.suffix == ".env":
        raise PermissionError("不向模型读取密钥配置")
    return p


def output_path(path_str: str) -> Path:
    """输出必须落在 PQCD_Master/runs 下；相对路径按该目录解析。"""
    target = Path(path_str)
    if not target.is_absolute():
        target = (SANDBOX / target).resolve()
    target = _safe(str(target))
    if not target.is_relative_to(SANDBOX):
        raise PermissionError("输出必须放在 PQCD_Master/runs 下")
    return target


def run_worker(script: str, arguments: list[str], cwd: Path) -> subprocess.CompletedProcess:
    """用当前解释器调用 tools/subprocesses 下的入口，统一环境。"""
    environment = os.environ.copy()
    environment["PYTHONPATH"] = os.pathsep.join((str(HERE), str(PQCD / "src"), environment.get("PYTHONPATH", "")))
    environment.setdefault("CPQCD_SYMBOL_ENGINE", "sympy")
    return subprocess.run(
        [sys.executable, str(WORKERS / script), *arguments],
        cwd=str(cwd), capture_output=True, text=True, stdin=subprocess.DEVNULL,
        timeout=int(os.getenv("PQCD_TIMEOUT", "300")), env=environment,
    )
