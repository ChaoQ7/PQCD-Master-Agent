"""PQCD Master 工具注册表。

这里只注册共享阶段实现，不共享物理验收状态。
X-diagram 由统一 worker 直接调用 diagram_engine.write，使用原规划 YAML。
"""
from .read_file import read_file
from .generate_amplitudes import generate_amplitudes
from .simplify_amplitudes import simplify_amplitudes
from .apply_sudakov import apply_sudakov
from .numeric_evaluate import numeric_evaluate


TOOLS_IMPL = {
    "read_file": read_file,
    "generate_amplitudes": generate_amplitudes,
    "simplify_amplitudes": simplify_amplitudes,
    "apply_sudakov": apply_sudakov,
    "numeric_evaluate": numeric_evaluate,
}

__all__ = ["TOOLS_IMPL"]
