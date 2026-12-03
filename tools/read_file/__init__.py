"""read_file 工具：读取文本文件并加行号。"""
from ..common import _safe


def read_file(path: str, max_lines: int = 200) -> str:
    p = _safe(path)
    if not p.exists():
        return f"文件不存在：{path}"
    lines = p.read_text().splitlines()
    body = "\n".join(f"{i+1}: {l}" for i, l in enumerate(lines[:max_lines]))
    if len(lines) > max_lines:
        body += f"\n... (共 {len(lines)} 行，已截断)"
    return body
