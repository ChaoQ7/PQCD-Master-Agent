"""generate_amplitudes 工具：调用本地 PQCD 副本生成逐图动量空间振幅。"""
import json
import subprocess

from ..common import _safe, output_path, run_worker


def generate_amplitudes(graphs: str, output: str, algebra_backend: str = "general", strategy: str | None = None) -> str:
    if algebra_backend not in ("helicity", "general"):
        return json.dumps({"status": "error", "tool": "generate_amplitudes",
                           "error": "algebra_backend 只能是 helicity 或 general"},
                          ensure_ascii=False)
    try:
        source = _safe(graphs)
        target = output_path(output)
        if target.suffix != '.py':
            raise ValueError('Stage two outputs only a Python amplitude file')
    except Exception as exc:
        return json.dumps({"status": "error", "tool": "generate_amplitudes",
                           "error": f"{type(exc).__name__}: {exc}"}, ensure_ascii=False)
    if not source.is_file():
        return json.dumps({"status": "error", "tool": "generate_amplitudes",
                           "error": f"输入不存在：{source}"}, ensure_ascii=False)
    if target.exists():
        return json.dumps({"status": "error", "tool": "generate_amplitudes",
                           "error": f"输出已存在，拒绝覆盖：{target}"}, ensure_ascii=False)
    target.parent.mkdir(parents=True, exist_ok=True)
    arguments = [str(source), "--output", str(target), "--algebra-backend", algebra_backend]
    if strategy is not None:
        arguments.extend(['--strategy',str(_safe(strategy))])
    try:
        completed = run_worker("generate_amplitudes.py", arguments, target.parent)
    except subprocess.TimeoutExpired:
        return json.dumps({"status": "error", "tool": "generate_amplitudes",
                           "error": "生成振幅超时", "output": str(target)},
                          ensure_ascii=False)
    record = {"status": "ok" if completed.returncode == 0 and target.exists() else "error",
              "tool": "generate_amplitudes", "output": str(target),
              "returncode": completed.returncode,
              "stdout": completed.stdout[-4000:], "stderr": completed.stderr[-4000:]}
    if record["status"] == "ok":
        try:
            if target.suffix == '.py':
                from ..python_artifact import read_payload
                payload = read_payload(target)
            else:
                payload = json.loads(target.read_text(encoding='utf-8'))
            record.update({
                "representation": payload.get("representation"),
                "n_amplitudes": len(payload.get("amplitudes", [])),
                "graph_ids": [entry.get("graph_id") for entry in payload.get("amplitudes", [])],
                "input_hashes": payload.get("input_hashes", {}),
                "internal_steps": payload.get('internal_steps', []),
                "artifacts": {"amplitudes": str(target),
                              "amplitudes_note_tex": str(target.with_name(target.stem + '.note.tex')),
                              "note_tex": str(target.with_name(target.stem + '.note.tex'))},
            })
            reduction=target.parent/'pqcd.reduction.json'
            if reduction.is_file():
                report=json.loads(reduction.read_text())
                record['pqcd_reduction']=report
                record['artifacts']['pqcd_reduction']=str(reduction)
        except (OSError, ValueError, TypeError) as exc:
            record["status"] = "error"
            record["error"] = f"无法读取生成的振幅：{type(exc).__name__}: {exc}"
    else:
        detail=completed.stderr.strip() or completed.stdout.strip()
        record["error"] = detail.splitlines()[-1] if detail else 'Amplitude worker returned no diagnostic'
    return json.dumps(record, ensure_ascii=False)
