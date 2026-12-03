"""Contract and simplify the supplied amplitudes without auditing their derivation."""
from __future__ import annotations
import json
from pathlib import Path

from ..common import _safe, output_path, run_worker


def simplify_amplitudes(plan: str, amplitudes: str, output: str | None = None) -> str:
    try:
        source = _safe(amplitudes)
        plan_path = _safe(plan)
        if source.suffix != '.py' or plan_path.suffix not in ('.yaml', '.yml'):
            raise ValueError('Stage three requires planning YAML and amplitude Python')
        target = output_path(output or (source.stem + ('.simplified.py' if source.suffix == '.py' else '.simplified.json')))
        if not source.is_file() or target.exists():
            raise ValueError('Input missing or output already exists')
    except Exception as exc:
        return json.dumps({'status': 'error', 'tool': 'simplify_amplitudes',
                           'error': str(exc)}, ensure_ascii=False)

    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        completed = run_worker("simplify_amplitudes.py",
                             [str(plan_path), str(source), str(target)], target.parent)
    except Exception as exc:
        return json.dumps({'status': 'error', 'tool': 'simplify_amplitudes',
                           'error': f'{type(exc).__name__}: {exc}'}, ensure_ascii=False)

    if completed.returncode != 0:
        try:
            detail=json.loads(completed.stdout.strip().splitlines()[-1])
        except (ValueError,IndexError):
            detail={'error':completed.stderr.strip().splitlines()[-1] if completed.stderr.strip() else 'Algebra worker returned no diagnostic'}
        return json.dumps({'status': 'error', 'tool': 'simplify_amplitudes',
                           'error':detail.get('error') or str(detail.get('errors',detail)),
                           'stdout': completed.stdout[-4000:],
                           'stderr': completed.stderr[-4000:]}, ensure_ascii=False)
    try:
        record = json.loads(completed.stdout.strip().splitlines()[-1])
    except (ValueError, IndexError, TypeError) as exc:
        return json.dumps({'status': 'error', 'tool': 'simplify_amplitudes',
                           'error': f'化简结果不是合法 JSON：{type(exc).__name__}: {exc}'}, ensure_ascii=False)
    return json.dumps(record, ensure_ascii=False)
