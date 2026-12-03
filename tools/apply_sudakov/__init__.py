"""Fourier transform, external-parton evolution and convolution assembly."""
from __future__ import annotations
import json
from pathlib import Path
from ..common import _safe, output_path, run_worker


def apply_sudakov(spec: str, amplitudes: str, output: str,
                  scheme: str = 'source', parameters: dict | None = None,
                  strategy: str | None = None) -> str:
    try:
        if scheme != 'source' or parameters:
            raise ValueError('Evolution is assembled from declared external partons and graph routing using the source profile')
        source, upstream, target = _safe(spec), _safe(amplitudes), output_path(output)
        if target.suffix != '.py':
            raise ValueError('Stage four exports Python convolutions; use a .py output path')
        if not source.is_file() or not upstream.is_file():
            raise ValueError('Missing task or simplified amplitude input')
        if target.exists():
            raise ValueError('Output already exists')
        target.parent.mkdir(parents=True, exist_ok=True)
        # A failed export can leave its editable note while no calculation
        # artifact exists. Preserve that draft before retrying this stage;
        # completed Python handoffs are never overwritten.
        from ..stage_note import note_path
        previous_note=note_path(target)
        if previous_note.exists():
            attempt=1
            backup=previous_note.with_name(previous_note.stem+'.failed-'+str(attempt)+'.tex')
            while backup.exists():
                attempt+=1
                backup=previous_note.with_name(previous_note.stem+'.failed-'+str(attempt)+'.tex')
            previous_note.rename(backup)
        arguments = [str(source), str(upstream), str(target)]
        arguments.extend([str(_safe(strategy)) if strategy else '',scheme])
        result = run_worker("apply_sudakov.py", arguments, target.parent)
        from ..stage_note import note_path
        note = note_path(target)
        success = result.returncode == 0 and target.is_file() and note.is_file()
        return json.dumps({'status': 'ok' if success else 'error',
                           'tool': 'apply_sudakov', 'output': str(target),
                           'artifacts': {'sudakov': str(target), 'note_tex': str(note),
                                         'sudakov_note_tex': str(note)} if success else {},
                           'stdout': result.stdout[-4000:], 'stderr': result.stderr[-4000:]}, ensure_ascii=False)
    except Exception as exc:
        return json.dumps({'status': 'error', 'tool': 'apply_sudakov', 'error': str(exc)}, ensure_ascii=False)
