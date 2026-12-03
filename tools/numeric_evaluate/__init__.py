"""Stage five: generate C++; compile and integrate when the task requests values."""
from __future__ import annotations
import json
from ..common import _safe, output_path, run_worker


def numeric_evaluate(expression: str, parameters: dict | None = None,
                     output: str | None = None, *, integrate: bool = True) -> str:
    try:
        if type(integrate) is not bool: raise ValueError('integrate must be a boolean')
        source=_safe(expression)
        target=output_path(output or 'numeric.json')
        if not source.is_file(): raise ValueError('Missing stage-four input')
        if target.exists(): raise ValueError('Output already exists')
        target.parent.mkdir(parents=True,exist_ok=True)
        program=target.parent/'numerical_program'
        if integrate and program.is_dir():
            # A failed compile/check can leave complete generated sources.
            # Preserve that attempt before regenerating with repaired code.
            attempt=1
            backup=program.with_name(program.name+'.previous-'+str(attempt))
            while backup.exists():
                attempt+=1
                backup=program.with_name(program.name+'.previous-'+str(attempt))
            program.rename(backup)
        result=run_worker('numeric_evaluate.py',[str(source),str(target),
                          json.dumps(parameters or {},allow_nan=False),
                          'integrate' if integrate else 'generate'],target.parent)
        success=result.returncode==0 and (target.is_file() if integrate else (program/'manifest.json').is_file())
        artifacts={'numerical_program':str(program)}
        if integrate:artifacts['numeric']=str(target)
        return json.dumps({'status':'ok' if success else 'error',
                           'tool':'numeric_evaluate','output':str(target if integrate else program),
                           'operation':'integrate' if integrate else 'generate',
                           'compiled':success and integrate,'integration_performed':success and integrate,
                           'artifacts':artifacts if success else {},
                           'stdout':result.stdout[-4000:],'stderr':result.stderr[-4000:]},ensure_ascii=False)
    except Exception as exc:
        return json.dumps({'status':'error','tool':'numeric_evaluate','error':str(exc)},ensure_ascii=False)
