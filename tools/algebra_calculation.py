"""Run AI-written Python against the existing public algebra libraries."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
from pathlib import Path
import sys
import traceback


def describe(value, scalar):
    if value is None or isinstance(value, (str, bool, int, float)):
        return value
    if isinstance(value, dict):
        return {str(k): describe(v, scalar) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [describe(v, scalar) for v in value]
    result = {'type': type(value).__name__, 'plain': str(value)}
    try:
        result['latex'] = scalar.latex(value)
    except (TypeError, ValueError, AttributeError, NotImplementedError):
        pass
    if hasattr(value, 'shape'):
        result['shape'] = list(value.shape)
        if len(value.shape) == 2:
            result['entries'] = [[describe(value[i, j], scalar) for j in range(value.shape[1])]
                                 for i in range(value.shape[0])]
    return result


def run(directory):
    directory = Path(directory)
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'public/src'))
    from symbolic.engine_api import scalar, NAME
    if NAME == 'native':
        import pqcd_algebra_C as algebra
    else:
        import pqcd_algebra_PY as algebra
    from .python_artifact import load_artifact, read_payload, write_artifact
    settings = json.loads((directory / 'execution.json').read_text(encoding='utf-8'))
    assert NAME == settings['engine'], 'Symbol engine mismatch'
    backend = settings['algebra_backend']
    upstream = settings.get('upstream')

    def load_amplitudes(stage='raw'):
        if stage not in ('raw', 'simplified'):
            raise ValueError('Choose raw or simplified amplitudes')
        key = 'amplitudes' if stage == 'raw' else 'simplified'
        path = (upstream or {}).get('artifacts', {}).get(key)
        if not path:
            raise ValueError('No ' + stage + ' amplitude file in the associated run')
        return load_artifact(path)

    namespace = {name: getattr(algebra, name) for name in algebra.__all__}
    namespace.update(A=algebra, sp=scalar, ENGINE=NAME, WORKDIR=directory,
                     UPSTREAM=upstream, LoadAmplitudes=load_amplitudes,
                     ReadPayload=read_payload, LoadArtifact=load_artifact,
                     WriteArtifact=write_artifact, __name__='__pqcd_algebra__',
                     __file__=str(directory / 'calculation.py'))
    stdout, stderr = StringIO(), StringIO()
    result = {'engine': NAME, 'algebra_backend': backend,
              'artifacts': {'script': str(directory / 'calculation.py'),
                            'result': str(directory / 'result.json')}}
    try:
        with redirect_stdout(stdout), redirect_stderr(stderr), algebra.AlgebraBackend(backend):
            exec(compile((directory / 'calculation.py').read_bytes(), namespace['__file__'], 'exec'), namespace)
            result.update(status='ok', result=describe(namespace.get('RESULT'), scalar))
    except Exception as exc:
        result.update(status='error', error=f'{type(exc).__name__}: {exc}', traceback=traceback.format_exc())
    result.update(stdout=stdout.getvalue(), stderr=stderr.getvalue())
    (directory / 'result.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    return result
