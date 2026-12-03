import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE.parent / "public" / "src"))

from tools.simplify_amplitudes.calculation import simplify_amplitudes
if __name__ == '__main__':
    result = simplify_amplitudes(*sys.argv[1:])
    print(result)
    import json
    raise SystemExit(0 if json.loads(result)['status'] == 'ok' else 2)
