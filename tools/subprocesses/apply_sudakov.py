"""One fourth-stage coordinator for all saved amplitude representations."""
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]),str(HERE.parent/'public/src')]
from symbolic.engine_api import algebra
from symbolic.reporting.calculation_record import expression
from tools.python_artifact import load_artifact
from tools.strategy import load_strategy


def main():
    import yaml
    plan_path,source,target=map(Path,sys.argv[1:4])
    if target.suffix != '.py':raise ValueError('Stage four exports a .py calculation file')
    strategy_path=Path(sys.argv[4]) if len(sys.argv)>4 and sys.argv[4] else None
    scheme=sys.argv[5] if len(sys.argv)>5 else 'source'
    if scheme!='source':raise ValueError('Evolution is assembled from external partons and saved graph routing')
    if plan_path.suffix not in ('.yaml','.yml') or source.suffix!='.py':
        raise ValueError('Stage four requires original plan.yaml and amplitudes.simplified.py; strategy.yaml and sibling feynman.cxz are also read')
    payload,objects=load_artifact(source)
    if payload.get('status')!='simplified' or not payload.get('algebra_simplified'):
        raise ValueError('Stage four requires simplified upstream amplitudes')
    saved={}
    def save(value):
        record=expression(value);saved[id(record)]=value;return record
    from tools.apply_sudakov.assembly import assemble
    with algebra.AlgebraBackend(payload['algebra_backend']):
        result=assemble(yaml.safe_load(plan_path.read_text()),load_strategy(strategy_path),payload,objects,
                        source,strategy_path,source.parent/'feynman.cxz',save,lambda r:saved[id(r)])
    from tools.stage_note import write_bspace_note, write_projection_note
    if result['status']=='assembled':write_bspace_note(result,target,saved)
    else:write_projection_note(result,target,saved)
    from tools.convolution_artifact import write_convolution_artifact
    write_convolution_artifact(target,result,saved)
    if result['status']!='assembled':raise ValueError('Physical basis does not reconstruct every supplied component; residuals saved in '+str(target))
    print('Assembled per-graph, per-LCDA impact-space convolutions:',target)


if __name__=='__main__':main()
