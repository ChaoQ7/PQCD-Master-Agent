"""Task-defined calculation records and standalone report entry point."""
from utils.layout import project_path
from pathlib import Path
from datetime import datetime, timezone
from symbolic.engine_api import scalar as sp, NAME as SYMBOL_ENGINE
from .calculation_record import SCHEMA, item
from utils.io_utils import sha256


def calculation_record(calculation, checks, context=None):
    from core_architecture.process_backend import IMPLEMENTATION_FILES
    spec=calculation.definitions.spec
    calc=calculation
    sections=[{'id':'result','title':'本次过程的计算结果','items':[
        item('form-'+k,k,v) for k,v in calc.forms.items()]},
        {'id':'graphs','title':'逐图投影系数','items':[
            item(e['graph']['id']+'-'+k,k,v,graph_id=e['graph']['id']) for e in calc.graphs for k,v in e['coefficients'].items()]}]
    root=Path(__file__).resolve().parents[3]
    return {'schema':SCHEMA,'title':spec['channel']+'：任务定义驱动的符号计算',
        'created_at':datetime.now(timezone.utc).isoformat(),'engine_version':sp.__version__,
        'symbol_engine':SYMBOL_ENGINE,
        'algebra_backend':calc.backend,
        'scope':'四维 qqbar 零圈矢量/张量流；按本次声明的投影、近似和输出基底计算。',
        'assumptions':spec.get('approximations',[]),'symbols':[], 'sections':sections,'checks':checks,
        'pending':['输入投影、LCDA 相位及近似的物理适用性需由 AI 审查与人工审查确认。',
                   '演化函数和分布振幅是声明的外部输入；未计算 NLO 圈图或数值积分。'],
        'sources':[{'path':project_path(root, p).relative_to(root).as_posix(),
                    'sha256':sha256(project_path(root, p))} for p in IMPLEMENTATION_FILES],
            'input_specification':spec,'workflow_context':context}


def main():
    import argparse
    from core_architecture.graph_enumerator import populate_generated_graphs
    from symbolic.process_calculation import ProcessCalculation
    from symbolic.validation.process_checks import verify
    from validation.specification import SpecificationValidator
    from utils.io_utils import read_json, write_json
    from utils.graph_input import read_spec, write_graph_input
    from utils.revisions import fingerprint
    from .calculation_record import expression
    from .latex_report import write_package
    parser=argparse.ArgumentParser(description='Compute and report explicit task input; no AI is called by this command.')
    parser.add_argument('--spec',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--compile',action='store_true')
    parser.add_argument('--algebra-backend',choices=['helicity','general'],default='helicity')
    parser.add_argument('--lcda',type=Path,nargs='*',default=[],
                        help='External .cq LCDA files with Python-form projector terms')
    args=parser.parse_args()
    root=Path(__file__).resolve().parents[3]
    spec=populate_generated_graphs(read_spec(args.spec, lcda_paths=args.lcda))
    from tools.feynman_rules import get_rules
    validation=SpecificationValidator(read_json(project_path(root, 'schemas/channel_spec.schema.json')),get_rules()).validate(spec)
    if validation['status']!='pass': raise ValueError('Specification validation failed: '+str([c for c in validation['checks'] if c['status']!='pass']))
    calc=ProcessCalculation(spec,backend=args.algebra_backend); checks=verify(calc)
    context={'mode':'explicit_input_no_AI_review','spec_sha256':fingerprint(spec),
             'algebra_backend':calc.backend}
    record=calculation_record(calc,checks,context)
    manifest=write_package(record,args.output_dir,compile=args.compile)
    write_graph_input(args.output_dir/'channel_spec.json', spec)
    for path in sorted(args.output_dir.glob('channel_spec.*')):
        manifest['files'][path.name] = sha256(path)
    for name,value in [('process_definitions.json',spec['process_definitions']),
        ('form_factors.json',{'context':context,'form_factors':{k:expression(v) for k,v in calc.forms.items()}}),
        ('amplitudes.json',{'context':context,'amplitudes':[{'graph_id':e['graph']['id'],
            'expression':expression(e['built'].amplitude),'raw_trace':expression(e['built'].raw_trace)} for e in calc.graphs]})]:
        write_json(args.output_dir/name,value); manifest['files'][name]=sha256(args.output_dir/name)
    write_graph_input(args.output_dir/'feynman.cxz', spec)
    for path in sorted(args.output_dir.glob('feynman.*')):
        manifest['files'][path.name] = sha256(path)
    write_json(args.output_dir/'manifest.json',manifest)
    print('checks='+manifest['machine_status']+'; pdf_compiled='+str(manifest['pdf_compiled']))
    return 0 if manifest['machine_status']=='pass' and (not args.compile or manifest['pdf_compiled']) else 1


if __name__=='__main__': raise SystemExit(main())
