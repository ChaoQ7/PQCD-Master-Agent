"""Graph-file -> symbolic-LCDA note and self-contained Python amplitudes."""
from pathlib import Path
from utils.io_utils import read_json, write_json

from tools.common import RESOURCES
from tools.tensor_amplitude import spin_cycles,spin_contractions


def calculate_staged_amplitudes(path, *, backend='helicity', strategy=None):
    """Construct symbolic projectors first, then substitute CQ matrices only."""
    manifest_path = Path(path).with_suffix('.inputs.json')
    from tools.planned_amplitude import load_stages
    stages = load_stages(path, strategy=strategy)
    kinematics = None
    manifest = read_json(manifest_path) if manifest_path.is_file() else {}
    plan_name = manifest.get('planning_yaml', manifest.get('plan'))
    plan_fingerprint = None
    element = None
    if plan_name:
        from tools.python_artifact import planning_fingerprint
        import yaml
        plan=yaml.safe_load((Path(path).parent / plan_name).read_text(encoding='utf-8'))
        plan_fingerprint = planning_fingerprint(plan)
        from tools.matrix_element import declaration
        element=declaration(plan)
        for network in stages['symbolic']+stages['expanded']:
            network['metadata']['matrix_element']=element
    return dict(backend=backend, input_hashes=stages['input_hashes'],
                pqcd_reduction=stages.get('pqcd_reduction'),
                kinematics=kinematics, plan_fingerprint=plan_fingerprint,matrix_element=element,
                tensor_networks=stages['expanded'], symbolic_networks=stages['symbolic'],
                lcda_expansions=stages['projectors'], reduction_adapter=None,
                external_lcda_measure=stages['measure'],
                graph_source=str(Path(path).resolve()))


def calculate_amplitudes(path, *, backend='helicity'):
    """Construct generic endpoint tensors; Dirac reduction belongs to stage three."""
    return calculate_staged_amplitudes(path, backend=backend)


def amplitude_record(result):
    if 'tensor_networks' in result:
        record = {'status':'generated','representation':'momentum_space_tensor_amplitudes',
                'algebra_backend':result['backend'],'input_hashes':result['input_hashes'],
                'hard_kernel_approximations_applied':False,'algebra_simplified':False,
                'amplitudes':[{'graph_id':n['metadata']['graph_id'],'expression':n,
                    'raw_trace':dict(op='IndexedBaryonContraction' if any(f['rule_id']=='baryon_projector' for f in n['factors']) else 'ProductOfDiracTraces', **spin_contractions(n)),
                    'denominators':[{'rule_id':f['rule_id'],'momentum':f['bindings']['momentum'],
                        'mass':f['bindings'].get('mass','0'),'i0':f['bindings']['i0']}
                        for f in n['factors'] if f['rule_id'].endswith('_propagator')],
                    'matrix_order':spin_contractions(n) if any(f['rule_id']=='baryon_projector' for f in n['factors']) else spin_cycles(n),'internal_momenta':n['metadata']['internal_momenta'],
                    'routing_residuals':n['metadata']['routing_residuals'],
                    'normalization':n['metadata']['normalization']} for n in result['tensor_networks']]}
        record['pqcd_reduction']=result.get('pqcd_reduction')
        if 'symbolic_networks' in result:
            from tools.convolution_measure import convolution_record
            record.update(lcda_stage='expanded', dirac_traces_evaluated=False,
                internal_steps=['symbolic_lcda_assembly', 'explicit_lcda_substitution'],
                symbolic_amplitudes=[{'graph_id':n['metadata']['graph_id'], 'expression':n}
                                     for n in result['symbolic_networks']],
                lcda_expansions=result['lcda_expansions'], graph_source=result['graph_source'],
                reduction_adapter=result['reduction_adapter'],
                kinematics=result.get('kinematics'), plan_fingerprint=result.get('plan_fingerprint'),
                matrix_element=result.get('matrix_element'),
                external_lcda_measure=result['external_lcda_measure'],
                convolutions=[dict(graph_id=n['metadata']['graph_id'],
                    expression=convolution_record(result['external_lcda_measure'],n['metadata']['graph_id']))
                    for n in result['tensor_networks']])
        return record
    raise ValueError('Expected generic endpoint tensor amplitudes')


def main():
    import argparse
    from datetime import datetime
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('graphs', type=Path, help='Stored endpoint CXZ with original planning YAML and library definitions')
    parser.add_argument('--output', type=Path, help='Defaults to a new directory under CPQCD/artifacts/amplitudes')
    parser.add_argument('--algebra-backend', choices=['helicity', 'general'], default='helicity')
    parser.add_argument('--strategy', type=Path, help='Original strategy YAML, including the optional pQCD reduction switch')
    args = parser.parse_args()
    output = args.output or RESOURCES.parent / 'artifacts/amplitudes' / datetime.now().strftime('%Y%m%d_%H%M%S_%f') / 'amplitudes.py'
    if output.resolve() == args.graphs.resolve() or output.resolve() in {
            p.resolve() for p in args.graphs.parent.iterdir()
            if p.suffix.lower() in ('.json','.yaml','.yml','.cxz','.cq') and not p.name.endswith('.amplitudes.json')}:
        parser.error('Amplitude output must not overwrite input/configuration files')
    try:
        result = calculate_staged_amplitudes(args.graphs, backend=args.algebra_backend,strategy=args.strategy)
        from tools.amplitude_note import write_note
        note = write_note(result['symbolic_networks'], output.with_name(output.stem + '.note.tex'),
                          diagram_pdf=args.graphs.with_suffix('.pdf'), measure=result['external_lcda_measure'])
        payload = amplitude_record(result)
        payload['note'] = {k: {'path': v, 'editable': True} for k, v in note.items()}
        if output.suffix == '.py':
            from tools.python_artifact import write_tensor_artifact
            write_tensor_artifact(output,payload)
        else:
            write_json(output, payload)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        parser.exit(2, 'Amplitude input error: ' + str(exc) + '\n')
    print('Generated ' + str(len(result['tensor_networks'])) + ' LCDA-expanded tensor amplitudes and symbolic note: ' + str(output.resolve()))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
