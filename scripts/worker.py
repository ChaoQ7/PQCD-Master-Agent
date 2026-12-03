#!/usr/bin/env python3
"""Isolated process: engine choice and shared tool state cannot leak between runs."""
import json
from pathlib import Path
import sys

PLUGIN = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PLUGIN))
sys.path.insert(0, str(PLUGIN / 'tools/public/src'))
sys.path.insert(0, str(PLUGIN))
from workflow import STAGE_IMPLEMENTATIONS, normalize_record


def run(action, directory):
    return normalize_record(_run(STAGE_IMPLEMENTATIONS.get(action, action), directory))


def _run(action, directory):
    import yaml
    if action == 'algebra':
        from tools.algebra_calculation import run as calculate
        return calculate(directory)
    if action in {"validate", "prepare"}:
        plan = yaml.safe_load((directory / "plan.yaml").read_text(encoding="utf-8"))
        strategy = yaml.safe_load((directory / "strategy.yaml").read_text(encoding="utf-8"))
        contract_path = directory / 'task_contract.json'
        contract = json.loads(contract_path.read_text(encoding='utf-8')) if contract_path.is_file() else None
        from tools.planning_validation import inspect_plan, PlanningValidationError
        validation = inspect_plan(plan,strategy,task_contract=contract,diagram_dry_run=True)
        validation_path = directory / 'planning_validation.json'
        validation_path.write_text(json.dumps(validation,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        if validation['status'] == 'fail':
            return {'status':'error','error':str(PlanningValidationError(validation)),
                    'planning_validation':validation}
        if action == 'validate':
            return {'status':'ok','planning_validation':validation}
        # The gate above owns all plan/library/coordinate checks in both hosts.
        from tools.flavor_components import resolve_interaction
        interaction = resolve_interaction(plan)
        snapshot = directory / 'selected.interaction.json'
        snapshot.write_text(json.dumps(interaction, ensure_ascii=False, indent=2), encoding='utf-8')
        source = directory / 'input.yaml'
        source.write_text(yaml.safe_dump(plan, allow_unicode=True, sort_keys=False), encoding='utf-8')
        frozen=['plan.yaml','strategy.yaml','input.yaml','selected.interaction.json','planning_validation.json']
        if contract_path.is_file():frozen.append('task_contract.json')
        return {'status':'ok', 'input_path':str(source), 'interaction_path':str(snapshot),
            'frozen_files':frozen,
            'input_binding':'endpoint_tensors',
            'planning_validation':validation,
            'kinematics_check':validation.get('kinematics',{}),
            'convolution_coordinate_checks':[row.get('coordinate_check') for row in validation['checks']
                if row.get('kind')=='convolution.coordinates'],
            'capabilities':{name:True for name in STAGE_IMPLEMENTATIONS.values()},
            'capability_policy':'Each stage checks its actual input operations; availability is not a promise of completion'}
    from tools import TOOLS_IMPL
    work = directory / "exec"
    work.mkdir(exist_ok=True)
    plan = yaml.safe_load((directory / "plan.yaml").read_text(encoding="utf-8"))
    settings = json.loads((directory / "execution.json").read_text(encoding="utf-8"))
    algebra_backend = settings.get("algebra_backend", "general")
    if action == 'pqcd_reduction':
        from tools.pqcd_reduction import write_report
        return write_report(directory)
    if action == 'apply_sudakov':
        return json.loads(TOOLS_IMPL[action](str(directory/'plan.yaml'),
            str(work/'amplitudes.simplified.py'),str(work/'sudakov.py'),
            strategy=str(directory/'strategy.yaml')))
    if action == 'numeric_evaluate':
        return json.loads(TOOLS_IMPL[action](str(work/'sudakov.py'),
            plan['output'].get('numeric_parameters',{}),str(work/'numeric.json'),
            integrate='numerical_result' in plan['output']['items']))
    if action=='generate_diagrams':
        text=(directory/'input.yaml').read_text(encoding='utf-8')
        from diagram_engine import write
        return write(text,work,json.loads((directory/'selected.interaction.json').read_text()))
    arguments = {
        "generate_amplitudes": [str(work / "feynman.cxz"), str(work / "amplitudes.py")],
        "simplify_amplitudes": [str(directory / "plan.yaml"), str(work / "amplitudes.py"), str(work / "amplitudes.simplified.py")],
        
    }
    kwargs = {"strategy": str(directory / "strategy.yaml")} if action == "apply_sudakov" else {}
    if action == "generate_amplitudes":
        kwargs["algebra_backend"] = algebra_backend
        kwargs['strategy']=str(directory/'strategy.yaml')
    result = json.loads(TOOLS_IMPL[action](*arguments[action], **kwargs))
    artifacts = {
        "generate_diagrams": {"feynman": str(work / "feynman.cxz"), "inputs": str(work / "feynman.inputs.json"), "pdf": str(work / "feynman.pdf")},
        "generate_amplitudes": {"amplitudes": str(work / "amplitudes.py")},
        "simplify_amplitudes": {"simplified": str(work / "amplitudes.simplified.py")},
        "apply_sudakov": {"sudakov": str(work / "sudakov.py")},
    }
    if result.get("status") == "ok":
        result["artifacts"] = {**artifacts[action], **result.get('artifacts', {})}
    return result


if __name__ == "__main__":
    try:
        result = run(sys.argv[1], Path(sys.argv[2]))
    except Exception as exc:
        import traceback
        traceback.print_exc(file=sys.stderr)
        result = {"status": "error", "error": f"{type(exc).__name__}: {exc}"}
    print(json.dumps(result, ensure_ascii=False, allow_nan=False), flush=True)
    sys.exit(0 if result.get("status") == "ok" else 2)
