"""One deterministic preparation check shared by the planner and tool host.

This module checks the submitted data, not a model's prose about the data.
The topology dry run constructs no artifacts and evaluates no amplitudes.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys


VERSION = 'pqcd.planning-validation.v1'


class PlanningValidationError(ValueError):
    """A failed report remains available to callers for structured feedback."""
    def __init__(self, report):
        self.report = report
        failures = [row for row in report.get('checks', []) if row.get('status') == 'fail']
        detail = '; '.join(row.get('location', '') + ': ' + row.get('detail', '')
                           for row in failures[:8])
        super().__init__('Planning validation failed: ' + detail)


def _check(kind, status, location, detail, **evidence):
    return dict(kind=kind, status=status, location=location, detail=str(detail), **evidence)


def _report(checks, **extra):
    counts = {}
    for check in checks:
        status = check.get('status', 'unverified')
        counts[status] = counts.get(status, 0) + 1
    status = 'fail' if counts.get('fail') else 'warn' if any(
        counts.get(key) for key in ('warn', 'unverified', 'skip', 'conditional')) else 'pass'
    return dict(version=VERSION, status=status, checks=checks, counts=counts,
                scope='input structure, frozen task, library bindings, actual momenta and tree topology; '
                      'no amplitudes or numerical integration', **extra)


def _engine_root():
    """Support flat standalone tools and plugin runtime/tools without aliases."""
    runtime = Path(__file__).resolve().parents[1]
    return runtime if (runtime / 'diagram_engine.py').is_file() else runtime.parent


def _isolated_inspection(plan, strategy, **options):
    """Do not inject a second ``tools`` package into the host interpreter.

    The legacy diagram engine imports ``tools`` and ``interaction_library`` by
    absolute name. Plugin bridge imports use ``runtime.tools``. Resolve that
    boundary in a short child process rather than mutating host sys.path or
    replacing sys.modules entries belonging to another loaded package.
    """
    runtime = Path(__file__).resolve().parents[1]
    engine = _engine_root()
    code = (
        'import json,sys; '
        'sys.path[:0]=json.loads(sys.argv[1]); '
        'from tools.planning_validation import inspect_plan; '
        'request=json.load(sys.stdin); '
        'print(json.dumps(inspect_plan(**request),ensure_ascii=False,allow_nan=False))'
    )
    request = dict(plan=plan, strategy=strategy, **options)
    environment = os.environ.copy()
    environment['PYTHONDONTWRITEBYTECODE'] = '1'
    for name in list(environment):
        if name.startswith(('OPENAI_', 'OPENAI_REVIEW_', 'DEEPSEEK_', 'ANTHROPIC_')):
            environment.pop(name, None)
    interpreter = environment.get('PQCD_PYTHON') or sys.executable
    try:
        completed = subprocess.run([interpreter, '-B', '-c', code,
            json.dumps([str(runtime), str(engine), str(runtime/'tools/public/src')])], input=json.dumps(request, allow_nan=False),
            cwd=engine, env=environment, capture_output=True, text=True, timeout=90)
        if completed.returncode:
            return _report([_check('validation.runtime', 'fail', 'validation',
                'Validation worker failed: ' + completed.stderr[-2000:])])
        return json.loads(completed.stdout)
    except (OSError, subprocess.TimeoutExpired, ValueError) as error:
        return _report([_check('validation.runtime', 'fail', 'validation',
            'Validation worker unavailable: ' + type(error).__name__ + ': ' + str(error))])


def _evolution_reference_checks(plan,require_nonlocal):
    """Use the actual stage reader without loading an algebra runtime into the host."""
    if importlib.util.find_spec('symbolic') is not None:
        from .apply_sudakov.engine import preflight_references
        return preflight_references(plan,require_nonlocal=require_nonlocal)
    runtime=Path(__file__).resolve().parents[1]
    code=('import json,sys; sys.path[:0]=json.loads(sys.argv[1]); '
          'from tools.apply_sudakov.engine import preflight_references; '
          'request=json.load(sys.stdin); '
          'print(json.dumps(preflight_references(**request),ensure_ascii=False,allow_nan=False))')
    environment=os.environ.copy()
    for key in list(environment):
        if key.startswith(('OPENAI_','DEEPSEEK_','ANTHROPIC_')):environment.pop(key,None)
    result=subprocess.run([environment.get('PQCD_PYTHON') or sys.executable,'-B','-c',code,
        json.dumps([str(runtime),str(_engine_root()),str(runtime/'tools/public/src')])],
        input=json.dumps(dict(plan=plan,require_nonlocal=require_nonlocal),allow_nan=False),
        cwd=_engine_root(),env=environment,capture_output=True,text=True,timeout=60)
    if result.returncode:raise ValueError('Stage-four reference precheck failed: '+result.stderr[-1500:])
    return json.loads(result.stdout)


def selected_library(plan, library=None):
    """Read the actual records required by this plan, without scanning prose.

    ``library`` can supply an already loaded, trusted inventory. The shape is
    the same as the planner's library evidence: projectors/numerical_models.
    """
    if library is not None:
        return deepcopy(library)
    runtime = Path(__file__).resolve().parents[1]
    directory = Path(os.environ.get('PQCD_LCDA_LIBRARY', runtime / 'library' / 'lcda'))
    from .lcda_context import PROJECTOR_FILES
    from .flavor_components import expand
    process = plan['task']['description']['process']
    names = {'initial': process['initial'], **{r['id']: r['name'] for r in process['finals']}}
    wanted = set(names.values())
    for branch in expand(plan):
        wanted.update(s.get('lcda', names[s['state']]) for s in branch['plan']['kinematics']['states'])
    projectors, numerical = [], []
    for filename in PROJECTOR_FILES:
        path = directory / filename
        if path.is_file():
            projectors.extend(r for r in json.loads(path.read_text(encoding='utf-8'))
                              if r.get('name') in wanted)
    for path in sorted(directory.glob('NLCDA_*.cq')):
        numerical.extend(r for r in json.loads(path.read_text(encoding='utf-8'))
                         if r.get('name') in wanted)
    return dict(projectors=projectors, numerical_models=numerical,
                source='selected actual library records', selected_names=sorted(wanted))


def _binding_checks(plan, library, *, diagrams_only=False):
    """Exercise the same field/fraction binder used by X-amplitude."""
    from .flavor_components import expand
    from .lcda_binding import bind, validate_physical_state
    from .convolution_measure import from_plan
    records = {r['name']: r for r in library.get('projectors', [])}
    process = plan['task']['description']['process']
    names = {'initial': process['initial'], **{r['id']: r['name'] for r in process['finals']}}
    checks = []
    for branch in expand(plan):
        branch_plan = branch['plan']
        measure = None if diagrams_only else from_plan(branch_plan)
        if measure:
            variables={row['symbol'] for row in measure['variables']}
            constants=set(branch_plan.get('output',{}).get('numeric_parameters',{}).get('symbols',{}))
            overlap=sorted(variables & constants)
            if overlap:
                raise ValueError('plan.output.numeric_parameters.symbols: integration variables cannot be '
                                 'bound as constants: '+', '.join(overlap))
        by_state = {s['state']: s for s in (measure or {}).get('states', [])}
        if measure:
            for state in measure['states']:
                coordinate = state.get('coordinate_check', {})
                checks.append(_check('convolution.coordinates',
                    'pass' if coordinate.get('checked') else 'unverified',
                    'plan.kinematics.states.' + state['state'] + '.convolution',
                    'Declared momentum-coordinate binding checked' if coordinate.get('checked') else
                    coordinate.get('reason', 'constructed coordinates'),
                    branch=branch.get('id'), coordinate_check=coordinate))
        for state in branch_plan['kinematics']['states']:
            sid = state['state']
            if len(state['partons']) == 1 and state['partons'][0]['constituent'] == 'photon':
                checks.append(_check('lcda.binding', 'pass', 'plan.kinematics.states.' + sid,
                                     'Elementary photon has no LCDA binder'))
                continue
            name = state.get('lcda', names[sid])
            record = records.get(name)
            if record is None:
                checks.append(_check('lcda.binding', 'fail', 'plan.kinematics.states.' + sid,
                    'No actual LCDA record selected for ' + str(name)))
                continue
            validate_physical_state(record, state['partons'])
            if diagrams_only:
                checks.append(_check('lcda.physical_state', 'pass', 'plan.kinematics.states.' + sid,
                                     'Explicit charge/flavor declaration agrees with the selected LCDA'))
                continue
            from .lcda_context import selected_term_groups
            groups=selected_term_groups(record,branch_plan['calculation']['twists'],state=sid)
            checks.append(_check('lcda.twists','pass','plan.kinematics.states.'+sid,
                'The selected external state retains actual LCDA projector terms',
                record=name,groups=groups,term_count=sum(len(record[key]) for key in groups)))
            # Indexed multi-parton records use their own tensor convention.
            # Do not replace that path with a two-index meson adapter.
            fields = record.get('field_convention', {}).get('fields')
            fractions = record.get('momentum_fractions', {}).get('field_fractions')
            if not fields or not fractions:
                checks.append(_check('lcda.binding', 'unverified', 'plan.kinematics.states.' + sid,
                    'Selected record uses its indexed tensor convention; no field-fraction dry run is available'))
                continue
            binding = bind(record, state['partons'], by_state[sid])
            checks.append(_check('lcda.binding', 'pass', 'plan.kinematics.states.' + sid,
                'Actual LCDA field slots and fraction coordinates bind',
                branch=branch.get('id'), record=name,
                charge_conjugated=binding['charge_conjugated'],
                fraction_substitution=binding['fraction_substitution'],
                field_slots=binding['field_slots']))
    return checks


def _propagator_parameter_checks(plan, graphs, library):
    """Check the actual internal-fermion masses before numerical execution.

    Uses the mass naming in planned_amplitude and the declared ordered hard
    substitutions. No graph amplitude or process-specific mass is inferred.
    """
    from .planning_kinematics import numeric_symbols
    from .convolution_coordinates import scalar
    from .hard_approximations import parse, propagator_mass
    import sympy as sp
    bindings,_,_,_=numeric_symbols(plan,library)
    operations={scope:[{scalar(k):scalar(v) for k,v in row.items()} for row in rows]
                for scope,rows in parse(plan).items()}
    masses={}
    for graph in graphs:
        for edge in graph['edges']:
            if edge['kind']!='fermion' or any(graph['nodes'][edge[end]]['kind']=='external'
                                             for end in ('source','target')):
                continue
            masses.setdefault(propagator_mass(plan,edge['field']),set()).add(graph['id'])
    checks=[]
    for name,ids in sorted(masses.items()):
        missing=set();values={}
        for scope,power in [('numerator',1),('denominator',2)]:
            expression=scalar(name)**power
            for operation in operations[scope]:
                expression=expression.subs(operation,simultaneous=True)
            for _ in range(len(bindings)+1):
                resolved=sp.simplify(expression.subs(bindings,simultaneous=True))
                if resolved==expression:break
                expression=resolved
            missing.update(map(str,expression.free_symbols));values[scope]=str(expression)
        checks.append(_check('numerical.propagator_parameters','fail' if missing else 'pass',
            'plan.output.numeric_parameters.symbols.'+name,
            ('Unbound internal propagator mass parameters: '+', '.join(sorted(missing))+
             '; obtain a numerical value/source or an explicit hard-kernel approximation from the user'
             if missing else 'Internal propagator mass is bound after the declared hard substitutions'),
            graph_ids=sorted(ids),mass_symbol=name,resolved=values,unbound_symbols=sorted(missing)))
    return checks


def _p_wave_parameter_checks(plan, library):
    """Check the external coordinates required by the selected numerical LCDA."""
    from .planning_kinematics import _names
    from .numerical_parameters import from_plan

    projectors = {record['name']: record for record in library['projectors']}
    models = {record['name']: record for record in library['numerical_models']}
    names = _names(plan)
    pairs = [s['state'] for s in plan['kinematics']['states']
             if projectors.get(names[s['state']], {}).get('type') == 'P-wave two-meson']
    if not pairs:
        return []
    settings, line_shape = from_plan(plan, library)
    bound = set(settings['symbols'])
    checks = []
    for sid in pairs:
        name = names[sid]
        if name not in models:
            checks.append(_check('numerical.p_wave_inputs', 'fail', 'plan.kinematics.states.'+sid,
                                 'No numerical P-wave LCDA model for '+name))
            continue
        internal = set(projectors[name]['momentum_fractions']['variables']) | {'b'}
        required = set(models[name]['variables']) - internal
        missing = sorted(required - bound)
        checks.append(_check('numerical.p_wave_inputs', 'fail' if missing else 'pass',
            'plan.output.numeric_parameters.symbols',
            (name+' 缺少 '+', '.join(missing)+'。登记的线形需要已知 omega；自定义线形须同时绑定两个复数值。'
             if missing else name+' 的数值 LCDA 外部坐标已绑定'),
             state=sid, required=sorted(required), unbound_symbols=missing,
             **({'line_shape':line_shape} if line_shape and line_shape['lcda']==name else {})))
    return checks


def inspect_plan(plan, strategy, task_contract=None, library=None,
                 diagram_dry_run=True, require_numeric=None):
    """Return repeatable checks of the exact submitted plan, without changing it."""
    if __package__ != 'tools':
        return _isolated_inspection(plan, strategy, task_contract=task_contract,
            library=library, diagram_dry_run=diagram_dry_run, require_numeric=require_numeric)
    plan, strategy = deepcopy(plan), deepcopy(strategy)
    checks = []

    def attempt(kind, location, function, message):
        try:
            value = function()
            checks.append(_check(kind, 'pass', location, message))
            return value, True
        except (ValueError, TypeError, KeyError, SyntaxError) as error:
            checks.append(_check(kind, 'fail', location, str(error), error_type=type(error).__name__))
            return None, False

    from .plan_schema import validate_schema
    _, structured = attempt('plan.schema', 'plan/strategy',
                            lambda: validate_schema(plan, strategy), 'Plan and strategy structure accepted')
    if not structured:
        return _report(checks)
    if task_contract is not None:
        if not isinstance(task_contract, dict):
            checks.append(_check('task.contract', 'fail', 'host.task_contract',
                                 'The frozen user task must be a mapping'))
            return _report(checks)
        numeric_projection = (bool(strategy.get('matrix_element_definitions')) and
            bool(set(plan['output']['items']) & {'numerical_result', 'numerical_program'}))
        if numeric_projection:
            states=plan['kinematics']['states']
            single_transition=(sum(state['state']=='initial' for state in states)==1 and
                               sum(state['state']!='initial' for state in states)==1)
            requested=task_contract.get('observables') or []
            from .task_contract import normalize_observable
            form_factors=any(normalize_observable(name) in {'Fplus','F0','FT'} for name in requested)
            automatic_targets=False
            if not requested:
                # A deterministic built-in set is not an unconfirmed model
                # choice. Verify its exact program output before allowing it.
                try:
                    from .strategy_reduction import build
                    generated=build(plan,task_contract=task_contract,library=library)
                    automatic_targets=bool(generated['form_factors']) and generated['strategy']==strategy
                except (ValueError,TypeError,KeyError,ArithmeticError):
                    automatic_targets=False
            required=['process'] if automatic_targets else ['process','observables']
            if (single_transition and (form_factors or automatic_targets)) or 'q2_points_GeV2' in task_contract:
                required.append('q2_points_GeV2')
            for field in required:
                if not task_contract.get(field):
                    checks.append(_check('task.confirmation', 'fail', 'host.task_contract.' + field,
                        'The current user task has not confirmed ' + field +
                        '; ask only for the missing user choice. Do not fill it from the proposed plan.'))
        from .task_contract import validate_contract
        attempt('task.contract', 'task_contract',
                lambda: validate_contract(plan, strategy, task_contract), 'Plan agrees with the frozen user task')
    from .strategy import validate_strategy, validate_kinematic_bindings
    strategy, good_strategy = attempt('strategy.structure', 'strategy',
        lambda: validate_strategy(strategy), 'Strategy definitions and extraction methods are paired')
    if not good_strategy:
        return _report(checks)
    from .matrix_element import validate_declarations, validate_interaction
    attempt('matrix_element.contract', 'plan.task.matrix_element',
            lambda: validate_declarations(plan, strategy), 'Matrix-element declaration agrees verbatim')
    attempt('basis.names_shapes', 'strategy.matrix_element_definitions',
            lambda: validate_kinematic_bindings(plan, strategy), 'Executable basis vector names and shapes bind')
    from .s_wave_inputs import validate_plan as validate_s_wave
    attempt('library.model_selection', 'plan.kinematics.states',
            lambda: validate_s_wave(plan), 'Required explicit library model selections are present')
    records, library_ok = attempt('library.selection', 'plan.kinematics.states',
            lambda: selected_library(plan, library), 'Selected actual library records loaded')
    items = plan['output']['items']; diagrams_only = items == ['diagrams']
    if not diagrams_only:
        from .hard_approximations import parse as parse_approximations
        attempt('approximations.syntax','plan.calculation.approximations',
            lambda:parse_approximations(plan),'Hard substitutions use the executable numerator/denominator syntax')
    if not diagrams_only and set(items) & {'numerical_result','numerical_program'}:
        # Consume the actual settings validator from stage five, including its
        # defaults, evolution domains and sampling policy. No integrand is
        # compiled or evaluated by this check.
        from .numeric_evaluate.engine import settings as numerical_settings
        from .numerical_parameters import defaults
        attempt('numerical.settings', 'plan.output.numeric_parameters',
            lambda: numerical_settings({'scheme':'source','numerical':defaults('source')},
                                       plan['output'].get('numeric_parameters',{})),
            'Actual numerical-tool settings and evolution domain are valid')
    kinematics = None
    if library_ok:
        if not diagrams_only and require_numeric is not False and set(items) & {'numerical_result','numerical_program'}:
            value, inputs_ok = attempt('numerical.p_wave_input', 'plan.output.numeric_parameters',
                lambda: _p_wave_parameter_checks(plan, records), 'Selected numerical LCDA inputs inspected')
            if inputs_ok:
                checks.extend(value)
        value, binding_ok = attempt('library.bindings', 'plan.kinematics.states',
            lambda: _binding_checks(plan, records, diagrams_only=diagrams_only), 'Actual library bindings checked')
        if binding_ok:
            checks.extend(value)
        from .planning_kinematics import inspect as inspect_kinematics
        try:
            kinematics = inspect_kinematics(plan, strategy, library=records,
                require_numeric=(False if diagrams_only else require_numeric))
            checks.extend(kinematics.get('checks', []))
        except (ValueError, TypeError, KeyError, SyntaxError) as error:
            checks.append(_check('kinematics.validation', 'fail', 'plan.kinematics', str(error)))
    if library_ok and kinematics is not None:
        from .physical_parameters import validate_mass_sources
        checks.extend(validate_mass_sources(plan,records,task_contract,kinematics))
        from .form_factor_definition_check import inspect as inspect_ff_definition
        definition_report=inspect_ff_definition(plan,strategy,records,kinematics=kinematics,task_contract=task_contract)
        checks.extend(definition_report.get('checks',[]))
    if task_contract is not None and task_contract.get('q2_points_GeV2'):
        # Compare the actual invariant to the frozen answer, not to a target
        # expression in the plan that can simply restate its wrong momenta.
        points = task_contract['q2_points_GeV2']
        location = 'host.task_contract.q2_points_GeV2'
        if len(points) != 1:
            checks.append(_check('task.actual_q2', 'fail', location,
                'This plan is one numerical point. A confirmed scan needs one explicitly bound plan per point; '
                'it cannot be declared complete by one momentum configuration.'))
        else:
            actual = ((kinematics or {}).get('invariants', {}).get('transfer') or {}).get('q2_GeV2')
            target = points[0]
            numeric = (type(actual) in (int, float) and type(target) in (int, float)
                       and math.isfinite(actual) and math.isfinite(target))
            agrees = numeric and math.isclose(actual, target, rel_tol=1e-7, abs_tol=1e-8)
            multiple_finals=sum(state['state']!='initial' for state in plan['kinematics']['states'])!=1
            unresolved_detail=('Multiple final states need an explicit transfer/subsystem mapping; '
                'this gate cannot infer which subsystem the confirmed q² belongs to.'
                if actual is None and multiple_finals else
                'The actual numerical momentum transfer does not equal the frozen user point, or remains unresolved')
            checks.append(_check('task.actual_q2', 'pass' if agrees else 'fail', location,
                'Actual momentum transfer agrees with the frozen user point' if agrees else
                unresolved_detail,
                actual_q2_GeV2=actual, confirmed_q2_GeV2=target))
    from .flavor_components import resolve_interaction
    resolved, interaction_ok = attempt('interaction.flavor_flow', 'plan.interaction',
        lambda: resolve_interaction(plan), 'Actual operator ports agree with the external fermion flow')
    if interaction_ok:
        attempt('interaction.declaration', 'strategy.matrix_element_definitions',
            lambda: validate_interaction(plan, resolved, strategy), 'Declared decomposition uses the selected interaction')
        if not diagrams_only and set(items)&{'coefficients','convolution_formula','numerical_program','numerical_result'}:
            states=plan['kinematics']['states'];terms=resolved.get('terms',[])
            nonlocal_transition=(len(states)==2 and bool(terms) and
                                 all(term.get('current_rule') for term in terms))
            references,reference_ok=attempt('evolution.reference_input','plan.kinematics.states',
                lambda:_evolution_reference_checks(plan,nonlocal_transition),
                'Stage-four LCDA reference reader inspected the actual declarations')
            if reference_ok:checks.extend(references)
    topology = None
    if diagram_dry_run and interaction_ok:
        try:
            import yaml
            from diagram_engine import enumerate_plan
            value = enumerate_plan(yaml.safe_dump(plan, allow_unicode=True, sort_keys=False), resolved)
            topology = dict(graph_count=len(value['graphs']), enumeration=value['enumeration'])
            checks.append(_check('topology.dry_run', 'pass', 'plan.calculation',
                'Connected trees exist for the actual external fields, operator ports and coupling powers', **topology))
            if library_ok and not diagrams_only and set(items)&{'numerical_result','numerical_program'}:
                mass_checks,masses_ok=attempt('numerical.propagator_input','plan.output.numeric_parameters',
                    lambda:_propagator_parameter_checks(plan,value['graphs'],records),
                    'Actual internal propagator mass bindings inspected')
                if masses_ok:checks.extend(mass_checks)
        except ValueError as error:
            text = str(error)
            unavailable = any(word in text for word in ('resource limit', 'handles tree graphs', 'adapter'))
            checks.append(_check('topology.dry_run', 'fail', 'plan.calculation', text,
                failure_class='capability_or_resource_limit' if unavailable else 'no_matching_topology',
                qualification='A missing tree is a constraint of these inputs and vertices, not a channel-name whitelist'))
    elif not diagram_dry_run:
        checks.append(_check('topology.dry_run', 'unverified', 'plan.calculation',
                             'Topology dry run was explicitly disabled'))
    return _report(checks, topology=topology, kinematics=kinematics,
        plan_sha256=hashlib.sha256(json.dumps(plan, sort_keys=True, ensure_ascii=False).encode()).hexdigest())


def validate_plan(plan, strategy, **options):
    """Raise on any deterministic failure; an AI verdict cannot override it."""
    report = inspect_plan(plan, strategy, **options)
    if report['status'] == 'fail':
        raise PlanningValidationError(report)
    return report
