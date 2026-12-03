"""Compile a particle-name-only model plan to the unchanged five-tool format."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import re

from .particle_catalog import lookup,DATA
from .flavor_selection import select,flavor_change,CATALOG
from .task_contract import normalize_process,normalize_observable
from . import calculation_reduction

ROOT=Path(__file__).resolve().parents[1]
CALCULATION_TYPES=('form_factor','amplitude')


def sources():
    from .weak_parameters import SOURCES as weak_sources
    paths=[DATA,CATALOG,Path(__file__),ROOT/'tools/particle_catalog.py',ROOT/'tools/flavor_selection.py',*weak_sources]
    return {**{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
            **calculation_reduction.source_hashes()}


def public_schema():
    from .planning_tool_schema import plan_schema
    schema=plan_schema();schema['properties'].pop('interaction');schema['required'].remove('interaction')
    task=schema['properties']['task'];process=task['properties']['description']['properties']['process']
    process['properties']['initial']['description']='resources/planning/PARTICLES.md 中的标准初态名称。'
    task['properties']={'process':process,'calculation_type':{'type':'string','enum':list(CALCULATION_TYPES),
        'description':'必填，二选一：form_factor 为流跃迁形状因子；amplitude 为衰变振幅。不能由净味道变化或目标量文字代替。'}
    }
    task['required']=['calculation_type','process']
    calculation=schema['properties']['calculation']
    for field in ('order','gs_power','propagator_mass_symbols'):calculation['properties'].pop(field)
    calculation['required'].remove('gs_power')
    calculation['properties']['loops']['description']='指定圈数。当前后端支持树级 loops: 0；gs_power 由程序推导。'
    calculation['properties']['approximations']['description']='仅填写另行选择的硬核替换。默认分子横动量和两侧夸克质量替换由程序添加。'
    output=schema['properties']['output'];output['properties'].pop('items');output['required']=[]
    schema['required'].remove('output')
    kinematics=schema['properties']['kinematics']
    schema['required'].remove('kinematics')
    kinematics['required'].remove('states')
    for field in calculation_reduction.FIXED_KINEMATICS_FIELDS:
        kinematics['properties'].pop(field)
        if field in kinematics['required']:kinematics['required'].remove(field)
    vector=kinematics['properties']['vectors']['items']
    for field in calculation_reduction.FIXED_KINEMATICS_FIELDS:vector['properties'].pop(field)
    vector['properties'].pop('expression')
    vector['required']=['id','components']
    kinematics['properties']['vectors']['minItems']=1
    kinematics['properties']['vectors']['description']='仅独立物理矢量输入；q、光锥参考对、纵向极化及可由守恒得到的子动量由 calculation_reduction 自动生成。没有独立输入时省略整个字段。'
    state=schema['properties']['kinematics']['properties']['states']['items']
    kinematics['properties']['states']['minItems']=1
    state['properties']['state']['description']='末态使用 task.process.finals[].id；标准两体衰变的末态及标准单重初态可省略。'
    state['required']=['state','momentum']
    state['properties']['lcda']['description']='标准粒子名有唯一库条目时省略；多个条目时选择本次所需的投影。'
    state['properties']['convolution']['description']='标准初态和两体衰变末态由 calculation_reduction 生成；显式运动学可指定积分坐标。'
    for field in ('flavor_components','flavor_component','lcda_symbols'):
        if field.startswith('flavor'):state['properties'].pop(field,None)
    parton=state['properties']['partons']['items'];parton['properties'].pop('constituent');parton['required'].remove('constituent')
    parton['properties']['components']['description']='固定按 [plus, minus, x, y] 填写有质量量纲的分量；初态仅缺一个部分子分量时，calculation_reduction 按静止系总动量补齐。'
    vector['properties']['components']['description']='固定按 [plus, minus, x, y] 填写辅助四矢量。'
    schema['description']='只填写可执行输入：calculation_type、标准初末态、运动学、阶次、twist、近似及数值参数。名称从 PARTICLES.md 选择；程序生成内部标签、味道、相互作用及完整输出项，不接收描述文字。'
    return schema


def model_plan_from_internal(plan,process):
    """Adapter for the existing optional kinematic constructor, not a new input."""
    result=deepcopy(plan);result.pop('interaction',None)
    interaction=plan.get('interaction',{})
    currents=interaction.get('names',[])
    kind='form_factor' if interaction.get('kind')=='operator' and currents and all(name.endswith('_current') for name in currents) else 'amplitude'
    raw=deepcopy(result['task']['description']['process']);raw['initial']=process['initial']['name']
    result['task']={'calculation_type':kind,'process':raw}
    for field in ('order','gs_power','propagator_mass_symbols'):result['calculation'].pop(field,None)
    if not result['calculation'].get('approximations'):result['calculation'].pop('approximations',None)
    result.get('output',{}).pop('items',None)
    if not result.get('output'):result.pop('output',None)
    independent_vectors=calculation_reduction.independent_vector_input(plan,kind)
    result['kinematics']=calculation_reduction.public_kinematics(result['kinematics'])
    result['kinematics'].pop('vectors',None)
    if independent_vectors:result['kinematics']['vectors']=independent_vectors
    physical={'initial':process['initial'],**{p['id']:p for p in process['finals']}}
    for row in raw['finals']:row['name']=physical[row['id']]['name']
    for state in result['kinematics']['states']:
        record=lookup(physical[state['state']]['name'])
        if record is None:raise ValueError('The standard particle catalog needs '+physical[state['state']]['name'])
        if 'flavor_components' in state:raise ValueError('The optional constructor cannot convert a mixed-state plan')
        parts=state['partons'];ordered=[]
        for flavor in record['constituents']:
            index=next((i for i,p in enumerate(parts) if p['constituent']==flavor and i not in ordered),None)
            if index is None:raise ValueError('Constructor constituents disagree with standard particle slots')
            ordered.append(index)
        state['partons']=[{k:v for k,v in parts[i].items() if k!='constituent'} for i in ordered]
        if state.get('lcda') in record.get('lcda_candidates',[]) and len(record['lcda_candidates']) == 1:
            state.pop('lcda')
        aliases = state.get('lcda_symbols', {})
        if aliases.get('p') == state['momentum']:
            del aliases['p']
        if not aliases:
            state.pop('lcda_symbols', None)
    return result


def _process(plan):
    raw=plan['task']['process']
    def particle(name):
        row=lookup(name)
        if row is None:raise ValueError('Unknown standard particle name: '+str(name)+'; consult resources/planning/PARTICLES.md')
        return {'name':row['name'],**{k:deepcopy(row[k]) for k in ('constituents','flavor_components') if k in row}}
    process={'initial':particle(raw['initial']),'finals':[]}
    for final in raw['finals']:
        process['finals'].append(dict(particle(final['name']),id=final['id']))
    return process


def _same(first,second):
    from .task_contract import _components
    def components(p):return _components(p.get('flavor_components',[[1,*p.get('constituents',[])]]))
    a={'initial':first['initial'],**{p['id']:p for p in first['finals']}}
    b={'initial':second['initial'],**{p['id']:p for p in second['finals']}}
    return set(a)==set(b) and all(a[k]['name']==b[k]['name'] and components(a[k])==components(b[k]) for k in a)


def omit_redundant_lcda_symbols(public, compiled):
    """Prune public copies of unchanged selected-model parameters."""
    from .planning_validation import selected_library
    from .planning_kinematics import numeric_symbols, _parameter
    from .hard_approximations import parse as parse_approximations
    import sympy as sp

    parameters = public.get('output',{}).get('numeric_parameters',{})
    declared = parameters.get('symbols',{})
    if not declared:
        return False
    library = selected_library(compiled)
    baseline = deepcopy(compiled)
    values = baseline['output']['numeric_parameters']['symbols']
    for name in declared:
        values.pop(name,None)
    defaults,sources,_,_ = numeric_symbols(baseline,library)
    models = {row['name']:row for row in library['numerical_models']}
    library_names = {name for model in models.values() for name in model.get('parameters',{})}
    initial = next(row for row in compiled['kinematics']['states'] if row['state']=='initial')
    initial_model = models.get(initial.get('lcda'),{})
    aliases = initial.get('lcda_symbols',{})
    other_input = deepcopy(public)
    other_input['output']['numeric_parameters'].pop('symbols',None)
    other_input['calculation'].pop('approximations',None)
    used = set(re.findall(r'\b[A-Za-z_][A-Za-z0-9_]*\b',json.dumps(other_input)))
    for rules in parse_approximations(public).values():
        for rule in rules:
            for expression in rule.values():
                used.update(re.findall(r'\b[A-Za-z_][A-Za-z0-9_]*\b',expression))
    used.update(re.findall(r'\b[A-Za-z_][A-Za-z0-9_]*\b',str(list(declared.values()))))
    removed = []
    for name,value in declared.items():
        if name not in library_names:
            continue
        original = _parameter(value)
        default = defaults.get(sp.Symbol(name))
        if default is not None and all(origin.startswith('library:') for origin in sources[name]):
            if sp.simplify(original-default)==0:
                removed.append(name)
        elif (name not in used and name in aliases and aliases[name]!=name
              and name in initial_model.get('parameters',{})):
            alias_value = _parameter(initial_model['parameters'][name])
            if sp.simplify(original-alias_value)==0:
                removed.append(name)
    for name in removed:
        del declared[name]
    if removed and not declared:
        parameters.pop('symbols')
    if removed and not parameters:
        public['output'].pop('numeric_parameters')
        if not public['output']:
            public.pop('output')
    return bool(removed)


def compile_plan(plan, task_contract=None):
    """No user-plan mutation; generated flavor data is separate and traceable."""
    if 'interaction' in plan or 'matrix_element' in plan.get('task',{}):
        raise ValueError('Model plan contains program-owned interaction/matrix_element; provide only standard initial/final names')
    extra=set(plan)-{'task','kinematics','calculation','output'}
    if extra:raise ValueError('Public plan has unsupported top-level fields: '+', '.join(sorted(extra)))
    extra=set(plan.get('task',{}))-{'calculation_type','process'}
    if extra:raise ValueError('Public task only accepts calculation_type and process; unsupported fields: '+', '.join(sorted(extra)))
    extra=set(plan.get('calculation',{}))-{'gs_power','loops','twists','approximations'}
    if extra:raise ValueError('Public calculation accepts loops/twists/approximations; unsupported fields: '+', '.join(sorted(extra)))
    calculation_reduction.validate_loop_order(plan.get('calculation',{}))
    extra=set(plan.get('output',{}))-{'numeric_parameters'}
    if extra:raise ValueError('Public output only accepts numeric_parameters; unsupported fields: '+', '.join(sorted(extra)))
    calculation_reduction.validate_public(plan)
    kind=plan.get('task',{}).get('calculation_type')
    if kind not in CALCULATION_TYPES:
        raise ValueError('task.calculation_type 必须二选一：form_factor 或 amplitude；不能省略或合并填写。')
    result=deepcopy(plan)
    process=_process(result);contract=task_contract or {}
    confirmed={'decay':'amplitude','amplitude':'amplitude','form_factor':'form_factor'}.get(contract.get('calculation_kind'))
    if confirmed is not None and confirmed!=kind:
        raise ValueError('task.calculation_type 与用户已明确的计算类型不一致。')
    if contract.get('process'):
        trusted=normalize_process(contract['process'])
        if trusted is None or not _same(process,trusted):raise ValueError('Plan initial/final states differ from the confirmed physical process')
    reduced_pair = None
    if kind=='form_factor' and len(process['finals'])==1:
        final = process['finals'][0]
        particle = lookup(final['name'])
        reduced_pair = particle.get('reduced_form_factor_lcda')
        pair_mass = (contract.get('mass_overrides') or {}).get(final['id'])
        if pair_mass is not None and particle.get('daughters'):
            symbols = result.setdefault('output',{}).setdefault('numeric_parameters',{}).setdefault('symbols',{})
            if 'omega' in symbols and calculation_reduction.scalar(symbols['omega']) != calculation_reduction.scalar(pair_mass):
                raise ValueError('omega 与用户确认的双介子不变质量不一致。')
            symbols['omega'] = pair_mass
    by_id={'initial':process['initial'],**{p['id']:p for p in process['finals']}}
    calculation_reduction.initialize(result,process,kind)
    states = result['kinematics']['states']
    if not any(state['state'] == 'initial' for state in states):
        states.insert(0, {'state':'initial', 'momentum':calculation_reduction.INITIAL_MOMENTUM})
    supplied = {state['state']:state for state in states}
    if len(supplied) != len(states) or set(supplied)-by_id.keys():
        raise ValueError('Kinematics must describe every standard initial/final state once')
    automatic_finals = {p['id'] for p in process['finals'] if 'partons' not in supplied.get(p['id'],{})}
    if automatic_finals and not reduced_pair and (kind!='amplitude' or len(process['finals'])!=2 or len(automatic_finals)!=2):
        raise ValueError('Omit both final parton charts for an automatic two-body amplitude; provide explicit final kinematics for other cases')
    for index, particle in enumerate(process['finals'],2):
        if particle['id'] not in supplied:
            states.append({'state':particle['id'],'momentum':'p'+str(index)})
    automatic_initial = None
    for state in states:
        if any(k in state for k in ('flavor_components','flavor_component')) or any('constituent' in p for p in state.get('partons',[])):
            raise ValueError('Model plan must not contain parton flavors; slot identities come from PARTICLES.md')
        particle=by_id[state['state']];record=lookup(particle['name'])
        if state['state']!='initial' and reduced_pair:
            if state.get('lcda', reduced_pair) != reduced_pair:
                raise ValueError('The registered reduced P-wave calculation uses the combined L/T projector; omit lcda')
            state['lcda'] = reduced_pair
        model = calculation_reduction.select_lcda(record, state.get('lcda'))
        if model is not None:
            state['lcda'] = model
        if state['state'] == 'initial' and 'partons' not in state:
            if 'convolution' in state:
                raise ValueError('Omit initial convolution when using automatic initial partons')
            automatic_initial = state
            continue
        rows=particle.get('flavor_components');parts=particle.get('constituents') or rows[0][1:]
        if state['state'] in automatic_finals:
            if 'convolution' in state:
                raise ValueError('Omit convolution when using automatic final partons')
            supplied_partons = [{'momentum':f"k_{state['state']}_{index}"} for index in range(1,len(parts)+1)]
            state['partons'] = supplied_partons
        if len(state.get('partons',[]))!=len(parts):raise ValueError('Wrong momentum-slot count for '+particle['name']+': expected '+str(len(parts)))
        for i,part in enumerate(state['partons']):part['constituent']=i+1 if rows else parts[i]
        if rows:state['flavor_components']=deepcopy(rows)
    if automatic_initial is not None:
        automatic_initial['partons'] = []
    from .planning_validation import selected_library
    library=selected_library(result)
    slots = None
    if automatic_initial is not None:
        projector = next((record for record in library['projectors']
                          if record['name'] == automatic_initial.get('lcda')), {})
        slots = calculation_reduction.initial_slots(process['initial'], projector)
    calculation_report=calculation_reduction.reduce_initial_frame(result,task_contract,library,automatic_slots=slots)
    if reduced_pair:
        from .pair_angle import derive_kinematics
        pair = next(s for s in states if s['state']!='initial')
        pair_report = derive_kinematics(result,pair,library,calculation_report['initial'],contract,bool(automatic_finals))
        calculation_report['pair_kinematics'] = pair_report
    elif automatic_finals:
        calculation_report['final_kinematics']=calculation_reduction.reduce_two_body_finals(
            result,library,task_contract,calculation_report['initial'])
    calculation_report['auxiliary_vectors']=calculation_reduction.reduce_auxiliary_vectors(result,kind,library,reject_redundant=True)
    requested=contract.get('interaction_request')
    if kind=='form_factor':
        from .form_factor_definition_check import _is_pseudoscalar
        from .planning_kinematics import _names
        records={r['name']:r for r in library['projectors']};names=_names(result)
        final=[s for s in result['kinematics']['states'] if s['state']!='initial']
        if len(final)!=1:raise ValueError('Built-in form-factor selection needs one composite or single-hadron final state')
        record=records.get(names[final[0]['state']],{})
        targets=[normalize_observable(n) for n in contract.get('observables',[])]
        if _is_pseudoscalar(record):
            currents=[]
            if not targets or set(targets)&{'Fplus','F0'}:currents.append('vector_current')
            if not targets or 'FT' in targets:currents.append('tensor_current')
        elif record.get('type')=='P-wave two-meson':
            currents=['vector_current','axial_current','tensor_current','pseudotensor_current']
        else:raise ValueError('No built-in current selection for this final projector')
        result['interaction']={'kind':'operator','names':currents}
        change = flavor_change(process)
        selected=dict(schema='pqcd.flavor-selection.v1',flavor_change=change,process_class='form_factor',currents=currents)
        if reduced_pair:
            removed = [flavor for flavor, delta in change.items() if delta == -1]
            added = [flavor for flavor, delta in change.items() if delta == 1]
            if len(change) != 2 or len(removed) != 1 or len(added) != 1:
                raise ValueError('A reduced P-wave transition needs a uniquely determined flavor-changing current')
            # A bilinear has flavor flow N_out - N_in, also on antiquark lines.
            bindings = {'q_in': removed[0], 'q_out': added[0]}
            result['interaction']['bindings'] = bindings
            selected['bindings'] = bindings
    else:
        explicit=requested[0] if requested and len(requested)==1 and requested[0].startswith('H_') else None
        selected=select(process,explicit)
        if requested and not explicit:
            if not set(requested)<=set(selected['operators']):raise ValueError('Explicit operators are not part of the flavor-matched Hamiltonian')
            result['interaction']={'kind':'operator','names':list(requested)}
            q=selected['bindings'].get('q')
            if q:result['interaction']['bindings']={'q':q}
            selected.update(selection='explicit_operator_subset',selected_operators=list(requested))
        else:result['interaction']={'kind':'hamiltonian','names':[selected['hamiltonian']]}
    calculation_reduction.finalize(result,kind)
    if reduced_pair:
        result['task']['matrix_element']['kinematic_variables'] = {'p_wave_reduced_angle':'zeta'}
    calculation_report['hard_scattering_order']=calculation_reduction.reduce_hard_scattering_order(result)
    calculation_report['hard_kernel']=calculation_reduction.reduce_hard_kernel(result,calculation_report['initial'],library)
    if kind=='amplitude':
        from .weak_parameters import bind
        calculation_report['weak_parameters']=bind(result,selected)
    selected.update(process=process,calculation_type=kind,calculation_reduction=calculation_report,sources=sources(),scope='Derived fields of original internal tool plan; model plan remains particle-name-only')
    return result,selected
