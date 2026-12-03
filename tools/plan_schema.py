"""Strict structural validation of the shared, process-independent plan format.

This checks what consumers actually read.  It does not infer a process, select
physical approximations, or treat syntactically valid input as verified physics.
"""
from __future__ import annotations

import ast
import math
import re


IDENTIFIER = re.compile(r'[A-Za-z][A-Za-z0-9_]*\Z')
OUTPUT_ITEMS = {'diagrams', 'amplitude', 'coefficients', 'convolution_formula',
                'numerical_program', 'numerical_result'}
COORDINATES = ('light_cone','cartesian')
CURRENT_TYPES = ('vector','tensor','matrix','scalar')
DECOMPOSITION_TYPES = ('covariant','partial_wave','helicity')
EXTRACTION_METHODS = ('gram_projection','tensor_contraction','component_solve',
                      'angular_projection','helicity_projection')
COEFFICIENT_PATTERN = r'^[a-z][a-z0-9_]*$'
NUMERIC_SECTIONS = {'symbols', 'integration', 'evolution', 'lcda_bindings',
                    'observable_transform', 'wilson', 'q2', 'q2_GeV2', 'q2_points_GeV2'}
NUMERIC_OPTIONS = {
    'integration': {'nitn','neval','warmup','batch_size','seed','endpoint_cut','bmax','sampling'},
    'evolution': {'scheme','nf','lambda_qcd','mu_min','threshold_c','exponent_min',
                  'exponent_max','beta2','euler_gamma'},
    'wilson': {'scheme'}}


def _error(path, detail):
    raise ValueError(path+': '+detail)


def _mapping(value, path, allowed=None, required=()):
    if not isinstance(value, dict): _error(path, 'expected a mapping')
    if any(not isinstance(k, str) for k in value): _error(path, 'mapping keys must be strings')
    missing = set(required)-set(value)
    if missing: _error(path, 'missing fields '+', '.join(sorted(missing)))
    if allowed is not None:
        unknown = set(value)-set(allowed)
        if unknown:
            hint = ('; numeric_parameters belongs at plan.output.numeric_parameters'
                    if 'numeric_parameters' in unknown else '')
            _error(path, 'unknown fields '+', '.join(sorted(unknown))+hint)
    return value


def _text(value, path):
    if not isinstance(value, str) or not value.strip(): _error(path, 'expected nonempty text')
    if re.search(r'<[A-Za-z_][A-Za-z0-9_]*>|\bTBD\b|\.\.\.', value):
        _error(path, 'unfilled template placeholder')
    return value


def _identifier(value, path):
    if not isinstance(value, str) or not IDENTIFIER.fullmatch(value):
        _error(path, 'expected an ASCII identifier beginning with a letter')
    return value


def _list(value, path, *, nonempty=True):
    if not isinstance(value, list) or (nonempty and not value):
        _error(path, 'expected '+('a nonempty ' if nonempty else 'a ')+'list')
    return value


def _unique(values, path):
    try: unique=set(values)
    except TypeError: _error(path, 'entries must be scalar identifiers, not nested objects')
    if len(values) != len(unique): _error(path, 'duplicate identifiers or entries')


def _number(value, path, *, integer=False, minimum=None, positive=False):
    try: finite=type(value) in ((int,) if integer else (int,float)) and math.isfinite(value)
    except (OverflowError,ValueError):finite=False
    if not finite:
        _error(path, 'expected a finite '+('integer' if integer else 'number'))
    if minimum is not None and value < minimum: _error(path, 'value must be >= '+str(minimum))
    if positive and value <= 0: _error(path, 'value must be positive')


def _scalar(value, path):
    if type(value) in (int, float):
        _number(value, path); return
    _text(value, path)
    try: tree = ast.parse(value.replace('^', '**'), mode='eval')
    except SyntaxError as error: _error(path, 'invalid scalar arithmetic: '+str(error.msg))
    allowed = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Name, ast.Load,
               ast.Constant, ast.Call, ast.Add, ast.Sub, ast.Mult, ast.Div,
               ast.Pow, ast.USub, ast.UAdd)
    for node in ast.walk(tree):
        if not isinstance(node, allowed): _error(path, 'unsupported executable arithmetic')
        if isinstance(node, ast.Name): _identifier(node.id, path)
        if isinstance(node, ast.Constant): _number(node.value, path)
        if isinstance(node, ast.Call) and (not isinstance(node.func, ast.Name) or node.keywords):
            _error(path, 'calls must use a plain function identifier without keywords')


def _components(value, path):
    if len(_list(value, path)) != 4: _error(path, 'expected four momentum components')
    for i, v in enumerate(value): _scalar(v, f'{path}[{i}]')


def _numeric(value, path):
    _mapping(value, path, NUMERIC_SECTIONS)
    symbols = value.get('symbols', {})
    _mapping(symbols, path+'.symbols')
    for key, v in symbols.items():
        where = path+'.symbols.'+key
        _identifier(key, where)
        if isinstance(v, dict):
            _mapping(v, where, {'real', 'imag'}, {'real', 'imag'})
            _number(v['real'], where+'.real'); _number(v['imag'], where+'.imag')
        else: _number(v, where)
    for key in ('q2', 'q2_GeV2'):
        if key in value: _number(value[key], path+'.'+key)
    if 'q2_points_GeV2' in value:
        for i, v in enumerate(_list(value['q2_points_GeV2'], path+'.q2_points_GeV2')):
            _number(v, f'{path}.q2_points_GeV2[{i}]')
    for section, allowed in NUMERIC_OPTIONS.items():
        if section not in value: continue
        rows = _mapping(value[section], path+'.'+section, allowed)
        for key, v in rows.items():
            where = path+'.'+section+'.'+key
            if key in {'scheme', 'sampling'}: _text(v, where)
            elif key == 'mu_min' and v is None: continue
            elif key in {'nitn', 'neval', 'batch_size', 'nf'}: _number(v, where, integer=True, positive=True)
            elif key == 'warmup':
                from .numerical_parameters import validate_warmup
                try:validate_warmup(v)
                except ValueError as error:_error(where,str(error))
            elif key == 'seed': _number(v, where, integer=True)
            else: _number(v, where)
    if 'observable_transform' in value:
        if value['observable_transform'] not in {'identity', 'absolute'}:
            _error(path+'.observable_transform', 'expected identity or absolute')
    bindings = _mapping(value.get('lcda_bindings', {}), path+'.lcda_bindings')
    for key, row in bindings.items():
        where = path+'.lcda_bindings.'+key
        _identifier(key, where)
        _mapping(row, where, {'path', 'state', 'distribution', 'coordinates', 'overrides'})
        for name in {'path', 'state', 'distribution'} & row.keys(): _text(row[name], where+'.'+name)
        if 'coordinates' in row:
            coordinates = _list(row['coordinates'], where+'.coordinates')
            for name in coordinates: _identifier(name, where+'.coordinates')
            _unique(coordinates, where+'.coordinates')
        if 'overrides' in row:
            _mapping(row['overrides'], where+'.overrides')
            for name, v in row['overrides'].items():
                _identifier(name, where+'.overrides.'+name)
                if isinstance(v, dict):
                    _mapping(v, where+'.overrides.'+name, {'real', 'imag'}, {'real', 'imag'})
                    for k, x in v.items(): _number(x, where+'.overrides.'+name+'.'+k)
                else: _number(v, where+'.overrides.'+name)


def validate_schema(plan, strategy):
    """Validate a complete plan, returning a check or raising at its exact path."""
    _mapping(plan, 'plan', {'task', 'interaction', 'kinematics', 'calculation', 'output'},
             {'task', 'interaction', 'kinematics', 'calculation', 'output'})
    task = _mapping(plan['task'], 'plan.task', {'name', 'description', 'task_mode', 'matrix_element'},
                    {'name', 'description', 'matrix_element'})
    _text(task['name'], 'plan.task.name')
    if task.get('task_mode', 'standard') != 'standard': _error('plan.task.task_mode', 'expected standard')
    description = _mapping(task['description'], 'plan.task.description', {'process', 'observable'}, {'process', 'observable'})
    _text(description['observable'], 'plan.task.description.observable')
    process = _mapping(description['process'], 'plan.task.description.process', {'initial', 'finals'}, {'initial', 'finals'})
    _text(process['initial'], 'plan.task.description.process.initial')
    ids = ['initial']
    for i, row in enumerate(_list(process['finals'], 'plan.task.description.process.finals')):
        where = f'plan.task.description.process.finals[{i}]'
        _mapping(row, where, {'id', 'name'}, {'id', 'name'})
        ids.append(_identifier(row['id'], where+'.id')); _text(row['name'], where+'.name')
    _unique(ids, 'plan.task.description.process')
    element = _mapping(task['matrix_element'], 'plan.task.matrix_element',
        {'definition', 'coefficient_policy', 'insertion_factor', 'kinematic_variables'},
        {'definition', 'coefficient_policy', 'insertion_factor'})
    _text(element['definition'], 'plan.task.matrix_element.definition')
    if element['coefficient_policy'] not in {'unit', 'library'}: _error('plan.task.matrix_element.coefficient_policy', 'expected unit or library')
    _scalar(element['insertion_factor'], 'plan.task.matrix_element.insertion_factor')
    _mapping(element.get('kinematic_variables', {}), 'plan.task.matrix_element.kinematic_variables')
    interaction = _mapping(plan['interaction'], 'plan.interaction', {'kind', 'names', 'bindings'}, {'kind', 'names'})
    if interaction['kind'] not in {'operator', 'hamiltonian'}: _error('plan.interaction.kind', 'expected operator or hamiltonian')
    names = _list(interaction['names'], 'plan.interaction.names')
    for name in names: _text(name, 'plan.interaction.names')
    _unique(names, 'plan.interaction.names')
    for name, v in _mapping(interaction.get('bindings', {}), 'plan.interaction.bindings').items():
        _identifier(name, 'plan.interaction.bindings.'+name); _identifier(v, 'plan.interaction.bindings.'+name)
    kin = _mapping(plan['kinematics'], 'plan.kinematics', {'coordinates', 'component_order', 'vectors', 'states', 'constraints'}, {'coordinates', 'states'})
    if kin['coordinates'] not in COORDINATES: _error('plan.kinematics.coordinates', 'expected light_cone or cartesian')
    if 'component_order' in kin:
        order = _list(kin['component_order'], 'plan.kinematics.component_order')
        expected = {'plus', 'minus', 'x', 'y'} if kin['coordinates']=='light_cone' else {'t', 'x', 'y', 'z'}
        if len(order)!=4 or set(order)!=expected: _error('plan.kinematics.component_order', 'invalid coordinate labels')
        if kin['coordinates']=='cartesian' and order!=['t', 'x', 'y', 'z']: _error('plan.kinematics.component_order', 'Cartesian backend order is [t,x,y,z]')
    momentum_ids = []; states = _list(kin['states'], 'plan.kinematics.states'); state_ids = []
    for i, row in enumerate(states):
        where = f'plan.kinematics.states[{i}]'
        _mapping(row, where, {'state', 'momentum', 'partons', 'lcda', 'lcda_symbols', 'flavor_components', 'flavor_component', 'convolution'}, {'state', 'momentum', 'partons'})
        state_ids.append(_identifier(row['state'], where+'.state')); momentum_ids.append(_identifier(row['momentum'], where+'.momentum'))
        if 'lcda' in row: _text(row['lcda'], where+'.lcda')
        for k, v in _mapping(row.get('lcda_symbols', {}), where+'.lcda_symbols').items():
            _identifier(k, where+'.lcda_symbols.'+k); _identifier(v, where+'.lcda_symbols.'+k)
        parts = _list(row['partons'], where+'.partons')
        for j, part in enumerate(parts):
            point = f'{where}.partons[{j}]'
            _mapping(part, point, {'constituent', 'momentum', 'components'}, {'constituent', 'momentum'})
            if 'flavor_components' in row:
                _number(part['constituent'], point+'.constituent', integer=True, positive=True)
            else: _identifier(part['constituent'], point+'.constituent')
            momentum_ids.append(_identifier(part['momentum'], point+'.momentum'))
            if 'components' in part: _components(part['components'], point+'.components')
        declared = ['components' in p for p in parts]
        if any(declared) and not all(declared): _error(where+'.partons', 'components must be supplied for every parton or none')
        if 'flavor_components' in row:
            slots = [p['constituent'] for p in parts]
            if sorted(slots)!=list(range(1,len(parts)+1)): _error(where+'.partons', 'flavor slots must cover 1..N exactly once')
            for j, component in enumerate(_list(row['flavor_components'], where+'.flavor_components')):
                point=f'{where}.flavor_components[{j}]'
                if len(_list(component, point))!=len(parts)+1: _error(point, 'expected [coefficient, flavor_1, ..., flavor_N]')
                _scalar(component[0], point+'[0]')
                for f in component[1:]: _identifier(f, point)
        if 'convolution' in row:
            conv=_mapping(row['convolution'], where+'.convolution', {'independents'}, {'independents'})
            charts=_list(conv['independents'], where+'.convolution.independents', nonempty=False)
            if len(charts)!=len(parts)-1: _error(where+'.convolution.independents', 'expected N-1 independent parton coordinates')
            chart_ids=[]
            for j, chart in enumerate(charts):
                point=f'{where}.convolution.independents[{j}]'
                _mapping(chart, point, {'independent_parton','fraction','transverse_components'}, {'independent_parton','fraction','transverse_components'})
                chart_ids.append(_identifier(chart['independent_parton'], point+'.independent_parton'))
                _identifier(chart['fraction'], point+'.fraction')
                if len(_list(chart['transverse_components'], point+'.transverse_components'))!=2: _error(point+'.transverse_components', 'expected two coordinates')
                for v in chart['transverse_components']: _identifier(v, point+'.transverse_components')
            _unique(chart_ids, where+'.convolution.independents')
            if not set(chart_ids)<={p['momentum'] for p in parts}: _error(where+'.convolution.independents', 'independent_parton must reference this state\'s parton momentum')
    _unique(state_ids, 'plan.kinematics.states')
    if set(state_ids)!=set(ids): _error('plan.kinematics.states', 'states must match initial and all declared final IDs exactly')
    for i, row in enumerate(_list(kin.get('vectors', []), 'plan.kinematics.vectors', nonempty=False)):
        where=f'plan.kinematics.vectors[{i}]'
        _mapping(row, where, {'id','components','expression','coordinates','component_order'}, {'id'})
        momentum_ids.append(_identifier(row['id'], where+'.id'))
        if ('components' in row)==('expression' in row): _error(where, 'supply exactly one of components or expression')
        if 'components' in row: _components(row['components'], where+'.components')
        else: _scalar(row['expression'], where+'.expression')
        if 'coordinates' in row and row['coordinates'] not in COORDINATES: _error(where+'.coordinates', 'unknown coordinate system')
        if 'component_order' in row:
            coordinates=row.get('coordinates',kin['coordinates'])
            order=_list(row['component_order'],where+'.component_order')
            expected={'plus','minus','x','y'} if coordinates=='light_cone' else {'t','x','y','z'}
            if len(order)!=4 or set(order)!=expected: _error(where+'.component_order','invalid coordinate labels')
            if coordinates=='cartesian' and order!=['t','x','y','z']: _error(where+'.component_order','Cartesian backend order is [t,x,y,z]')
    _unique(momentum_ids, 'plan.kinematics momentum/vector IDs')
    if 'constraints' in kin:
        constraints=_mapping(kin['constraints'], 'plan.kinematics.constraints', {'mass_squared','q2'})
        if 'mass_squared' in constraints:
            for k,v in _mapping(constraints['mass_squared'],'plan.kinematics.constraints.mass_squared').items():
                if k not in set(ids)|set(momentum_ids): _error('plan.kinematics.constraints.mass_squared.'+k, 'unknown state or momentum ID')
                _scalar(v,'plan.kinematics.constraints.mass_squared.'+k)
        if 'q2' in constraints: _scalar(constraints['q2'], 'plan.kinematics.constraints.q2')
    calc=_mapping(plan['calculation'], 'plan.calculation', {'order','gs_power','loops','twists','approximations','propagator_mass_symbols'}, {'gs_power','loops','twists'})
    for key in ('gs_power','loops'): _number(calc[key], 'plan.calculation.'+key, integer=True, minimum=0)
    for flavor,symbol in _mapping(calc.get('propagator_mass_symbols',{}), 'plan.calculation.propagator_mass_symbols').items():
        _identifier(flavor,'plan.calculation.propagator_mass_symbols flavor')
        _identifier(symbol,'plan.calculation.propagator_mass_symbols.'+flavor)
    if 'order' in calc: _text(calc['order'], 'plan.calculation.order')
    for v in _list(calc['twists'],'plan.calculation.twists'):
        if not (type(v) is int and v>0) and not (isinstance(v,str) and re.fullmatch(r'twist-(?:[1-9][0-9]*|unclassified)',v)):
            _error('plan.calculation.twists','expected positive integers, twist-N or twist-unclassified')
    for v in _list(calc.get('approximations',[]),'plan.calculation.approximations',nonempty=False): _text(v,'plan.calculation.approximations')
    output=_mapping(plan['output'],'plan.output',{'items','numeric_parameters'},{'items'})
    items=_list(output['items'],'plan.output.items'); _unique(items,'plan.output.items')
    if any(not isinstance(v,str) or v not in OUTPUT_ITEMS for v in items): _error('plan.output.items','unknown result item')
    if 'diagrams' in items and items!=['diagrams']: _error('plan.output.items','diagrams is a standalone output mode')
    if 'numeric_parameters' in output: _numeric(output['numeric_parameters'],'plan.output.numeric_parameters')
    _strategy_schema(strategy)
    return [{'kind':'plan.schema','status':'pass','location':'plan/strategy','detail':'shared structure, field names, types and identifiers validated'}]


def _strategy_schema(strategy):
    _mapping(strategy,'strategy',{'matrix_element_definitions','extraction_method','pqcd_reduction'}, {'matrix_element_definitions','extraction_method'})
    if 'pqcd_reduction' in strategy:
        r=_mapping(strategy['pqcd_reduction'],'strategy.pqcd_reduction',{'enabled','exchange_topologies'},{'enabled'})
        if any(type(v) is not bool for v in r.values()): _error('strategy.pqcd_reduction','expected boolean switches')
    defs,methods=strategy['matrix_element_definitions'],strategy['extraction_method']
    if defs is None and methods is None: return
    for key,rows in [('matrix_element_definitions',defs),('extraction_method',methods)]:
        _list(rows,'strategy.'+key)
        interactions=[]
        for i,row in enumerate(rows):
            where=f'strategy.{key}[{i}]'
            if key=='matrix_element_definitions':
                _mapping(row,where,{'interaction','current','matrix_element','decomposition','decomposition_type','conventions','basis','coefficients','observables','angular_variables','pairing','normalization','source'},
                    {'interaction','current','matrix_element','decomposition','conventions','basis','coefficients','observables'})
                for name in ('interaction','current','matrix_element','decomposition','conventions'): _text(row[name],where+'.'+name)
                if row['current'] not in CURRENT_TYPES: _error(where+'.current','unsupported representation')
                if row.get('decomposition_type','covariant') not in DECOMPOSITION_TYPES: _error(where+'.decomposition_type','unknown decomposition type')
                for name in ('basis','coefficients'):
                    for v in _list(row[name],where+'.'+name):
                        if name=='basis':_text(v,where+'.'+name); _scalar(v,where+'.'+name)
                        elif not isinstance(v,str) or not re.fullmatch(COEFFICIENT_PATTERN,v): _error(where+'.'+name,'coefficient identifiers must be lowercase')
                if len(row['basis'])!=len(row['coefficients']): _error(where+'.coefficients','one coefficient required per basis element')
                _unique(row['coefficients'],where+'.coefficients')
                for name,v in _mapping(row['observables'],where+'.observables').items():
                    _identifier(name,where+'.observables.'+name); _text(v,where+'.observables.'+name); _scalar(v,where+'.observables.'+name)
                if not row['observables']: _error(where+'.observables','expected at least one observable')
            else:
                _mapping(row,where,{'interaction','method','steps','checks','substitutions','numerator_substitutions','left_projector','right_projector'}, {'interaction','method','steps','checks'})
                for name in ('interaction','method'): _text(row[name],where+'.'+name)
                if row['method'] not in EXTRACTION_METHODS: _error(where+'.method','unknown extraction method')
                for name in ('steps','checks'):
                    for v in _list(row[name],where+'.'+name): _text(v,where+'.'+name)
                for name in ('substitutions','numerator_substitutions'):
                    if name in row:
                        for k,v in _mapping(row[name],where+'.'+name).items(): _scalar(k,where+'.'+name); _scalar(v,where+'.'+name)
                for name in ('left_projector','right_projector'):
                    if name in row: _scalar(row[name],where+'.'+name)
            interactions.append(row['interaction'])
        _unique(interactions,'strategy.'+key)
    if {r['interaction'] for r in defs}!={r['interaction'] for r in methods}: _error('strategy','definitions and extraction methods must cover the same interactions')
