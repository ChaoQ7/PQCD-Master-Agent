"""Shared, deterministic checks of a planner's actual kinematic expressions.

This module never evaluates Python from a YAML document, changes a plan, or
chooses a physical channel/approximation.  Both planner hosts use the same
checks; a report distinguishes a verified identity from an unresolved condition.
"""
from __future__ import annotations

import ast
from collections import defaultdict
import json
import math
import re

import sympy as sp

from .convolution_coordinates import scalar, light_cone_components


def _check(kind, status, location, detail, **evidence):
    return dict(kind=kind, status=status, location=location, detail=str(detail), **evidence)


def _names(plan):
    process = plan.get('task', {}).get('description', {}).get('process', {})
    names = {'initial': process.get('initial')}
    names.update({s['id']: s.get('name') for s in process.get('finals', [])})
    return {s['state']: s.get('lcda', names.get(s['state']))
            for s in plan.get('kinematics', {}).get('states', [])}


def _library(plan, library=None):
    """Load selected records only; no channel-specific numerical defaults."""
    requested = set(_names(plan).values())
    if library is None:
        from .common import LCDA_LIBRARY
        from .lcda_context import PROJECTOR_FILES
        projectors = [r for name in PROJECTOR_FILES if (LCDA_LIBRARY/name).is_file()
                      for r in json.loads((LCDA_LIBRARY/name).read_text(encoding='utf-8'))]
        models = [r for path in LCDA_LIBRARY.glob('NLCDA_*.cq')
                  for r in json.loads(path.read_text(encoding='utf-8'))]
    else:
        projectors = library.get('projectors', library.get('selected_projectors', [])) or []
        models = library.get('numerical_models', library.get('selected_numerical_models', [])) or []
    return ({r['name']: r for r in projectors if r.get('name') in requested},
            {r['name']: r for r in models if r.get('name') in requested})


def _parameter(value):
    if isinstance(value, dict):
        if 'value' in value:
            value = value['value']
        elif set(value) <= {'real', 'imag'} and 'real' in value:
            return scalar(value['real']) + sp.I*scalar(value.get('imag', 0))
        else:
            raise ValueError('Expected a scalar parameter value')
    if isinstance(value, bool) or value is None:
        raise ValueError('Expected a scalar parameter value')
    return scalar(value)


def numeric_symbols(plan, library=None):
    """Resolve unique selected-model scalar parameters without cross-state overrides.

    A parameter with different values in two selected models is deliberately
    left unresolved unless the task explicitly supplies a scalar binding. DA
    parameters remain scoped to their LCDA; they do not become global defaults.
    """
    projectors, models = _library(plan, library)
    candidates = defaultdict(list)
    states = plan.get('kinematics', {}).get('states', [])
    names = _names(plan)
    for state in states:
        model = models.get(names.get(state['state']), {})
        aliases = state.get('lcda_symbols', {})
        for name, record in (model.get('parameters') or {}).items():
            try:
                value = _parameter(record)
            except (TypeError, ValueError, ArithmeticError):
                continue
            alias = aliases.get(name, name)
            if not isinstance(alias, str) or not alias.isidentifier():
                continue
            candidates[alias].append((value, str(model.get('name')), state['state']))
    bindings, sources, ambiguous = {}, {}, {}
    for name, records in candidates.items():
        first = records[0][0]
        if all(sp.simplify(value-first) == 0 for value, _, _ in records):
            bindings[sp.Symbol(name)] = first
            sources[name] = ['library:'+model+':'+sid for _, model, sid in records]
        else:
            ambiguous[name] = [dict(model=model, state=sid, value=str(value))
                               for value, model, sid in records]
    explicit = plan.get('output', {}).get('numeric_parameters', {}).get('symbols', {}) or {}
    if not isinstance(explicit, dict):
        raise ValueError('plan.output.numeric_parameters.symbols must be a mapping')
    for name, value in explicit.items():
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError('Invalid scalar symbol: '+str(name))
        bindings[sp.Symbol(name)] = _parameter(value)
        sources[name] = ['plan.output.numeric_parameters.symbols.'+name]
        ambiguous.pop(name, None)
    # Resolve task expressions such as m_sum=mB+mP, without replacing a binding
    # by itself or silently assigning a value to a cyclic symbol definition.
    for _ in range(len(bindings)+1):
        updated = {name: sp.simplify(value.subs({k:v for k,v in bindings.items() if k != name},
                                              simultaneous=True))
                   for name, value in bindings.items()}
        if updated == bindings: break
        bindings = updated
    return bindings, sources, ambiguous, projectors


def _dot(first, second):
    return first[0]*second[1]+first[1]*second[0]-first[2]*second[2]-first[3]*second[3]


def _substitute(value, bindings):
    for _ in range(4):
        result = value.applyfunc(lambda e: sp.simplify(e.subs(bindings, simultaneous=True))) \
            if isinstance(value, sp.MatrixBase) else sp.simplify(value.subs(bindings, simultaneous=True))
        if result == value: break
        value = result
    return value


def _real_number(value):
    value = sp.simplify(value)
    if value.free_symbols:
        return None
    if value.has(sp.zoo, sp.nan, sp.oo, -sp.oo):
        raise ValueError('Nonfinite kinematic expression: '+str(value))
    number = complex(value.evalf())
    if not math.isfinite(number.real) or not math.isfinite(number.imag) or abs(number.imag) > 1e-10:
        raise ValueError('Expected a finite real kinematic invariant: '+str(value))
    return number.real


class Expressions:
    """Restricted scalar/vector/tensor arithmetic, in light-cone components."""
    def __init__(self, vectors=None):
        self.vectors = dict(vectors or {})

    def read(self, text):
        def matrix(value): return isinstance(value, sp.MatrixBase)
        def vector(value):
            if not matrix(value) or value.shape != (4, 1):
                raise ValueError('Expected a declared four-vector')
            return value
        def read(node):
            if isinstance(node, ast.Constant) and type(node.value) in (int, float):
                return scalar(node.value)
            if isinstance(node, ast.Name):
                if node.id in self.vectors: return self.vectors[node.id]
                return {'I':sp.I, 'Pi':sp.pi}.get(node.id, sp.Symbol(node.id))
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
                return read(node.operand)*(-1 if isinstance(node.op, ast.USub) else 1)
            if isinstance(node, ast.BinOp):
                a, b = read(node.left), read(node.right)
                if isinstance(node.op, (ast.Add, ast.Sub)):
                    if matrix(a) != matrix(b) or (matrix(a) and a.shape != b.shape):
                        raise ValueError('Expression mixes scalar and vector/tensor shapes')
                    return a+b if isinstance(node.op, ast.Add) else a-b
                if isinstance(node.op, ast.Mult):
                    if matrix(a) and matrix(b):
                        raise ValueError('Use SP or Wedge for products of four-vectors')
                    return a*b
                if isinstance(node.op, ast.Div):
                    if matrix(b): raise ValueError('Vector/tensor denominator is not a scalar')
                    return a/b
                if isinstance(node.op, ast.Pow):
                    if matrix(a) or matrix(b):
                        raise ValueError('A vector power is not a scalar invariant; use SP(p,p)')
                    return a**b
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
                name = node.func.id; args = [read(arg) for arg in node.args]
                if name == 'Vec' and len(args)==4 and not any(matrix(a) for a in args):
                    return sp.ImmutableMatrix(args)
                if name in {'SP', 'Wedge'} and len(args)==2:
                    a,b = map(vector,args)
                    return _dot(a,b) if name=='SP' else a*b.T-b*a.T
                functions = {'Sqrt':sp.sqrt, 'sqrt':sp.sqrt, 'Abs':sp.Abs, 'Exp':sp.exp,
                             'exp':sp.exp, 'Log':sp.log, 'log':sp.log, 'sin':sp.sin,
                             'cos':sp.cos, 'conjugate':sp.conjugate}
                if name in functions and len(args)==1 and not matrix(args[0]):
                    return functions[name](args[0])
            raise ValueError('Unsupported executable kinematic expression: '+str(text))
        try:
            value = read(ast.parse(str(text).replace('^','**'), mode='eval').body)
        except SyntaxError as error:
            raise ValueError('Invalid executable kinematic expression: '+str(text)) from error
        if any(entry.has(sp.zoo,sp.nan,sp.oo,-sp.oo) for entry in value) if matrix(value) else value.has(sp.zoo,sp.nan,sp.oo,-sp.oo):
            raise ValueError('Nonfinite executable kinematic expression: '+str(text))
        return value


def _vectors(plan):
    kin = plan.get('kinematics', {})
    coordinates = kin.get('coordinates', 'light_cone')
    order = kin.get('component_order')
    values = {}; incomplete = []
    for state in kin.get('states', []):
        momenta=[]
        for part in state.get('partons', []):
            name = part['momentum']
            if 'components' not in part:
                incomplete.append(name)
                values[name] = sp.ImmutableMatrix([sp.Symbol(name+'_'+axis) for axis in ('plus','minus','x','y')])
            else:
                values[name] = sp.ImmutableMatrix(light_cone_components(part['components'], coordinates, order))
            momenta.append(values[name])
        values[state['momentum']] = sum(momenta,sp.zeros(4,1)).applyfunc(sp.simplify)
    pending = {item['id']:item for item in kin.get('vectors', [])}
    while pending:
        ready=[]
        for name,item in pending.items():
            if 'components' in item:
                values[name] = sp.ImmutableMatrix(light_cone_components(item['components'],
                    item.get('coordinates',coordinates),item.get('component_order', order)))
                ready.append(name)
            elif 'expression' in item:
                tree=ast.parse(str(item['expression']),mode='eval')
                dependencies={node.id for node in ast.walk(tree) if isinstance(node,ast.Name)}
                if dependencies & pending.keys():continue
                vector=Expressions(values).read(item['expression'])
                if not isinstance(vector,sp.MatrixBase) or vector.shape!=(4,1):
                    raise ValueError('Auxiliary expression is not a four-vector: '+name)
                values[name]=vector.applyfunc(sp.simplify);ready.append(name)
            else:
                raise ValueError('Auxiliary vector needs components or expression: '+name)
        if not ready: raise ValueError('Cyclic auxiliary vector definitions: '+', '.join(pending))
        for name in ready:del pending[name]
    return values,incomplete


def _target_q2(plan):
    kin=plan.get('kinematics',{});constraints=kin.get('constraints') or {}
    parameters=plan.get('output',{}).get('numeric_parameters') or {}
    targets=[]
    if 'q2' in constraints:targets.append(('plan.kinematics.constraints.q2',_parameter(constraints['q2'])))
    for key in ('q2_GeV2','q2'):
        if key in parameters:targets.append(('plan.output.numeric_parameters.'+key,_parameter(parameters[key])))
        if key in (parameters.get('symbols') or {}):
            targets.append(('plan.output.numeric_parameters.symbols.'+key,_parameter(parameters['symbols'][key])))
    variables=plan.get('task',{}).get('matrix_element',{}).get('kinematic_variables') or {}
    variables={**variables,'observable':plan.get('task',{}).get('description',{}).get('observable','')}
    for name,text in variables.items():
        # Only an explicit numeric assignment is a numerical target. Formula
        # prose such as q²=p²-... is never parsed as a value or as proof.
        matches=re.findall(r'(?<![A-Za-z_])q\s*(?:\^?\s*2|²)\s*=\s*'
            r'(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)(?![A-Za-z0-9_.])(?!\s*[+*/-])',str(text))
        for value in matches:
            targets.append(('plan.task.matrix_element.kinematic_variables.'+str(name),scalar(value)))
    return targets


def _comparison(actual,target,bindings,kind,location,require_numeric):
    first,second=_substitute(actual,bindings),_substitute(target,bindings)
    residual=sp.simplify(first-second)
    evidence=dict(actual=str(first),expected=str(second),residual=str(residual))
    if residual == 0:
        return _check(kind,'pass',location,'Exact invariant identity',**evidence)
    unresolved=sorted(map(str,residual.free_symbols))
    if unresolved:
        return _check(kind,'fail' if require_numeric else 'conditional',location,
            'Invariant requires unresolved symbols: '+', '.join(unresolved),**evidence)
    value=_real_number(residual);scale=max(1.0,abs(_real_number(first)),abs(_real_number(second)))
    status='pass' if abs(value)<=1e-8+1e-7*scale else 'fail'
    return _check(kind,status,location,'Invariant agrees within numerical tolerance' if status=='pass' else 'Declared invariant disagrees with actual components',**evidence)


def _reference_checks(plan,vectors,bindings,projectors,require_numeric):
    checks=[];names=_names(plan)
    twists={('twist-'+str(t)) if type(t) is int else str(t) for t in plan.get('calculation',{}).get('twists',[])}
    for state in plan.get('kinematics',{}).get('states',[]):
        record=projectors.get(names.get(state['state']),{})
        definition=record.get('reference_vectors')
        if not definition:continue
        # A library may declare a pair for its twist-3 tensor term although
        # this particular calculation retained only a term without the pair.
        selected=[record[key] for key in twists if key in record]
        if selected and not any(re.search(r'\b(?:GS|Slash)\s*\(\s*[nv]\s*\)',str(term)) for term in selected):continue
        sid=state['state'];aliases={'n':'n_'+sid,'v':'v_'+sid,**state.get('lcda_symbols',{})}
        ids=[aliases['n'],aliases['v']];P=vectors[state['momentum']]
        explicit=[name in vectors for name in ids]
        location='plan.kinematics.states.'+sid+'.lcda_symbols'
        plus,minus,x,y=map(sp.simplify,P)
        direction='plus' if minus==x==y==0 and plus!=0 else 'minus' if plus==x==y==0 and minus!=0 else None
        pair={'n':sp.ImmutableMatrix([1,0,0,0] if direction=='plus' else [0,1,0,0]),
              'v':sp.ImmutableMatrix([0,1,0,0] if direction=='plus' else [1,0,0,0])}
        if not all(explicit) and direction is None:
            checks.append(_check('lcda.reference_pair','fail' if require_numeric else 'conditional',location,
                'The external momentum is not on a unique longitudinal null ray; bind an explicit lightlike dual pair'))
            continue
        n,v=[vectors.get(aliases[role],pair[role]) for role in ('n','v')]
        for value,target,label in [(_dot(n,n),0,'n^2'),(_dot(v,v),0,'v^2'),(_dot(n,v),1,'n.v')]:
            checks.append(_comparison(value,sp.Integer(target),bindings,'lcda.reference_pair',location+'.'+label,require_numeric))
        # Explicit pairs may be reciprocally rescaled.  Their null rays must
        # still have opposite spatial directions with n along the hadron.
        cart=lambda a:sp.ImmutableMatrix([(a[0]+a[1])/sp.sqrt(2),a[2],a[3],(a[0]-a[1])/sp.sqrt(2)])
        pc,nc,vc=[_substitute(cart(a),bindings) for a in (P,n,v)]
        for ray,label,sign in [(nc,'n',1),(vc,'v',-1)]:
            cross=sp.Matrix(ray[1:4]).cross(sp.Matrix(pc[1:4]))
            for value in cross:
                if sp.simplify(value)!=0:
                    checks.append(_comparison(value,sp.Integer(0),{},'lcda.reference_direction',location+'.'+label,require_numeric))
                    break
            orientation=sp.simplify(sign*sum(ray[i]*pc[i] for i in (1,2,3)))
            number=_real_number(orientation)
            if number is not None and number<=0:
                checks.append(_check('lcda.reference_direction','fail',location+'.'+label,
                    'Reference ray has the wrong spatial orientation or zero recoil requires an explicit limiting convention'))
    return checks


def projection_conditions(plan,strategy,entry,reader,bindings):
    """Use exactly stage four's numerator-then-full scalar substitutions.

    The plan's hard-kernel approximations are not applied to a physical basis.
    Only conditions explicitly attached to this extraction method affect it.
    """
    method=next((m for m in strategy.get('extraction_method') or []
                 if m.get('interaction')==entry.get('interaction')), {})
    operations={reader.read(k):reader.read(v) for k,v in method.get('substitutions',{}).items()}
    numerator={reader.read(k):reader.read(v) for k,v in method.get('numerator_substitutions',{}).items()}
    if any(isinstance(k,sp.MatrixBase) or isinstance(v,sp.MatrixBase) for k,v in (*operations.items(),*numerator.items())):
        raise ValueError('Projection substitutions must be scalar; use explicit matrices for spinor conditions')
    def apply(value):
        if numerator:value=value.subs(numerator,simultaneous=True)
        if operations:value=value.subs(operations,simultaneous=True)
        return value.applyfunc(sp.simplify) if isinstance(value,sp.MatrixBase) else sp.simplify(value)
    # Reject contradictory point conditions on symbols used by total external
    # momenta. A hard numerator operation on an integration fraction is a
    # different scope and must not be mistaken for changing the physical point.
    external=set()
    for state in plan.get('kinematics',{}).get('states',[]):
        value=reader.vectors.get(state['momentum'])
        if value is not None:external.update(value.free_symbols)
    checks=[]
    for lhs,rhs in (*operations.items(),*numerator.items()):
        if not lhs.free_symbols & external:continue
        a,b=_substitute(lhs,bindings),_substitute(rhs,bindings)
        if a.free_symbols or b.free_symbols:continue
        difference=sp.simplify(a-b)
        numeric=_real_number(difference)
        if numeric is not None and abs(numeric)>1e-8+1e-7*max(1,abs(_real_number(a)),abs(_real_number(b))):
            checks.append(_check('basis.point_conditions','fail',
                'strategy.extraction_method.'+str(entry.get('interaction')),
                'Projection condition changes an externally bound kinematic parameter at the declared numerical point',
                condition=str(lhs)+' = '+str(rhs),actual=str(a),required=str(b)))
    return apply,checks,method


def _basis_checks(plan,strategy,vectors,bindings,require_numeric):
    checks=[];reader=Expressions(vectors)
    # Integration variables are legitimate symbols in a fully assembled hard
    # amplitude, but unknown names in an observable are never executable bindings.
    integration=set()
    for state in plan.get('kinematics',{}).get('states',[]):
        for chart in state.get('convolution',{}).get('independents',[]):
            integration.add(chart.get('fraction'));integration.update(chart.get('transverse_components',[]))
    known=set(map(str,bindings))|integration
    for index,entry in enumerate(strategy.get('matrix_element_definitions') or []):
        location='strategy.matrix_element_definitions['+str(index)+']'
        if entry.get('decomposition_type','covariant')!='covariant':
            checks.append(_check('basis.rank','conditional',location+'.basis','Angular/helicity basis requires its declared projection measure'))
            continue
        current=entry.get('current');basis=[]
        if current not in {'vector','tensor','scalar'}:
            # The execution engine retains the authoritative Clifford/matrix
            # algebra.  Do not call a Dirac object a four-vector to fake a rank.
            checks.append(_check('basis.rank','conditional',location+'.basis','Dirac matrix basis is checked by the shared algebra/projection engine'))
            continue
        try:
            apply,condition_checks,method=projection_conditions(plan,strategy,entry,reader,bindings)
            checks.extend(condition_checks)
            if 'left_projector' in method or 'right_projector' in method:
                checks.append(_check('basis.rank','unverified',location+'.basis',
                    'The extraction compares a declared spinor sandwich; rank must be checked after its actual left/right matrix projectors'))
                continue
            for text in entry.get('basis',[]):
                expression=apply(reader.read(text))
                expected={'vector':(4,1),'tensor':(4,4),'scalar':None}[current]
                actual=expression.shape if isinstance(expression,sp.MatrixBase) else None
                if actual!=expected:raise ValueError('Expected '+str(expected)+' basis, received '+str(actual))
                basis.append(expression)
            columns=[sp.Matrix(list(item)) if isinstance(item,sp.MatrixBase) else sp.Matrix([item]) for item in basis]
            if not columns:raise ValueError('Empty coefficient basis')
            matrix=sp.Matrix.hstack(*columns).applyfunc(sp.simplify)
            rank=matrix.rank()
            checks.append(_check('basis.rank','pass' if rank==len(columns) else 'fail',location+'.basis',
                'Symbolic basis rank '+str(rank)+' for '+str(len(columns))+' declared coefficients',rank=rank,columns=len(columns)))
            numeric=_substitute(matrix,bindings)
            if rank==len(columns) and not numeric.free_symbols:
                numeric_rank=numeric.rank()
                checks.append(_check('basis.numeric_rank','pass' if numeric_rank==len(columns) else 'fail',location+'.basis',
                    'Basis rank at the actual numerical point is '+str(numeric_rank),rank=numeric_rank,columns=len(columns)))
        except (ValueError,TypeError,ArithmeticError) as error:
            checks.append(_check('basis.expression','fail',location+'.basis',error))
        coefficients=set(entry.get('coefficients') or [])
        for name,text in (entry.get('observables') or {}).items():
            try:
                value=reader.read(text)
                if isinstance(value,sp.MatrixBase):raise ValueError('A physical observable must be scalar')
                unresolved=set(map(str,value.free_symbols))-known-coefficients
                if unresolved:
                    checks.append(_check('observable.symbols','fail' if require_numeric else 'conditional',location+'.observables.'+name,
                        'Unbound scalar names: '+', '.join(sorted(unresolved))))
            except (ValueError,TypeError,ArithmeticError) as error:
                checks.append(_check('observable.expression','fail',location+'.observables.'+name,error))
    return checks


def inspect(plan,strategy,library=None,require_numeric=None):
    """Inspect an unmodified plan and return machine-verifiable evidence.

    Optional constraints are ``kinematics.constraints.mass_squared`` (mapping
    state IDs or momenta to scalar targets) and ``kinematics.constraints.q2``.
    A single initial/final form-factor calculation needs an explicit q² target
    when numerical output is requested. Ordinary many-body amplitudes do not.
    """
    checks=[];invariants={};basis={}
    items=plan.get('output',{}).get('items',[])
    if require_numeric is None:require_numeric=bool(set(items)&{'numerical_result','numerical_program'})
    try:
        bindings,sources,ambiguous,projectors=numeric_symbols(plan,library)
        vectors,incomplete=_vectors(plan)
    except (ValueError,TypeError,KeyError,ArithmeticError) as error:
        return dict(status='fail',checks=[_check('kinematics.parse','fail','plan.kinematics',error)])
    if incomplete:
        checks.append(_check('kinematics.components','fail' if require_numeric else 'conditional','plan.kinematics.states',
            'Explicit external components are required for numerical invariant checks: '+', '.join(incomplete)))
    try:
        from .convolution_measure import from_plan
        if plan.get('interaction') and plan.get('kinematics',{}).get('states') and items!=['diagrams']:
            from .flavor_components import expand
            for branch in expand(plan):
                measure=from_plan(branch['plan'])
                for state in measure.get('states',[]):
                    result=state.get('coordinate_check',{})
                    checks.append(_check('convolution.coordinates','pass' if result.get('checked') else 'conditional',
                        'plan.kinematics.states.'+state['state']+'.convolution',
                        'Actual momentum components agree with the declared independent coordinates' if result.get('checked') else result.get('reason','Coordinates constructed by backend')))
    except (ValueError,TypeError,KeyError,ArithmeticError) as error:
        checks.append(_check('convolution.coordinates','fail','plan.kinematics.states',error))
    states=plan.get('kinematics',{}).get('states',[])
    constraints=plan.get('kinematics',{}).get('constraints') or {}
    masses=constraints.get('mass_squared') or {}
    by_id={s['state']:s['momentum'] for s in states}
    for state in states:
        name=state['momentum'];value=sp.simplify(_dot(vectors[name],vectors[name]))
        evaluated=_substitute(value,bindings)
        invariants[name]={'mass_squared':str(evaluated)}
        number=_real_number(evaluated)
        if number is None:
            checks.append(_check('kinematics.mass_squared','fail' if require_numeric else 'conditional','plan.kinematics.states.'+state['state'],
                'Invariant has unresolved symbols: '+', '.join(sorted(map(str,evaluated.free_symbols))),actual=str(evaluated)))
        else:invariants[name]['mass_squared_GeV2']=number
        if state['state'] in masses or name in masses:
            target=masses[state['state']] if state['state'] in masses else masses[name]
            checks.append(_comparison(value,_parameter(target),bindings,'kinematics.mass_constraint',
                'plan.kinematics.constraints.mass_squared.'+state['state'],require_numeric))
    for key in masses:
        if key not in by_id and key not in by_id.values():
            checks.append(_check('kinematics.mass_constraint','fail','plan.kinematics.constraints.mass_squared.'+key,'No declared external state or momentum has this identifier'))
    initial=[s for s in states if s['state']=='initial'];finals=[s for s in states if s['state']!='initial']
    if len(initial)==1 and len(finals)==1:
        q=vectors[initial[0]['momentum']]-vectors[finals[0]['momentum']]
        value=sp.simplify(_dot(q,q));evaluated=_substitute(value,bindings)
        invariants['transfer']={'q2':str(evaluated)}
        try:
            target_q2=_target_q2(plan)
            wants_ff=bool(strategy.get('matrix_element_definitions'))
            if not target_q2 and require_numeric and wants_ff:
                checks.append(_check('kinematics.q2','fail','plan.output.numeric_parameters.q2_GeV2',
                    'Numerical single-hadron coefficient extraction needs an explicit q² target'))
            for location,target in target_q2:
                checks.append(_comparison(value,target,bindings,'kinematics.q2',location,require_numeric))
            number=_real_number(evaluated)
            if number is not None:invariants['transfer']['q2_GeV2']=number
        except (ValueError,TypeError,ArithmeticError) as error:
            checks.append(_check('kinematics.q2','fail','plan.kinematics',error))
    try:checks.extend(_reference_checks(plan,vectors,bindings,projectors,require_numeric))
    except (ValueError,TypeError,ArithmeticError) as error:
        checks.append(_check('lcda.reference_pair','fail','plan.kinematics',error))
    checks.extend(_basis_checks(plan,strategy,vectors,bindings,require_numeric))
    status='fail' if any(c['status']=='fail' for c in checks) else 'conditional' if any(c['status']=='conditional' for c in checks) else 'pass'
    return dict(status=status,checks=checks,invariants=invariants,parameter_sources=sources,
                ambiguous_parameters=ambiguous,scope='Declared coordinates, invariants, explicit mass/q² constraints, reference pairs, executable bases and observable scalar bindings; no physical normalization proof')


def solve_two_body_kinematics(initial_mass,final_mass,q2,direction='minus',initial_rapidity=0,
                              numeric_parameters=None):
    """Return symbolic momentum relations; numerical substitution only checks them.

    Numeric input masses bind M/mPkin, rather than replacing those symbols in
    the plan. Explicit scalar names/expressions are also accepted. q²=0 and a
    massless final state are exact selected constraints, never rounded limits.
    """
    if direction not in {'plus','minus'}:raise ValueError('direction must be plus or minus')
    raw=list(map(_parameter,(initial_mass,final_mass,q2,initial_rapidity)))
    names=['M','mPkin','q2','rapidity'];bindings={}
    for name,value in (numeric_parameters or {}).items():
        if not isinstance(name,str) or not name.isidentifier():raise ValueError('Numeric-check parameter names must be scalar identifiers')
        parsed=_parameter(value)
        if _real_number(parsed) is None:raise ValueError('Numeric-check parameters must be fixed real scalars')
        bindings[sp.Symbol(name)]=parsed
    symbolic=[]
    for name,value in zip(names,raw):
        if value.free_symbols:
            symbolic.append(value)
        else:
            number=_real_number(value)
            if number is None:raise ValueError('Kinematic inputs must be real scalars or explicit scalar expressions')
            symbol=sp.Symbol(name);symbolic.append(symbol)
            if symbol in bindings and sp.simplify(bindings[symbol]-value)!=0:
                raise ValueError('Numerical check conflicts with the supplied '+name)
            bindings[symbol]=value
    M,m,t,y=symbolic
    if M==m:raise ValueError('Use independent mass symbols unless equality is an explicit physical constraint')
    evaluated=[sp.simplify(value.subs(bindings)) for value in symbolic]
    values=[_real_number(value) for value in evaluated]
    if values[0] is not None and values[0]<=0:raise ValueError('Initial mass must be positive')
    if values[1] is not None and values[1]<0:raise ValueError('Final mass must be nonnegative')
    energy=(M**2+m**2-t)/(2*M)
    radicand=sp.expand((M**2+m**2-t)**2-4*M**2*m**2)
    boost=sp.S.One if raw[3]==0 else sp.exp(y)
    inverse_boost=sp.S.One if raw[3]==0 else sp.exp(-y)
    conditions=['Initial mass > 0','Final mass >= 0',
                'Final energy >= 0; Kallen discriminant >= 0',
                'Future-directed branch of the final longitudinal momentum']
    if raw[2]==0:
        # This branch is exact under q²=0 and M>=m; keep both masses symbolic.
        large=M/sp.sqrt(2);small=m**2/(sp.sqrt(2)*M)
        conditions.append('At q²=0: initial mass >= final mass')
        if raw[1]==0:small=sp.S.Zero
    elif raw[1]==0:
        large=(M**2-t)/(sp.sqrt(2)*M);small=sp.S.Zero
        conditions.append('Massless final state: q² <= initial mass squared')
    else:
        large=(M**2+m**2-t+sp.sqrt(radicand))/(2*sp.sqrt(2)*M)
        small=(M**2+m**2-t-sp.sqrt(radicand))/(2*sp.sqrt(2)*M)
    ppplus,ppminus=(large*boost,small*inverse_boost) if direction=='plus' else (small*boost,large*inverse_boost)
    first=sp.Matrix([M*boost/sp.sqrt(2),M*inverse_boost/sp.sqrt(2),0,0])
    second=sp.Matrix([ppplus,ppminus,0,0])
    exact_rules={}
    if raw[1]==0:exact_rules[m]=sp.S.Zero
    if raw[2]==0:exact_rules[t]=sp.S.Zero
    symbolic_residuals={
        'initial_mass_squared':sp.simplify(_dot(first,first)-M**2),
        'final_mass_squared':sp.simplify((_dot(second,second)-m**2).subs(exact_rules)),
        'q2':sp.simplify((_dot(first-second,first-second)-t).subs(exact_rules))}
    if any(value!=0 for value in symbolic_residuals.values()):
        raise ValueError('Symbolic momentum solution failed invariant back-substitution')
    component_values=None;numeric_residuals=None
    if all(value is not None for value in values):
        fixed_M,fixed_m,fixed_t,fixed_y=map(_parameter,values)
        fixed_energy=(fixed_M**2+fixed_m**2-fixed_t)/(2*fixed_M)
        fixed_momentum_squared=sp.simplify(fixed_energy**2-fixed_m**2)
        if _real_number(fixed_energy)<0 or _real_number(fixed_momentum_squared)<-1e-10:
            raise ValueError('The requested masses and q² have no real future-directed final momentum')
        if raw[2]==0 and values[0]<values[1]:raise ValueError('The q²=0 future-directed branch requires initial mass >= final mass')
        evaluated_first=first.subs(bindings);evaluated_second=second.subs(bindings)
        component_values={name:float(value.evalf()) for name,value in zip(
            ['p_plus','p_minus','p_prime_plus','p_prime_minus'],
            [evaluated_first[0],evaluated_first[1],evaluated_second[0],evaluated_second[1]])}
        numeric_residuals={name:float(value.subs(bindings).evalf()) for name,value in {
            'initial_mass_squared':_dot(first,first)-M**2,
            'final_mass_squared':_dot(second,second)-m**2,
            'q2':_dot(first-second,first-second)-t}.items()}
        scale=max(1.0,values[0]**2,values[1]**2,abs(values[2]))
        if any(abs(value)>1e-8*scale for value in numeric_residuals.values()):
            raise ValueError('Kinematic solver failed numerical invariant back-substitution')
    def expression(value):
        return 0 if value==0 else str(value).replace('sqrt(', 'Sqrt(').replace('exp(', 'Exp(')
    primary={'p_plus':expression(first[0]),'p_minus':expression(first[1]),
             'p_prime_plus':expression(second[0]),'p_prime_minus':expression(second[1])}
    used=set().union(*(value.free_symbols for value in [*first,*second,M,m,t]))
    parameter_values={str(name):float(value) for name,value in bindings.items() if name in used}
    return dict(status='ok',representation='symbolic',coordinates='light_cone',
        component_order=['plus','minus','x','y'],symbols=parameter_values,
        component_expressions=primary,
        initial_components=[primary['p_plus'],primary['p_minus'],0,0],
        final_components=[primary['p_prime_plus'],primary['p_prime_minus'],0,0],
        constraints={'mass_squared':{'initial':expression(M**2),'final1':expression(m**2)},'q2':expression(t)},
        symbolic_residuals={name:str(value) for name,value in symbolic_residuals.items()},conditions=conditions,
        numeric_check={'checked':component_values is not None,'parameters':parameter_values,
            'component_values':component_values,'residuals':numeric_residuals,
            'purpose':'Back-substitution check only; keep component_expressions in the plan'},
        direction=direction,initial_rapidity=expression(y) if raw[3]!=0 else 0)
