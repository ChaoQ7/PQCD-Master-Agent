"""Expand declared external-state flavor sums without changing their momenta.

Rows describe ket coefficients. The amplitude uses c for incoming states and
conjugate(c) for outgoing bras. No rate-level or identical-particle factor is
inferred here. All explicit component weights are applied only by X-amplitude.
"""
import ast
from copy import deepcopy
from itertools import product
import re

KEY = 'flavor_components'
FLAVOR = re.compile(r'^(?:anti_)?[a-z][a-z0-9_]*$')


def has_components(plan):
    return any(KEY in state for state in plan['kinematics']['states'])


def coefficient(value):
    if type(value) is int:
        value = str(value)
    if not isinstance(value, str) or not value.strip():
        raise ValueError('Flavor coefficients must be exact scalar strings, e.g. 1/Sqrt(2)')
    tree = ast.parse(value, mode='eval')
    def visit(node):
        if isinstance(node, ast.Constant) and type(node.value) is int:return
        if isinstance(node, ast.Name) and not node.id.startswith('_'):return
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            visit(node.operand);return
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)):
            visit(node.left);visit(node.right);return
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in ('Sqrt', 'sqrt', 'Sin', 'Cos', 'sin', 'cos', 'conjugate')
                and len(node.args)==1 and not node.keywords):
            visit(node.args[0]);return
        raise ValueError('Unsupported flavor coefficient expression: '+value)
    visit(tree.body)
    return value


def expand(plan):
    """Return resolved branch plans; the caller never mutates the input plan."""
    choices=[]
    for state in plan['kinematics']['states']:
        parts=state['partons'];rows=state.get(KEY)
        if rows is None:
            if any(not isinstance(p['constituent'],str) for p in parts):
                raise ValueError(state['state']+': integer constituent requires flavor_components')
            choices.append([None]);continue
        if not isinstance(rows,list) or not rows:
            raise ValueError(state['state']+': flavor_components must be a nonempty row list')
        slots=[p['constituent'] for p in parts]
        if any(type(i) is not int for i in slots) or sorted(slots)!=list(range(1,len(parts)+1)):
            raise ValueError(state['state']+': constituent slots must cover 1..N exactly once')
        parsed=[]
        for index,row in enumerate(rows,1):
            if not isinstance(row,list) or len(row)!=len(parts)+1:
                raise ValueError(state['state']+': each flavor row is [coefficient, flavor_1, ..., flavor_N]')
            weight=coefficient(row[0]);flavors=row[1:]
            if any(not isinstance(f,str) or not FLAVOR.fullmatch(f) for f in flavors):
                raise ValueError(state['state']+': flavor rows require explicit particle names')
            parsed.append(dict(index=index,coefficient=weight,flavors=list(flavors)))
        choices.append(parsed)
    result=[]
    for number,selected in enumerate(product(*choices),1):
        branch=deepcopy(plan);terms=[];weights=[]
        for state,choice in zip(branch['kinematics']['states'],selected):
            if choice is None:continue
            state.pop(KEY)
            for part in state['partons']:
                part['constituent']=choice['flavors'][part['constituent']-1]
            state['flavor_component']=deepcopy(choice)
            term=dict(choice,state=state['state'])
            term['amplitude_coefficient']=(choice['coefficient'] if state['state']=='initial'
                                          else 'conjugate(('+choice['coefficient']+'))')
            terms.append(term);weights.append(term['amplitude_coefficient'])
        info=dict(id='fc'+str(number).zfill(4),states=terms,
                  coefficient='*'.join('('+v+')' for v in weights) or '1',
                  convention='ket coefficients; outgoing bras conjugated; applied once in X-amplitude')
        result.append(dict(plan=branch,**info))
    return result


def effective_plan(plan, network):
    """Use the upstream resolved component without repeating flavor expansion."""
    metadata=network.get('metadata',{})
    if not metadata.get('flavor_component') and not metadata.get('pqcd_reduction',{}).get('role_bindings'):return plan
    result=dict(plan,kinematics=deepcopy(metadata['external_kinematics']))
    if metadata.get('pqcd_role_process'):
        result['task']=deepcopy(plan['task'])
        result['task']['description']['process']=deepcopy(metadata['pqcd_role_process'])
    return result


def resolve_interaction(plan):
    from interaction_library import resolve
    if not has_components(plan):return resolve(plan['interaction'],plan['kinematics']['states'])
    resolved=[];sources={}
    for branch in expand(plan):
        value=resolve(branch['plan']['interaction'],branch['plan']['kinematics']['states'])
        resolved.append(dict(id=branch['id'],resolved=value))
        sources.update(value['sources'])
    return dict(schema='pqcd.resolved_interaction_components.v1',components=resolved,sources=sources)
