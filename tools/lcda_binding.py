"""Bind indexed CQ fields to external partons, before inserting any DA.

The library chart is retained: C acts at fixed fields, while solving the
fraction equations maps that chart to the plan's independent momenta. No DA
parity, hadron name, complex conjugation or fitted coefficient enters here.
"""
import ast
from copy import deepcopy
from fractions import Fraction
from itertools import permutations


def _add(a, b, scale=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + scale*v
        if out[k] == 0: del out[k]
    return out


def affine(text):
    def read(n):
        if isinstance(n, ast.Constant) and type(n.value) is int:
            return {None: Fraction(n.value)} if n.value else {}
        if isinstance(n, ast.Name): return {n.id: Fraction(1)}
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.UAdd, ast.USub)):
            return {k: v*(-1 if isinstance(n.op, ast.USub) else 1) for k,v in read(n.operand).items()}
        if isinstance(n, ast.BinOp):
            a,b=read(n.left),read(n.right)
            if isinstance(n.op, ast.Add): return _add(a,b)
            if isinstance(n.op, ast.Sub): return _add(a,b,-1)
            if isinstance(n.op, ast.Mult) and (set(a)<={None} or set(b)<={None}):
                if set(b)<={None}:a,b=b,a
                return {k:a.get(None,0)*v for k,v in b.items() if a.get(None,0)*v}
            if isinstance(n.op, ast.Div) and set(b)=={None}:
                return {k:v/b[None] for k,v in a.items()}
        raise ValueError('LCDA fractions require affine expressions: '+str(text))
    return read(ast.parse(str(text),mode='eval').body)


def affine_text(value):
    pieces=[]
    for k,v in sorted(value.items(),key=lambda item: (item[0] is not None,str(item[0]))):
        if not v:continue
        magnitude=abs(v)
        term=str(magnitude) if k is None else k if magnitude==1 else '('+str(magnitude)+')*'+k
        pieces.append(('-' if v<0 else '+' if pieces else '')+term)
    return ''.join(pieces) or '0'


def _solve(variables, equations):
    """Exact small linear solve; right-hand sides are affine plan coordinates."""
    rows=[]
    for left,right in equations:
        a=affine(left)
        if set(a)-set(variables)-{None}:raise ValueError('Undeclared CQ fraction variable')
        rows.append(([a.get(v,Fraction(0)) for v in variables],_add(affine(right),{None:a.get(None,0)},-1)))
    pivot=0;answer={}
    for j,var in enumerate(variables):
        index=next((i for i in range(pivot,len(rows)) if rows[i][0][j]),None)
        if index is None:raise ValueError('Underdetermined CQ fraction binding: '+var)
        rows[pivot],rows[index]=rows[index],rows[pivot]
        a,b=rows[pivot];q=a[j];a[:]=[x/q for x in a];b={k:v/q for k,v in b.items()};rows[pivot]=(a,b)
        for i,(c,d) in enumerate(rows):
            if i==pivot:continue
            q=c[j];rows[i]=([x-q*y for x,y in zip(c,a)],_add(d,b,-q))
        answer[var]=pivot;pivot+=1
    if any(not any(a) and b for a,b in rows):raise ValueError('Inconsistent CQ/plan fraction constraints')
    return {v:affine_text(rows[i][1]) for v,i in answer.items()}


def _particle(p):return p.get('particle',p.get('constituent'))
def _flavor(p):return _particle(p).removeprefix('anti_')
def _antiquark(p):return _particle(p).startswith('anti_')


def validate_physical_state(record, parts):
    """Explicit charge states cannot silently bind to their C partner."""
    convention = record.get('field_convention', {})
    if convention.get('selection_status') == 'legacy_generic':
        raise ValueError('Select an explicit kaon charge-state LCDA, not ' + record['name'])
    allowed = convention.get('allowed_constituents')
    if allowed and sorted(_particle(p) for p in parts) not in [sorted(row) for row in allowed]:
        raise ValueError('LCDA S-wave flavor mismatch: ' + record['name'])
    physical = convention.get('physical_state')
    if physical and sorted(_particle(p) for p in parts) != sorted(physical['constituents']):
        raise ValueError('LCDA physical charge/flavor mismatch: ' + record['name'])


def match_fields(record, parts, role):
    """Resolve indexed field slots and charge conjugation before choosing a chart."""
    validate_physical_state(record, parts)
    fields=record.get('field_convention',{}).get('fields')
    if not fields:raise ValueError('LCDA has no indexed field definition: '+record['name'])
    if len(parts)!=len(fields):raise ValueError('LCDA field/parton rank differs: '+record['name'])
    if record['state']!=role:raise ValueError('LCDA bra/ket role differs: '+record['name'])
    # Fixed physical flavors constrain matching. Repeated generic flavors are
    # assigned consistently, in declared parton order when indistinguishable.
    fixed={'u','d','s','c','b','t'}
    choices=[]
    for conjugated in (False,True):
        for perm in permutations(parts):
            flavors={};valid=True
            for f,p in zip(fields,perm):
                anti=(f['external_parton']=='antiquark') != conjugated
                name=f['flavor'];flavor=_flavor(p)
                if anti!=_antiquark(p) or (name in fixed and name!=flavor) or (name in flavors and flavors[name]!=flavor):
                    valid=False;break
                flavors[name]=flavor
            if valid:choices.append((conjugated,perm,flavors))
        if choices:break  # The declared record is primary; C is needed only if it cannot match.
    if not choices:raise ValueError('No field/flavor binding for LCDA '+record['name'])
    conjugated,matched,flavors=choices[0]
    return fields,conjugated,matched,flavors


def bind(record, parts, measure):
    role='initial' if measure['state']=='initial' else 'final'
    fields,conjugated,matched,flavors=match_fields(record,parts,role)
    # Unresolved generic slots retain the YAML order, rather than inventing a
    # flavor symmetry or modifying the CQ's indexed baryon definition.
    charts=measure.get('independents',[measure])
    fractions={c['independent_parton']:c['fraction'] for c in charts}
    fractions[measure['dependent_parton']]='1-'+ '-'.join(c['fraction'] for c in charts)
    transverse={c['independent_parton']:c['transverse_components'] for c in charts}
    transverse[measure['dependent_parton']]=['-('+'+'.join(c['transverse_components'][i] for c in charts)+')' for i in range(2)]
    ff=record['momentum_fractions'];by_slot={f['field_slot']:f for f in ff['field_fractions']}
    substitution=_solve(ff['variables'],[(by_slot[f['slot']]['expression'],fractions[p['momentum']]) for f,p in zip(fields,matched)])
    owners=[]
    for variable in ff['variables']:
        owners.append(next((p for f,p in zip(fields,matched) if affine(by_slot[f['slot']]['expression'])=={variable:Fraction(1)}),None))
    if any(p is None for p in owners):raise ValueError('CQ needs an explicit independent field owner for each transverse coordinate')
    phase=record['charge_conjugation']['state_phase'].get('value')
    if conjugated and phase is None:
        info=record['charge_conjugation']['state_phase']
        phase=info.get('neutral_eigenvalue') if len({_flavor(p) for p in matched})==1 else info.get('charged_pair_phase')
    if conjugated and phase is None:raise ValueError('Missing charge-conjugate external state phase: '+record['name'])
    slots=[dict(slot=f['slot'],spinor_index=f['spinor_index'],field=('bar_q' if f['field']=='q' else 'q') if conjugated else f['field'],
        original_field=f['field'],parton=p.get('id',p['momentum']),constituent=_particle(p),momentum=p['momentum'],
        fraction=fractions[p['momentum']]) for f,p in zip(fields,matched)]
    return dict(schema='pqcd.bound_lcda_fields.v1',charge_conjugated=conjugated,
        field_slots=slots,flavor_bindings=flavors,fraction_substitution=substitution,
        fraction_variables=ff['variables'],transverse_arguments=[x for p in owners for x in transverse[p['momentum']]],
        momentum_arguments=[substitution[v] for v in ff['variables']]+[x for p in owners for x in transverse[p['momentum']]],
        state_phase=(phase if role=='final' else '1/('+str(phase)+')') if conjugated else '1',
        complex_conjugate_scalars=False,field_permutation=record['charge_conjugation']['field_permutation'],
        convention='fixed CQ field slots; solve fraction ownership once; no DA reflection parity or daughter exchange')


def matrix(tree, record, binding):
    """Open CQ matrix -> q-row/bar-q-column graph matrix, term by term."""
    op=lambda name,*args:dict(op=name,args=list(args))
    value=deepcopy(tree);element=record['matrix_element']
    slots={s['spinor_index']:s for s in binding['field_slots']}
    row,column=element['row_index'],element['column_index']
    if binding['charge_conjugated']:
        maps={f['slot']:f['inverse_spinor_matrix'] for f in record['charge_conjugation']['field_maps']}
        def S(index):
            expression=maps[slots[index]['slot']]
            C=op('ChargeConjugationMatrix')
            if expression=='C_inverse':return op('Times',-1,C)
            if expression=='-C.T':return op('Times',-1,op('Transpose',C))
            raise ValueError('Unknown inverse field C matrix: '+expression)
        value=op('Times',S(row),value,op('Transpose',S(column)))
        from symbolic.lcda_cq import compile_expression
        value=op('Times',compile_expression(binding['state_phase']),value)
    if slots[row]['field']=='bar_q':value=op('Transpose',value)
    return value


def definitions(record, binding):
    return {k:deepcopy(record[k]) for k in ('matrix_element','field_convention','momentum_fractions','charge_conjugation','reference_vectors') if k in record} | {'field_binding':deepcopy(binding)}
