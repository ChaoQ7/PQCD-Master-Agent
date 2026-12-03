"""Program-owned calculation conventions, independent of hadron species.

The public plan carries physical inputs. This pass supplies fixed coordinates,
the parent rest frame, compatibility labels and the complete output policy.
It also supplies the hard-kernel defaults and derives the connected graph order.
"""
from copy import deepcopy
import hashlib
from pathlib import Path
import re

import sympy as sp

from .convolution_coordinates import scalar, light_cone_components

ROOT=Path(__file__).resolve().parents[1]
COORDINATES='light_cone'
COMPONENT_ORDER=('plus','minus','x','y')
FIXED_KINEMATICS_FIELDS=('coordinates','component_order')
INITIAL_MOMENTUM = 'p_initial'
MESON_CHART = ('x1', 'k1x', 'k1y')


def source_hashes():
    from .common import LCDA_LIBRARY
    paths=[Path(__file__),ROOT/'tools/physical_parameters.py',ROOT/'tools/lcda_binding.py',ROOT/'resources/planning/parameter_roles.json',
           *[ROOT/name for name in ('diagram_engine.py','topology_vertices.py','interaction_library.py',
                                   'operator_vertices.py','tools/flavor_components.py',
                                   'tools/convolution_measure.py','tools/hard_approximations.py','tools/pair_angle.py')],
           *sorted(LCDA_LIBRARY.glob('NLCDA_*.cq')),
           *[LCDA_LIBRARY/name for name in ('LCDA.cq','LCDA_2M_P.cq','LCDA_2M_S.cq')]]
    return {str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p):
            hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def catalog():
    return {'tool':'calculation_reduction','coordinates':COORDINATES,'component_order':list(COMPONENT_ORDER),
            'initial_frame':'rest','initial_momentum':['M/Sqrt(2)','M/Sqrt(2)',0,0],
            'two_body_decay':'generate both final-state charts from task.process.finals and external masses when neither chart is supplied',
            'mass_source':'selected external-hadron mass role or explicit host mass override',
            'fixed_fields':['task.name','task.task_mode','task.matrix_element','output.items',
                            'kinematics.coordinates','kinematics.component_order'],
            'derived_vectors':['form-factor transfer q','LCDA lightlike reference pair',
                               'longitudinal polarization at nonzero recoil','second daughter from pair total and first daughter'],
            'independent_vectors':'only physical polarization/daughter information not determined by the existing inputs',
            'hard_scattering_order':'derive gs_power from loops, resolved operator ports and connected graphs',
            'hard_kernel_defaults':'set convolution transverse momenta to zero in the numerator; set m_u, m_d, m_s to zero and replace the initial b mass by the parent mass in both parts of the hard kernel',
            'parton_policy':'generate the initial chart for one heavy valence quark and one or two light spectators; preserve explicit charts'}


def _text(value):
    return str(sp.simplify(value)).replace('sqrt(', 'Sqrt(').replace('exp(', 'Exp(')


def public_kinematics(kinematics):
    """Export an old/internal plan in the single public coordinate convention."""
    value=deepcopy(kinematics)
    coordinates=value.pop('coordinates',COORDINATES);order=value.pop('component_order',None)
    for state in value.get('states',[]):
        for part in state.get('partons',[]):
            if 'components' in part:
                part['components']=[_text(x) for x in light_cone_components(part['components'],coordinates,order)]
    for vector in value.get('vectors',[]):
        local=vector.pop('coordinates',coordinates);local_order=vector.pop('component_order',order if local==coordinates else None)
        if 'components' in vector:
            vector['components']=[_text(x) for x in light_cone_components(vector['components'],local,local_order)]
    if not value.get('vectors'):value.pop('vectors',None)
    return value


def validate_public(plan):
    kinematics=plan.get('kinematics',{})
    extra=set(kinematics)&set(FIXED_KINEMATICS_FIELDS)
    if extra:raise ValueError('calculation_reduction owns fixed kinematics fields: '+', '.join(sorted(extra)))
    if 'vectors' in kinematics and not kinematics['vectors']:
        raise ValueError('Omit empty vectors; calculation_reduction supplies derived vectors')
    for vector in kinematics.get('vectors',[]):
        extra=set(vector)&set(FIXED_KINEMATICS_FIELDS)
        if extra:raise ValueError('calculation_reduction owns vector coordinate fields: '+', '.join(sorted(extra)))
        if 'expression' in vector:
            raise ValueError('calculation_reduction supplies vector expressions; public vectors only contain independent physical components')


def initialize(plan,process,kind):
    """Called after identity validation, before library lookup."""
    label='_'.join([kind,process['initial']['name'],*(p['name'] for p in process['finals'])])
    label=re.sub(r'[^A-Za-z0-9_]+','_',label.replace('+','_plus').replace('-','_minus'))
    description={'initial':process['initial']['name'],
                 'finals':[{'id':p['id'],'name':p['name']} for p in process['finals']]}
    plan['task']={'name':label,'description':{'process':description,'observable':kind},'task_mode':'standard'}
    kinematics=plan.setdefault('kinematics',{})
    kinematics.update(coordinates=COORDINATES,component_order=list(COMPONENT_ORDER))
    kinematics.setdefault('states',[])
    kinematics.setdefault('vectors',[])
    plan.setdefault('output',{})['items']=['amplitude']+(['coefficients'] if kind=='form_factor' else [])+['convolution_formula','numerical_result']


def reduce_auxiliary_vectors(plan,kind,library=None,*,reject_redundant=False):
    """Derive only vectors fixed by existing momenta and selected projectors.

    A transverse polarization and one ordered daughter remain independent
    physical inputs. No angle, helicity or daughter mass is chosen here.
    """
    from .planning_kinematics import _vectors,_names,_dot,numeric_symbols
    from .planning_validation import selected_library
    from .lcda_context import selected_term_groups
    library=selected_library(plan,library)
    records={r['name']:r for r in library.get('projectors',library.get('selected_projectors',[]))}
    values,incomplete=_vectors(plan);bindings=numeric_symbols(plan,library)[0]
    kin=plan['kinematics'];declared={v['id']:v for v in kin.setdefault('vectors',[])}
    if len(declared)!=len(kin['vectors']):raise ValueError('Duplicate auxiliary vector ID')
    names=_names(plan);generated=[];missing=[]
    def evaluated(x):
        for _ in range(len(bindings)+1):
            y=sp.simplify(x.subs(bindings,simultaneous=True))
            if y==x:break
            x=y
        return x
    def zero(x):
        y=evaluated(x)
        return y==0 or (not y.free_symbols and y.is_real is True and abs(float(y))<1e-10)
    def positive(x):
        y=evaluated(x)
        return y.is_positive is True or (not y.free_symbols and y.is_real is True and float(y)>1e-10)
    def add(name,value,source,expression=None):
        value=sp.ImmutableMatrix(value).applyfunc(sp.simplify)
        if name in values:
            if name not in declared:raise ValueError('Generated auxiliary vector collides with state/parton momentum: '+name)
            if any(not zero(a-b) for a,b in zip(values[name],value)):
                raise ValueError('Auxiliary vector conflicts with its program-derived definition: '+name)
            if reject_redundant:raise ValueError('calculation_reduction generates '+name+'; omit this redundant vector from the public plan')
        else:
            row={'id':name,'expression':expression} if expression else {'id':name,'components':[_text(x) for x in value]}
            kin['vectors'].append(row);declared[name]=row;values[name]=value
        generated.append({'id':name,'source':source,'components':[_text(x) for x in value]})
    def alias(state,role):
        aliases=state.setdefault('lcda_symbols',{})
        name=aliases.get(role)
        if name is None:
            name=role if role in declared else role+'_'+state['state']
            aliases[role]=name
        return name
    states=kin['states'];initial=next(s for s in states if s['state']=='initial')
    final=[s for s in states if s['state']!='initial']
    if kind=='form_factor' and len(final)==1:
        name='q' if 'q' not in values or 'q' in declared else 'q_transfer'
        add(name,values[initial['momentum']]-values[final[0]['momentum']],
            'initial minus final total momentum',initial['momentum']+'-'+final[0]['momentum'])
    for state in states:
        sid=state['state'];record=records.get(names[sid],{})
        if not record:continue
        groups=selected_term_groups(record,plan['calculation']['twists'],state=sid)
        terms=' '.join(str(record[g]) for g in groups)+' '+str(record.get('definitions',{}))
        P=values[state['momentum']]
        E=(P[0]+P[1])/sp.sqrt(2);spatial=sp.Matrix([P[2],P[3],(P[0]-P[1])/sp.sqrt(2)])
        r2=sp.simplify(spatial.dot(spatial));r=sp.sqrt(r2)
        ready=not any(p['momentum'] in incomplete for p in state['partons'])
        needs_pair=bool(record.get('reference_vectors')) and bool(re.search(r'\b[nv]\b',terms))
        # Some vector projectors use the same n/v convention without metadata.
        needs_pair=needs_pair or ('vector meson' in record.get('type','') and bool(re.search(r'\b[nv]\b',terms)))
        if needs_pair:
            if ready and positive(r2):
                direction=spatial/r
                # Resolve the sign of a known longitudinal ray from the actual
                # point, without introducing sqrt(M**2)/M into a fixed axis.
                if zero(spatial[0]) and zero(spatial[1]):
                    if positive(spatial[2]):direction=sp.Matrix([0,0,1])
                    elif positive(-spatial[2]):direction=sp.Matrix([0,0,-1])
                n=[(1+direction[2])/2,(1-direction[2])/2,direction[0]/sp.sqrt(2),direction[1]/sp.sqrt(2)]
                v=[(1-direction[2])/2,(1+direction[2])/2,-direction[0]/sp.sqrt(2),-direction[1]/sp.sqrt(2)]
                for role,ray in [('n',n),('v',v)]:add(alias(state,role),ray,'null dual pair along actual '+sid+' flight direction')
            else:missing.append({'state':sid,'roles':['n','v'],'reason':'nonzero flight direction is not determined by the supplied momenta'})
        longitudinal=[role for role in ('eps_l','eps_l_star') if re.search(r'\b'+role+r'\b',terms)]
        if longitudinal:
            m2=sp.simplify(_dot(P,P));m=sp.sqrt(m2)
            if ready and positive(r2) and positive(m2):
                xyz=E*spatial/(m*r);t=r/m
                vector=[(t+xyz[2])/sp.sqrt(2),(t-xyz[2])/sp.sqrt(2),xyz[0],xyz[1]]
                for role in longitudinal:add(alias(state,role),vector,'longitudinal unit polarization from actual timelike '+sid+' momentum')
            else:missing.append({'state':sid,'roles':longitudinal,'reason':'longitudinal polarization needs a timelike momentum and nonzero flight direction'})
        for role in ('eps_t','eps_t_star'):
            if re.search(r'\b'+role+r'\b',terms):
                name=alias(state,role)
                if name not in values:missing.append({'state':sid,'roles':[role],'reason':'transverse physical polarization is independent of total momentum'})
        daughters=(record.get('momentum_fractions',{}).get('daughter_order') or {}).get('slots',[])
        if len(daughters)==2:
            roles=[row['momentum'] for row in daughters];ids=[alias(state,role) for role in roles]
            present=[name in values for name in ids]
            if sum(present)==1:
                known=ids[present.index(True)];other=ids[present.index(False)]
                add(other,P-values[known],'ordered daughter conservation for '+sid,state['momentum']+'-'+known)
            elif all(present):
                if any(not zero(a+b-c) for a,b,c in zip(values[ids[0]],values[ids[1]],P)):
                    raise ValueError('Ordered daughter momenta do not sum to their pair: '+sid)
                add(ids[1],P-values[ids[0]],'ordered daughter conservation for '+sid,state['momentum']+'-'+ids[0])
            else:missing.append({'state':sid,'roles':roles,'reason':'pair total alone does not fix internal daughter motion; provide one ordered daughter or its physical kinematics'})
    return {'generated':generated,'missing_physical_inputs':missing,
            'status':'requires_physical_inputs' if missing else 'derived'}


def independent_vector_input(plan,kind):
    """Export only irreducible vector inputs from a legacy/internal plan."""
    probe=deepcopy(plan)
    probe['kinematics']=public_kinematics(probe['kinematics'])
    probe['kinematics'].update(coordinates=COORDINATES,component_order=list(COMPONENT_ORDER))
    report=reduce_auxiliary_vectors(probe,kind)
    derived={row['id'] for row in report['generated']}
    from .planning_kinematics import _vectors
    values,_=_vectors(probe)
    vectors=[]
    for row in probe['kinematics']['vectors']:
        if row['id'] not in derived:
            vectors.append({'id':row['id'],'components':[_text(x) for x in values[row['id']]]})
    return vectors


def finalize(plan,kind):
    """The interaction is selected elsewhere; its fixed normalization is here."""
    process=plan['task']['description']['process']
    definition='<'+ ' '.join(p['name'] for p in process['finals'])+'|X|'+process['initial']+'>'
    policy,factor=('unit','1') if kind=='form_factor' else ('library','-I')
    plan['task']['matrix_element']={'definition':definition,'coefficient_policy':policy,'insertion_factor':factor}


def validate_loop_order(calculation):
    loops = calculation.get('loops')
    if type(loops) is not int or loops < 0:
        raise ValueError('calculation.loops must be a nonnegative integer')
    if loops != 0:
        raise ValueError(f'当前图生成器只支持树级（loops: 0），无法计算 loops: {loops}。')


def reduce_hard_scattering_order(plan):
    """Find the first coupling order admitting a connected graph."""
    import yaml
    from diagram_engine import enumerate_plan, qed_vertex_count
    from interaction_library import diagram_definitions
    from .flavor_components import resolve_interaction

    calculation = plan['calculation']
    loops = calculation['loops']
    resolved = resolve_interaction(plan)
    parts = [part for state in plan['kinematics']['states'] for part in state['partons']]
    photons = sum(part['constituent'] == 'photon' for part in parts)
    candidates = set()
    for operator in diagram_definitions(resolved):
        qed = qed_vertex_count(photons, operator)
        # Sum(degree-2)=2*loops-2 for connected graphs. Each QCD vertex
        # supplies degree-2 powers of gs, while each qqγ supplies one e.
        strong = len(parts) - len(operator['ports']) + 2*loops - qed
        if strong >= 0 and qed >= 0:
            candidates.add(strong + operator.get('gs_power', 0))

    tested = []
    for power in sorted(candidates):
        probe = dict(plan, calculation=dict(calculation, gs_power=power))
        graphs = enumerate_plan(yaml.safe_dump(probe), resolved, allow_empty=True)['graphs']
        tested.append({'gs_power':power,'connected_graphs':len(graphs)})
        if graphs:
            if 'gs_power' in calculation:
                previous = calculation['gs_power']
                if type(previous) is not int or previous != power:
                    raise ValueError(f'旧计划中的 calculation.gs_power={previous!r} 与程序推导的 {power} 不一致，请删除该字段。')
            calculation['gs_power'] = power
            return {'loops':loops,'gs_power':power,'candidates':sorted(candidates),'tested':tested,
                    'criterion':'connected partonic graphs; colour, Dirac and interference evaluated downstream'}
    raise ValueError('No connected tree graphs match the selected operators and external states at the derived gs orders: '
                     + str(sorted(candidates)))


def _propagator_mass_symbols(plan, flavors, library):
    """Keep ambiguously named CQ and external kinematic masses out of hard substitutions."""
    kin = plan['kinematics']
    parameters = {model['name']:model.get('parameters',{}) for model in library['numerical_models']}
    protected = set()
    for state in kin['states']:
        aliases = state.get('lcda_symbols',{})
        protected.update(aliases.get(name,name) for name in parameters.get(state.get('lcda'),{}))
        for part in state['partons']:
            for component in part.get('components',[]):
                protected.update(re.findall(r'\b[A-Za-z_]\w*\b',str(component)))
    for vector in kin.get('vectors',[]):
        for expression in vector.get('components',[vector.get('expression','')]):
            protected.update(re.findall(r'\b[A-Za-z_]\w*\b',str(expression)))

    occupied = protected | plan['output'].get('numeric_parameters',{}).get('symbols',{}).keys()
    symbols = {}
    for flavor in flavors:
        mass = 'm_'+flavor
        if mass in protected:
            symbol = mass+'_propagator'
            while symbol in occupied:
                symbol += '_'
            symbols[flavor] = symbol
    return symbols


def reduce_hard_kernel(plan, initial, library):
    """Populate hard-only substitutions from the actual convolution chart."""
    from .convolution_measure import from_plan
    from .flavor_components import expand, has_components
    from .hard_approximations import parse

    branches = expand(plan) if has_components(plan) else [{'plan':plan}]
    transverse = dict.fromkeys((v['symbol'] for branch in branches
                               for v in from_plan(branch['plan'])['variables']
                               if v['dimension'] == 1), '0')
    initial_states = [state for branch in branches for state in branch['plan']['kinematics']['states']
                      if state['state'] == 'initial']
    quark_masses = dict.fromkeys(('u','d','s'),'0')
    if all(any(part['constituent'] in ('b','anti_b') for part in state['partons']) for state in initial_states):
        quark_masses['b'] = initial['mass_expression']
    masses = {'m_'+flavor:value for flavor,value in quark_masses.items()}
    declared = parse(plan)
    defaults = {'numerator':{**transverse,**masses}, 'denominator':masses}
    added = []
    for scope, values in defaults.items():
        explicit = {key for rule in declared[scope] for key in rule}
        if scope == 'numerator':
            for rule in declared[scope]:
                if any(key in transverse and sp.simplify(scalar(value)) != 0 for key, value in rule.items()):
                    raise ValueError('The hard numerator uses collinear transverse momenta; numerator transverse substitutions must be zero.')
        missing = [f'{key}={value}' for key, value in values.items() if key not in explicit]
        if missing:
            added.append(scope+': '+','.join(missing))
    calculation = plan['calculation']
    calculation.setdefault('approximations', []).extend(added)
    symbols = _propagator_mass_symbols(plan,quark_masses,library)
    if symbols:
        calculation['propagator_mass_symbols'] = symbols
    return {'defaults':defaults,'added_rules':added,'effective_rules':parse(plan)}


def select_lcda(particle, requested=None):
    """Resolve the catalog's physical name to an actual projector record ID."""
    models = particle.get('lcda_candidates', [])
    if requested is not None:
        if requested not in models:
            raise ValueError('LCDA does not belong to standard particle '+particle['name'])
        return requested
    if len(models) == 1:
        return models[0]
    if models:
        raise ValueError('Select a projector for '+particle['name']+' from '+repr(models))
    if particle['kind'] == 'hadron':
        raise ValueError('No LCDA binding registered for '+particle['name'])
    return None


def initial_slots(particle, projector):
    """Return the supported initial valence slots in their CQ order."""
    flavors = particle.get('constituents', [])
    heavy = [f for f in flavors if f.removeprefix('anti_') in {'b', 'c'}]
    light = [f for f in flavors if f.removeprefix('anti_') in {'u', 'd', 's'}]
    fractions = projector.get('momentum_fractions', {})
    fields = projector.get('field_convention', {}).get('fields', [])
    fraction_by_slot = {row['field_slot']: row['expression'] for row in fractions.get('field_fractions', [])}
    cq_fractions = [fraction_by_slot.get(field['slot']) for field in fields]
    meson = len(flavors) == 2 and len(light) == 1 and cq_fractions == ['x', '1 - x']
    baryon = len(flavors) == 3 and len(light) == 2 and cq_fractions == ['x2', 'x3', '1 - x2 - x3']
    if len(heavy) != 1 or projector.get('state') != 'initial' or not (meson or baryon):
        raise ValueError('Provide explicit initial partons for '+particle['name']+
                         ': no matching single-heavy light-spectator LCDA rule')
    return light + heavy


def initial_parton_chart(flavors, momentum_scale, axis):
    """Generate the independent spectator coordinates and conserve total momentum."""
    mass = scalar(momentum_scale)
    total = [mass / sp.sqrt(2), mass / sp.sqrt(2), 0, 0]
    entries = [MESON_CHART] if len(flavors) == 2 else [
        ('x_initial_2', 'k_initial_2x', 'k_initial_2y'),
        ('x_initial_3', 'k_initial_3x', 'k_initial_3y'),
    ]
    parts, chart, spectators = [], [], []
    for index, (flavor, (fraction, kx, ky)) in enumerate(zip(flavors[:-1], entries), 1):
        momentum = 'k_initial_s'+str(index)
        vector = [0, 0, sp.Symbol(kx), sp.Symbol(ky)]
        vector[axis] = sp.Symbol(fraction) * total[axis]
        spectators.append(vector)
        parts.append(dict(constituent=flavor, momentum=momentum, components=[_text(x) for x in vector]))
        chart.append(dict(independent_parton=momentum, fraction=fraction, transverse_components=[kx, ky]))
    dependent = [value - sum(vector[i] for vector in spectators) for i, value in enumerate(total)]
    parts.append(dict(constituent=flavors[-1], momentum='k_initial_heavy', components=[_text(x) for x in dependent]))
    if len(parts) == 2:
        # The two-field binder matches by flavor. Preserve the particle
        # catalog's heavy-first order for the standard initial mesons.
        parts.reverse()
    return parts, {'independents': chart}


def initial_spectator_axis(plan, bindings, slots):
    """Use the opposite ray for a two-hadron transfer, otherwise plus."""
    from .planning_kinematics import _substitute
    final = [state for state in plan['kinematics']['states'] if state['state'] != 'initial']
    if len(slots) != 2 or len(final) != 1:
        return 0
    parts = final[0]['partons']
    if any('components' not in part for part in parts):
        return 0
    plus, minus, x, y = [sp.simplify(sum(scalar(part['components'][i]) for part in parts)) for i in range(4)]
    if x == y == 0 and _substitute(plus-minus, bindings).is_positive is True:
        return 1
    return 0


def _final_chart(state, projector, total, index, *, longitudinal_axis=None):
    """Derive the outgoing collinear chart in the selected CQ slot order."""
    from .lcda_binding import affine, match_fields

    parts = state['partons']
    if len(parts) == 1 and parts[0]['constituent'] == 'photon':
        parts[0]['components'] = [_text(value) for value in total]
        return
    sid = state['state']
    if not projector:
        raise ValueError('Automatic final momenta require a supported LCDA or photon for '+sid)
    fractions = projector.get('momentum_fractions', {})
    expressions = {row['field_slot']:affine(row['expression']) for row in fractions.get('field_fractions', [])}
    rows = state.get('flavor_components')
    branches = [[part['constituent'] for part in parts]] if rows is None else [row[1:] for row in rows]
    orders = []
    for flavors in branches:
        branch = [dict(part, constituent=flavor) for part, flavor in zip(parts,flavors)]
        fields = projector.get('field_convention',{}).get('fields',[])
        if len(parts) == 3 and any(field['flavor']=='Q' for field in fields):
            heavy = [part for part in branch if part['constituent'].removeprefix('anti_') in {'b','c'}]
            if len(heavy) != 1 or fields[-1]['flavor'] != 'Q':
                raise ValueError('Provide an explicit baryon chart for '+sid+': heavy CQ slot is ambiguous')
            branch = [part for part in branch if part != heavy[0]] + heavy
        fields, conjugate, matched, _ = match_fields(projector,branch,'final')
        slots = [expressions.get(field['slot']) for field in fields]
        if len(parts) == 2 and len(fractions.get('variables', [])) == 1:
            variable = fractions['variables'][0]
            owners = [part for part, expr in zip(matched,slots) if expr == {variable:1}]
        elif (len(parts) == 3 and not conjugate and 'baryon' in projector['type']
              and all(expr and len(expr) == 1 and None not in expr and list(expr.values()) == [1]
                      for expr in slots[:2])):
            owners = list(matched[:2])
        else:
            owners = []
        if len(owners) != len(parts)-1:
            raise ValueError('Provide explicit final partons for '+sid+': no supported CQ fraction chart')
        orders.append([part['momentum'] for part in owners] +
                      [part['momentum'] for part in matched if part not in owners])
    if any(order != orders[0] for order in orders[1:]):
        raise ValueError('Flavor components require different CQ fraction owners for '+sid)
    by_momentum = {part['momentum']:part for part in parts}
    chart = []
    previous = sp.zeros(4,1)
    for rank, name in enumerate(orders[0][:-1],1):
        tag = str(index) if len(parts) == 2 else f'_{sid}_{rank}'
        fraction, kx, ky = 'x'+tag, 'k'+tag+'x', 'k'+tag+'y'
        collinear = total if longitudinal_axis is None else sp.eye(4)[:,longitudinal_axis]*total[longitudinal_axis]
        vector = sp.Symbol(fraction)*collinear + sp.Matrix([0,0,sp.Symbol(kx),sp.Symbol(ky)])
        previous += vector
        by_momentum[name]['components'] = [_text(value) for value in vector]
        chart.append(dict(independent_parton=name, fraction=fraction, transverse_components=[kx,ky]))
    last = orders[0][-1]
    by_momentum[last]['components'] = [_text(value) for value in total-previous]
    state['convolution'] = {'independents':chart}
    if len(parts) == 3:
        # The downstream indexed baryon projector uses the saved parton order.
        state['partons'] = [by_momentum[name] for name in orders[0]]


def reduce_two_body_finals(plan,library,contract,initial):
    """Generate the back-to-back pair in the parent rest frame."""
    from .physical_parameters import expected_masses
    from .planning_kinematics import _dot,_real_number,_substitute,numeric_symbols

    if initial['status'] != 'verified':
        raise ValueError('Automatic two-body motion needs a verified initial rest-frame momentum')
    by_id = {state['state']:state for state in plan['kinematics']['states']}
    finals = [by_id[row['id']] for row in plan['task']['description']['process']['finals']]
    targets = expected_masses(plan,library,contract)['states']
    bindings = numeric_symbols(plan,library)[0]
    constraints = plan['kinematics']['constraints']['mass_squared']
    parameters = plan['output'].setdefault('numeric_parameters',{}).setdefault('symbols',{})
    masses, mass_values, sources = [], [], []
    for state in finals:
        sid = state['state']
        target = targets[sid]
        mass, source = target.get('value'), target.get('source')
        declared = [(key,_real_number(_substitute(scalar(constraints[key]),bindings)))
                    for key in (sid,state['momentum']) if key in constraints]
        if any(value is None or value < 0 for _,value in declared):
            raise ValueError('Automatic two-body motion needs a known nonnegative mass squared for '+sid)
        if declared and contract is None and source != 'elementary:photon':
            key, value = declared[0]
            mass, source = value**0.5, 'plan.kinematics.constraints.mass_squared.'+key
        if mass is None:
            raise ValueError('Automatic two-body motion needs a verified external mass for '+sid)
        if any(abs(value-mass**2)>1e-8*max(1,mass**2) for _,value in declared):
            raise ValueError('Final mass constraint disagrees with the confirmed external mass for '+sid)
        symbol = 'M_'+sid
        if mass:
            if symbol in parameters and scalar(parameters[symbol]) != scalar(mass):
                raise ValueError('Existing '+symbol+' disagrees with the selected external mass')
            parameters[symbol] = mass
        masses.append(sp.Symbol(symbol) if mass else sp.S.Zero)
        mass_values.append(mass)
        sources.append(source)
        if not declared:
            constraints[sid] = _text(masses[-1]**2)

    if initial['mass_GeV'] < sum(mass_values):
        raise ValueError('Two-body decay is below threshold: the sum of final masses exceeds the initial mass')
    M = scalar(initial['mass_expression'])
    m1, m2 = masses
    energy = (M**2 + m1**2 - m2**2)/(2*M)
    magnitude = (M**2-m1**2-m2**2)/(2*M) if 0 in masses else sp.sqrt(
        (M**2-(m1+m2)**2)*(M**2-(m1-m2)**2))/(2*M)
    first = sp.Matrix([(energy+magnitude)/sp.sqrt(2),(energy-magnitude)/sp.sqrt(2),0,0]).applyfunc(sp.simplify)
    parent = sp.Matrix([scalar(x) for x in initial['components']])
    totals = [first,(parent-first).applyfunc(sp.simplify)]
    projectors = {record['name']:record for record in library['projectors']}
    generated = []
    for index, (state,total,mass,mass_value,source) in enumerate(zip(finals,totals,masses,mass_values,sources),2):
        if sp.simplify(_dot(total,total)-mass**2) != 0:
            raise ValueError('Two-body on-shell check failed for '+state['state'])
        _final_chart(state,projectors.get(state.get('lcda')),total,index)
        generated.append(dict(state=state['state'], momentum=state['momentum'], mass_GeV=mass_value,
                              mass_source=source, components=[_text(x) for x in total]))
    return {'mode':'two_body_decay','frame':'first final on +z, second on -z',
            'states':generated,'conservation_residual':[_text(x) for x in parent-totals[0]-totals[1]]}


def reduce_initial_frame(plan,task_contract=None,library=None,*,automatic_slots=None):
    """Supply the same rest-frame total for a meson or a multi-parton baryon."""
    from .physical_parameters import expected_masses
    from .planning_kinematics import numeric_symbols
    from .planning_validation import selected_library
    library=selected_library(plan,library)
    state=next(s for s in plan['kinematics']['states'] if s['state']=='initial')
    mass_report=expected_masses(plan,library,task_contract)
    if 'initial' not in mass_report['states']:
        raise ValueError(mass_report['checks'][0]['detail'])
    mass=mass_report['states']['initial']
    if mass['status']!='verified' or mass.get('value') is None:
        raise ValueError('calculation_reduction needs a verified initial hadron mass: '+mass.get('detail',''))
    if mass['value']<=0:raise ValueError('A massless initial particle has no rest frame')
    bindings=numeric_symbols(plan,library)[0]
    def resolved(expression):
        for _ in range(len(bindings)+1):
            updated=sp.simplify(expression.subs(bindings,simultaneous=True))
            if updated==expression:return updated
            expression=updated
        return expression
    def matches_mass(expression):
        value=resolved(expression)
        return not value.free_symbols and value.is_real is True and abs(float(value)-mass['value'])<=1e-8*max(1,mass['value'])
    parts=state['partons'];vectors=[None if 'components' not in p else [scalar(x) for x in p['components']] for p in parts]
    complete=all(v is not None for v in vectors)
    total=[sp.simplify(sum(v[i] for v in vectors)) for i in range(4)] if complete else None
    candidates=[]
    alias=state.get('lcda_symbols',{}).get(mass.get('parameter'),mass.get('parameter'))
    if alias and (automatic_slots is None or alias != mass.get('parameter')):
        candidates.append(sp.Symbol(alias))
    constraints=plan['kinematics'].setdefault('constraints',{})
    declared=constraints.setdefault('mass_squared',{})
    for name in ('initial',state['momentum']):
        if name in declared:
            squared=scalar(declared[name])
            if squared.is_Pow and squared.exp==2:candidates.insert(0,squared.base)
    if total is not None:candidates.insert(0,sp.simplify((total[0]+total[1])/sp.sqrt(2)))
    mass_expression=next((x for x in candidates if matches_mass(x)),None)
    if mass_expression is None:
        symbols=plan.setdefault('output',{}).setdefault('numeric_parameters',{}).setdefault('symbols',{})
        used=set(symbols)|{str(x) for values in vectors if values is not None for v in values for x in v.free_symbols}
        name='M_initial';suffix=1
        if automatic_slots is not None:
            if name in symbols and not matches_mass(sp.Symbol(name)):
                raise ValueError('M_initial disagrees with the selected initial hadron mass')
        else:
            while name in used:name='M_initial_'+str(suffix);suffix+=1
        symbols[name]=mass['value'];mass_expression=sp.Symbol(name);bindings[mass_expression]=scalar(mass['value'])
    target=[mass_expression/sp.sqrt(2),mass_expression/sp.sqrt(2),sp.Integer(0),sp.Integer(0)]
    if automatic_slots is not None:
        axis = initial_spectator_axis(plan, bindings, automatic_slots)
        state['partons'], state['convolution'] = initial_parton_chart(automatic_slots, _text(mass_expression), axis)
        if mass.get('parameter') and mass_expression.is_Symbol:
            state.setdefault('lcda_symbols', {}).setdefault(mass['parameter'], str(mass_expression))
        parts = state['partons']
        vectors = [[scalar(x) for x in part['components']] for part in parts]
        total = [sp.simplify(sum(vector[i] for vector in vectors)) for i in range(4)]
        complete = True
    generated=[];missing=[i for i,v in enumerate(vectors) if v is None]
    if automatic_slots is not None:generated=[part['momentum'] for part in parts]
    if len(missing)==1:
        index=missing[0]
        vector=[sp.simplify(target[i]-sum(v[i] for v in vectors if v is not None)) for i in range(4)]
        parts[index]['components']=[_text(x) for x in vector];vectors[index]=vector
        generated.append(parts[index]['momentum']);complete=True
        total=[sp.simplify(sum(v[i] for v in vectors)) for i in range(4)]
    unresolved=[]
    for name in ('initial',state['momentum']):
        if name in declared:
            residual=resolved(scalar(declared[name])-mass_expression**2)
            if residual.free_symbols:unresolved.extend(map(str,residual.free_symbols))
            elif residual!=0 and (residual.is_real is not True or abs(float(residual))>1e-8):
                raise ValueError('Initial mass constraint disagrees with the fixed rest-frame mass: '+name)
    if 'initial' not in declared and state['momentum'] not in declared:declared['initial']=_text(mass_expression**2)
    residuals=[]
    if complete:
        residuals=[resolved(a-b) for a,b in zip(total,target)]
        unresolved.extend(str(s) for x in residuals for s in x.free_symbols)
        if any(x!=0 and not x.free_symbols and (x.is_real is not True or abs(float(x))>1e-8) for x in residuals):
            raise ValueError('Initial parton momenta violate the fixed rest frame; residuals: '+repr([_text(x) for x in residuals]))
    return {'schema':'pqcd.calculation-reduction.v1','policy':catalog(),'sources':source_hashes(),
            'initial':{'state':'initial','particle':plan['task']['description']['process']['initial'],
                       'momentum':state['momentum'],'mass_expression':_text(mass_expression),
                       'mass_GeV':mass['value'],'mass_source':mass['source'],
                       'components':[_text(x) for x in target],'generated_partons':generated,
                       **({'spectator_axis':COMPONENT_ORDER[axis],'convolution':state['convolution']} if automatic_slots is not None else {}),
                       'status':('requires_parameter_bindings' if unresolved else 'verified') if complete else 'requires_parton_components',
                       'residuals':[_text(x) for x in residuals],'unresolved_symbols':sorted(set(unresolved))},
            'scope':'program-derived calculation conventions and their source bindings'}
