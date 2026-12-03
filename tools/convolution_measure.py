"""External valence LCDA convolution, separate from hard-rule tensors.

The transverse normalization follows the existing downstream Fourier convention.
This constructs unevaluated integrals, not phase space or a numerical integrator.
"""
from copy import deepcopy


FOURIER = 'Phi(b)=int d2k exp(-i k.b) Phi(k); inverse d2b/(2pi)^2'


def independent_charts(s):
    if 'independents' in s:return s['independents']
    return [{k:s[k] for k in ('fraction','transverse_components','independent_parton')}]


def _record(states, *, source):
    variables = []; constraints=[]; per_state={}
    for s in states:
        charts=independent_charts(s); previous=[]
        per_state[s['state']]='(2*Pi)**'+str(2*len(charts))
        for c in charts:
            upper='1' + ''.join('-'+v for v in previous)
            variables.append(dict(symbol=c['fraction'], lower='0', upper=upper, dimension=0))
            previous.append(c['fraction'])
            variables.extend(dict(symbol=k,lower='-Infinity',upper='Infinity',dimension=1) for k in c['transverse_components'])
        if len(charts)>1:constraints.append(dict(kind='simplex',state=s['state'],fractions=previous,upper=1))
    names = [v['symbol'] for v in variables]
    if len(names) != len(set(names)):raise ValueError('External convolution variables must be independent')
    dimension=sum(v['dimension'] for v in variables)
    return dict(schema='pqcd.external_lcda_convolution.v1', states=states, variables=variables,
        constraints=constraints,source=source, density='1', two_pi_power=0, mass_dimension=dimension,
        fourier_convention=FOURIER,
        longitudinal_convention='dx measure; longitudinal Fourier/Jacobian factors belong to the reduced LCDA definition',
        equivalent_normalized_transverse=dict(two_pi_power=-dimension,
            projector_rescaling_per_state='(2*Pi)**2' if all(len(independent_charts(s))==1 for s in states) else per_state,
            integrand_rescaling='(2*Pi)**'+str(dimension)),
        integral_evaluated=False, global_momentum_delta_stripped=True,
        hadronic_phase_space_included=False, normalizations_in_integrand=True)


def from_plan(plan):
    """n-1 independent fractions/transverse pairs per valence state."""
    states=[];elementary=[]
    for kin in plan['kinematics']['states']:
        sid=kin['state'];parts=kin['partons'];n=len(parts)
        if n==1 and parts[0]['constituent']=='photon':
            elementary.append(dict(state=sid,momentum=kin['momentum'],parton_momentum=parts[0]['momentum'],
                kind='photon',incoming=sid=='initial',polarization='epsilon_'+sid))
            continue
        if n<2:raise ValueError('An LCDA convolution needs its ordered constituent slots')
        heavy=[p for p in parts if p['constituent'].removeprefix('anti_') in ('b','c')]
        dependent=heavy[0] if sid=='initial' and len(heavy)==1 else parts[-1]
        selected=[p for p in parts if p is not dependent]
        if n==2 and not(sid=='initial' and len(heavy)==1):selected=[parts[0]];dependent=parts[1]
        declared=any('components' in p for p in parts)
        explicit=kin.get('convolution',{}).get('independents')
        if explicit is not None:
            choices=', '.join(p['momentum']+' ('+str(p['constituent'])+')' for p in parts)
            hint=('State '+sid+': convolution.independents[].independent_parton must match this state\'s '
                  'partons[].momentum, not constituent/flavor or CQ field-slot names. Allowed momentum IDs: '+choices)
            if not isinstance(explicit,list) or len(explicit)!=n-1:
                raise ValueError('Convolution chart needs n-1 independent parton momenta. '+hint)
            if any(not isinstance(c,dict) or not {'independent_parton','fraction','transverse_components'}<=set(c) for c in explicit):
                raise ValueError('Each convolution chart requires independent_parton, fraction and transverse_components. '+hint)
            keys=[c['independent_parton'] for c in explicit]
            if any(not isinstance(k,str) for k in keys) or len(set(keys))!=n-1 or not set(keys)<={p['momentum'] for p in parts}:
                raise ValueError('Convolution chart partons differ from the external slots; received '+repr(keys)+'. '+hint)
            for chart in explicit:
                names=[chart['fraction'],*chart['transverse_components']] if isinstance(chart['transverse_components'],list) else []
                if len(names)!=3 or any(not isinstance(v,str) or not v.isidentifier() for v in names):
                    raise ValueError('Convolution fraction and two transverse_components must be scalar variable identifiers. '+hint)
            selected=[next(p for p in parts if p['momentum']==k) for k in keys]
            dependent=next(p for p in parts if p not in selected)
        if declared and not all('components' in p for p in parts):raise ValueError('Supply components for every parton in a declared state: '+sid)
        charts=[]
        for j,part in enumerate(selected,1):
            tag=sid+('_'+str(j) if n>2 else '')
            chart=explicit[j-1] if explicit is not None else _declared_chart(kin,part,plan['kinematics']) if declared else dict(fraction='x_'+tag,transverse_components=['kt_'+tag+'_x','kt_'+tag+'_y'])
            charts.append(dict(independent_parton=part['momentum'],independent_constituent=part['constituent'],
                               **{k:chart[k] for k in ('fraction','transverse_components')}))
        kinematics=dict(kind='declared_components',coordinates=plan['kinematics']['coordinates'],
            component_order=plan['kinematics'].get('component_order',
                ['plus','minus','x','y'] if plan['kinematics']['coordinates']=='light_cone' else ['t','x','y','z']),partons=deepcopy(parts)) if declared else dict(kind='null_projection',reference='eta_'+sid,
            transverse_basis=['et_'+sid+'_x','et_'+sid+'_y'],eliminated_component='k_j dot p = 0',
            prescription='p=P-P^2*eta/(2*P.dot(eta)); k_j=x_j*p+k_jx*e1+k_jy*e2; dependent=P-sum(k_j)')
        entry=dict(state=sid,projector=sid,momentum=kin['momentum'],dependent_parton=dependent['momentum'],
            matrix_arguments=[c['fraction'] for c in charts]+[k for c in charts for k in c['transverse_components']],
            kinematics=kinematics)
        if n==2:entry.update(charts[0])
        else:
            fractions={c['independent_parton']:c['fraction'] for c in charts}
            fractions[dependent['momentum']]='1-'+ '-'.join(c['fraction'] for c in charts)
            entry.update(independents=charts,parton_fraction_arguments=fractions,
                longitudinal_domain='simplex: all fractions>=0; sum of independent fractions<=1',
                dependent_transverse_components=['-('+'+'.join(c['transverse_components'][i] for c in charts)+')' for i in range(2)])
        states.append(entry)
    result=_record(states,source='original plan and built-in valence light-front convention')
    from .convolution_coordinates import validate_declared
    variables=[v['symbol'] for v in result['variables']]
    for state in states:
        state['coordinate_check']=validate_declared(state,variables)
    if elementary:result['elementary_states']=elementary
    result['external_current_transfer']=any(name.endswith('_current') for name in plan['interaction']['names'])
    return result


def _declared_chart(kin, selected, coordinates):
    """Read a standard light-cone chart without guessing fraction names."""
    import ast
    if not all('components' in p for p in kin['partons']):
        raise ValueError('A declared convolution chart needs components for both partons')
    if len(selected['components']) != 4:
        raise ValueError('Expected four declared parton components')
    if coordinates.get('coordinates')!='light_cone':
        raise ValueError('Declare kinematics.states[].convolution.independents to bind fractions/transverse variables for Cartesian components')
    order = coordinates.get('component_order',['plus','minus','x','y'])
    c = dict(zip(order, selected['components']))
    candidates = {n.id for value in [c['plus'], c['minus']] for n in ast.walk(ast.parse(str(value), mode='eval'))
                  if isinstance(n, ast.Name) and (n.id.startswith('x') or n.id in ('y',))}
    if len(candidates) != 1 or not all(str(c[a]).isidentifier() for a in ('x', 'y')):
        raise ValueError('Cannot infer independent convolution variables for state '+kin['state']+
            ', selected momentum '+selected['momentum']+'; declare convolution.independents explicitly, using '
            'independent_parton: '+selected['momentum']+' (the partons[].momentum identifier), fraction: <variable>, '
            'transverse_components: [<kx>, <ky>]. A different independent parton may be selected by its own momentum ID.')
    return dict(fraction=candidates.pop(), transverse_components=[str(c['x']), str(c['y'])],
        kinematics=dict(kind='declared_components', coordinates='light_cone', component_order=order,
            partons=deepcopy(kin['partons'])))


def bind_point(measure, point, values):
    """Bind independent integration variables to Cartesian hard-network vectors.

    For an unspecified light-front chart the caller supplies P, a null reference
    eta and two orthonormal transverse basis vectors for each external state.
    Explicit YAML/current charts are evaluated as declared, without a new frame.
    """
    import numpy as np
    from .tensor_amplitude import arithmetic
    out = dict(values)
    for v in measure['variables']:
        name = v['symbol']
        if name not in point: raise ValueError('Missing convolution variable: '+name)
        value = float(point[name])
        if not np.isfinite(value): raise ValueError('Non-finite convolution variable: '+name)
        if v['dimension'] == 0 and not 0 <= value <= 1:
            raise ValueError('Momentum fraction outside [0,1]: '+name)
        out[name] = value
    for c in measure.get('constraints',[]):
        if c['kind']=='simplex' and sum(out[x] for x in c['fractions']) > c['upper']+1e-12:
            raise ValueError('Momentum fractions outside baryon simplex: '+c['state'])
    def dot(a, b): return a[0]*b[0]-np.dot(a[1:], b[1:])
    def put(name, vector):
        vector = np.asarray(vector, dtype=float)
        if vector.shape != (4,) or not np.all(np.isfinite(vector)):
            raise ValueError('Expected finite Cartesian four-vector: '+name)
        if name in out and not np.allclose(out[name], vector):
            raise ValueError('Convolution point disagrees with supplied momentum: '+name)
        out[name] = vector
    def components(v):
        c = [complex(arithmetic(str(x), out)) for x in v['components']]
        if any(abs(x.imag)>1e-12 for x in c): raise ValueError('External momentum components must be real')
        c = [x.real for x in c]
        if v['coordinates'] == 'light_cone':
            c = dict(zip(v.get('component_order', ['plus','minus','x','y']), c))
            return [(c['plus']+c['minus'])/np.sqrt(2), c['x'], c['y'], (c['plus']-c['minus'])/np.sqrt(2)]
        if v['coordinates'] != 'cartesian': raise ValueError('Unknown vector coordinates')
        return c
    for s in measure['states']:
        k = s['kinematics']; kind = k['kind']
        if kind == 'null_projection':
            P = np.asarray(out[s['momentum']], float); eta = np.asarray(out[k['reference']], float)
            basis = [np.asarray(out[e], float) for e in k['transverse_basis']]
            if abs(dot(eta, eta)) > 1e-10 or abs(dot(P, eta)) < 1e-12:
                raise ValueError('Light-front reference must be null and P.dot(eta) nonzero')
            p = P-dot(P,P)/(2*dot(P,eta))*eta
            if any(abs(dot(e,P))+abs(dot(e,eta)) > 1e-9 for e in basis) or not np.allclose(
                    [[dot(a,b) for a in basis] for b in basis], -np.eye(2)):
                raise ValueError('Transverse basis must be orthonormal and orthogonal to P and eta')
            independent=[]
            for c in independent_charts(s):
                q=out[c['fraction']]*p+sum(out[x]*e for x,e in zip(c['transverse_components'],basis))
                put(c['independent_parton'],q);independent.append(q)
            put(s['dependent_parton'],P-sum(independent))
        elif kind == 'backend_vectors':
            for v in k['vectors']: put(v['id'], components(v))
        elif kind == 'declared_components':
            for part in k['partons']:
                put(part['momentum'],components(dict(part, coordinates=k['coordinates'], component_order=k['component_order'])))
            put(s['momentum'],sum(out[p['momentum']] for p in k['partons']))
        else: raise ValueError('Unknown convolution kinematics: '+kind)
    for s in measure.get('elementary_states',[]):
        if s['momentum'] not in out and s['parton_momentum'] in out:out[s['momentum']]=out[s['parton_momentum']]
        put(s['parton_momentum'],out[s['momentum']])
    # A current carries the transfer q; a radiative graph includes its photon.
    if not measure['external_current_transfer']:
        initial = next(s for s in measure['states'] if s['state'] == 'initial')
        finals = [s for s in measure['states']+measure.get('elementary_states',[]) if s['state'] != 'initial']
        if not np.allclose(out[initial['momentum']], sum(out[s['momentum']] for s in finals)):
            raise ValueError('External hadron momentum conservation violated')
    return out


def convolution_record(measure, graph_id):
    return dict(op='Integral', measure='external_lcda_measure',
                integrand=dict(op='GraphIntegrand', graph_id=graph_id),
                kinematic_substitution='external_lcda_measure.states', evaluated=False)
