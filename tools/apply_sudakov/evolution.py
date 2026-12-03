"""Universal single-parton Sudakov and RG building blocks.

Q is the light-cone parton scale (includes any sqrt(2) convention in the task).
No hadron mass, number of spectator legs or channel is hardcoded here.
"""
import numpy as np
from scipy.special import gamma


def coefficients(config):
    p=config['evolution']; nf=p['nf']; b1=(33-2*nf)/12
    b2=p.get('beta2',(153-19*nf)/24) if p['scheme']=='nll' else 0.
    if p['scheme'] not in ('ll','nll'): raise ValueError('Unknown Sudakov scheme')
    if b1 <= 0 or p['lambda_qcd'] <= 0 or (p['mu_min'] is not None and p['mu_min'] <= p['lambda_qcd']):
        raise ValueError('Invalid perturbative evolution parameters')
    return b1,b2


def alpha_s(t, config):
    b1,b2=coefficients(config);p=config['evolution']
    scale=np.asarray(t) if p['mu_min'] is None else np.maximum(t,p['mu_min'])
    if np.any(scale<=p['lambda_qcd']):raise ValueError('Coupling scale is at/below Lambda_QCD')
    h=np.log(scale/p['lambda_qcd'])
    return np.pi/(2*b1*h)-np.pi*b2/(4*b1**3)*np.log(2*h)/h**2


def sudakov_s(Q, b, config):
    b1,b2=coefficients(config);p=config['evolution'];Q,b=np.broadcast_arrays(Q,b)
    if np.any(b<=0) or np.any(b*p['lambda_qcd']>=1):
        raise ValueError('Sudakov b must satisfy 0 < b < 1/Lambda_QCD')
    B=np.log(1/(b*p['lambda_qcd']))
    H=np.log(np.maximum(Q,p['lambda_qcd'])/p['lambda_qcd'])
    H=np.maximum(H,B)
    A1=4/3;g=p.get('euler_gamma',.5772156649015329)
    if p['scheme']=='ll':
        return A1/(2*b1)*(H*np.log(H/B)-H+B)
    A2=67/9-np.pi**2/3-10*p['nf']/27+8/3*b1*(g-np.log(2))
    return (A1/(2*b1)*(H*np.log(H/B)-H+B)+A2/(4*b1**2)*(H/B-1)
            -(A2/(4*b1**2)-A1/(4*b1)*np.log(np.exp(2*g-1)/2))*np.log(H/B)
            +A1*b2*H/(4*b1**3)*((np.log(2*H)+1)/H-(np.log(2*B)+1)/B)
            +A1*b2/(8*b1**3)*(np.log(2*H)**2-np.log(2*B)**2))


def quark_rg(b,t,weight,config):
    b1,b2=coefficients(config);p=config['evolution'];b,t=np.broadcast_arrays(b,t)
    if np.any(b<=0) or np.any(b*p['lambda_qcd']>=1):
        raise ValueError('RG b must satisfy 0 < b < 1/Lambda_QCD')
    scale=np.asarray(t) if p['mu_min'] is None else np.maximum(t,p['mu_min'])
    if np.any(scale<=p['lambda_qcd']):raise ValueError('RG scale is at/below Lambda_QCD')
    h0=np.log(1/(b*p['lambda_qcd']));ht=np.maximum(h0,np.log(scale/p['lambda_qcd']))
    integral=np.log(ht/h0)/(2*b1)+b2/(4*b1**3)*((np.log(2*ht)+1)/ht-(np.log(2*h0)+1)/h0)
    return weight*integral


def threshold(x,config):
    c=config['evolution']['threshold_c'];x=np.asarray(x)
    if c < 0 or np.any((x<0)|(x>1)): raise ValueError('Invalid threshold arguments')
    return 2**(1+2*c)*gamma(1.5+c)/(np.sqrt(np.pi)*gamma(1+c))*(x*(1-x))**c


def factor(exponent,config):
    """Explicit IR continuation, applied to the total evolution exponent.

    This is a named prescription, not a replacement for ordinary Exp.
    Bounds follow the archived meson numerical implementation and are recorded.
    """
    p=config['evolution'];lo=p['exponent_min'];hi=p['exponent_max']
    if not np.isfinite([lo,hi]).all() or lo>hi: raise ValueError('Invalid evolution continuation')
    return np.exp(np.clip(exponent,lo,hi))


def sum_parton_sudakov(partons, config):
    """Sum one Sudakov s(Q,b) for every supplied light valence parton.

    ``partons`` is an iterable of ``(Q, b)`` pairs. It deliberately has no
    meson/baryon arity: the external-state description supplies the partons.
    """
    return sum((sudakov_s(q, b, config) for q, b in partons), 0.0)


def is_light_flavor(flavor, light_flavors=('u', 'd', 's')):
    """Return whether a declared quark flavor is a light valence flavor."""
    if isinstance(flavor, dict):
        name = str(flavor.get('flavor', flavor.get('constituent', ''))).lower()
    else:
        name = str(flavor).lower()
    if name.startswith('anti_'):
        name = name[5:]
    return name in set(light_flavors)


def state_records(external_states):
    """Normalize individual hadrons, keeping multiple final states separate."""
    if isinstance(external_states, dict):
        if 'states' in external_states:
            return state_records(external_states['states'])
        if 'partons' in external_states or 'active' in external_states:
            return [external_states]
        states = []
        for side in ('initial', 'final', 'finals'):
            value = external_states.get(side)
            if value is None:
                continue
            for i, state in enumerate(value if isinstance(value, list) else [value]):
                states.append({'state': side if not isinstance(value, list) else side+str(i+1), **state})
        return states
    return list(external_states or [])


def state_partons(state):
    """Read declared valence legs; active/spectator is only a momentum adapter."""
    if isinstance(state.get('partons'), list):
        return state['partons']
    if isinstance(state.get('active'), dict) and isinstance(state.get('spectator'), dict):
        return [dict(state['active'], role='active'), dict(state['spectator'], role='spectator')]
    raise ValueError('External state must declare its valence partons: '+str(state.get('state')))


def quark_flavor(parton):
    name = str(parton.get('flavor', parton.get('constituent', ''))).lower()
    return name.removeprefix('anti_')


def valence_content(state, light_flavors=('u', 'd', 's')):
    partons = state_partons(state)
    flavors = [quark_flavor(p) for p in partons]
    quarks = [f for f in flavors if f in ('u', 'd', 's', 'c', 'b', 't')]
    light = sum(f in light_flavors for f in quarks)
    return {'quarks': len(quarks), 'light': light, 'heavy': len(quarks)-light}


def has_baryon_external_state(external_states):
    """Recognize baryons/antibaryons per hadron, never by total final-leg count."""
    for state in state_records(external_states):
        if 'baryon' in str(state.get('type', '')).lower():
            return True
        quarks = [p for p in state_partons(state) if quark_flavor(p) in ('u','d','s','c','b','t')]
        signs = [-1 if p.get('antiparticle') or str(p.get('constituent', p.get('flavor', ''))).startswith('anti_')
                 else 1 for p in quarks]
        if abs(sum(signs)) >= 3:
            return True
    return False


def topology_jet_decision(topology, topology_rules, external_states, route=None):
    """Resolve the topology's jet/threshold route, suppressing it for baryons.

    A route names the Fourier-kernel field containing the fraction attached to
    the internal quark propagator. ``None`` means this topology has no jet
    factor. The rules live in the profile so topology choices are data, not a
    fixed branch in the evolution formula.
    """
    if has_baryon_external_state(external_states):
        return {'included': False, 'function': None, 'argument_key': None,
                'reason': 'disabled for every process containing a baryon or antibaryon external state'}
    if topology not in topology_rules:
        raise ValueError('No jet-function prescription for graph topology: ' + str(topology))
    rule = topology_rules[topology]
    if rule is None or rule.get('function') is None:
        return {'included': False, 'function': None, 'argument_key': None,
                'reason': 'the selected graph topology has no jet-function route'}
    argument = rule.get('argument_key')
    if not argument:
        raise ValueError('Topology jet-function route must declare its Fourier argument')
    if not route or not route.get('edge_id') or route.get('internal_line') != rule.get('internal_line'):
        raise ValueError('Jet function requires the selected topology\'s routed internal-quark propagator')
    return {'included': True, 'function': rule['function'], 'argument_key': argument,
            'internal_line': rule.get('internal_line'),
            'reason': 'selected from the graph topology and its routed internal-quark propagator'}


def parton_evolution(partons, rg_terms, t, config, *, alpha_s_power=1, jet_argument=None):
    """Evaluate the same per-parton construction for explicit literature kernels.

    No external-state arity or topology is assumed. The caller supplies the
    resolved light-parton pairs, RG (b, weight) pairs and topology's jet argument.
    """
    total = sum_parton_sudakov(partons, config)
    rg = sum((quark_rg(b, t, weight, config) for b, weight in rg_terms), 0.0)
    jet = 1.0 if jet_argument is None else threshold(jet_argument, config)
    return alpha_s(t, config)**alpha_s_power * np.exp(np.minimum(-total, 0)) * np.exp(rg) * jet
