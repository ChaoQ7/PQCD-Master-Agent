"""Contract graph-derived rule tensors; compatibility reduction for matrix outputs.

No decay names, vertex/edge counts or hand-written Dirac trace live here.
The complete indexed network is retained alongside any reduced expression.
"""
from dataclasses import dataclass
from copy import deepcopy
from .engine_api import scalar as sp,algebra
from core_architecture.graph_enumerator import solve_internal_momenta
from tools.symbolic_tensor import from_graph,spin_trace


@dataclass
class GraphAmplitude:
    graph_id:str
    chain:list
    quark_momentum:object
    gluon_momentum:object
    real_denominators:tuple
    denominators:tuple
    raw_trace:object
    amplitude:object
    routing_residuals:dict
    tensor_network:dict


def build_graph_amplitude(graph,*,momentum_basis,initial_projector,final_projector,
                          masses,mass_bindings,spectator_particle,prefactor,
                          external_factor,epsilon,network=None,external_projectors=None):
    vertices=graph['vertices'];edges=deepcopy(graph['edges'])
    if len({v['id'] for v in vertices})!=len(vertices) or len({e['id'] for e in edges})!=len(edges):
        raise ValueError('Duplicate graph vertex/edge ID')
    residuals=solve_internal_momenta(vertices,edges)
    for actual,solved in zip(graph['edges'],edges):
        if actual['momentum']!=solved['momentum']:raise ValueError('Graph routing disagrees with vertex conservation')
    external=[v for v in vertices if v['rule_id']=='external_projector']
    matrices=external_projectors
    if matrices is None:
        matrices=dict(zip((v['id'] for v in external),(initial_projector,final_projector)))
    if set(matrices)!={v['id'] for v in external}:
        raise ValueError('Every external projector needs a matrix binding')
    network=network or from_graph(graph,{v['id']:{} for v in external})
    mass_values={'0':sp.S.Zero,**{mass_bindings[k]:v for k,v in masses.items()}}
    raw,cycles=spin_trace(network,matrices=matrices,momenta=momentum_basis,masses=mass_values,epsilon=epsilon)
    denominators=[];real=[];q=[];g=[]
    for edge in edges:
        if edge['kind']!='internal':continue
        if edge['bindings'].get('i0')!='+i0':raise ValueError('Feynman +i0 prescription required')
        momentum=sum((sp.Rational(c)*momentum_basis[k] for k,c in edge['momentum'].items()),sp.zeros(4,1)).applyfunc(sp.expand)
        mass_key=edge['bindings'].get('mass','0')
        if mass_key not in mass_values:raise ValueError('Unbound propagator mass: '+mass_key)
        denominator=sp.expand(algebra.PropagatorDenominator(momentum,mass_values[mass_key]))
        real.append(denominator);denominators.append(denominator+sp.I*epsilon)
        (g if edge['particle']=='gluon' else q).append(momentum)
    value=prefactor*external_factor*raw/sp.prod(denominators)
    return GraphAmplitude(graph['id'],cycles,q,g,tuple(real),tuple(denominators),raw,value,residuals,network)
