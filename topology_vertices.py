"""Built-in graph connectivity only. No propagator or vertex amplitudes.

Weak vertex ports come from the Hamiltonian; external ports come from LCDA.
Never treat this registry as an amplitude library.
"""
QCD_VERTICES = {
    'quark_gluon': {'gs_power': 1, 'ports': (
        ('in', 'quark', 'fermion', 'in'),
        ('out', 'quark', 'fermion', 'out'),
        ('g', 'gluon', 'boson', 'none'))},
    'three_gluon': {'gs_power': 1, 'ports': tuple(
        (f'g{i}', 'gluon', 'boson', 'none') for i in range(3))},
    'four_gluon': {'gs_power': 2, 'ports': tuple(
        (f'g{i}', 'gluon', 'boson', 'none') for i in range(4))},
}
QCD_VERTICES['quark_photon']={'gs_power':0,'e_power':1,'ports':(
    ('in','quark','fermion','in'),('out','quark','fermion','out'),('g','photon','boson','none'))}


def quark_gluon_ports(node, flavor):
    return vertex_ports('quark_gluon',node,flavor)


def vertex_ports(kind,node,flavor=None):
    return [dict(node=node, slot=slot,
                 field=flavor if field == 'quark' else field,
                 kind=kind, flow=flow)
            for slot, field, kind, flow in QCD_VERTICES[kind]['ports']]


def vertex_sets(gs_power,e_power,flavors):
    from itertools import combinations_with_replacement
    for n4 in range(gs_power//2+1):
        for n3 in range(gs_power-2*n4+1):
            nq=gs_power-2*n4-n3
            for quarks in combinations_with_replacement(flavors,nq):
                for charged in combinations_with_replacement(flavors,e_power):
                    yield ([('quark_gluon',f) for f in quarks]+[('three_gluon',None)]*n3+
                           [('four_gluon',None)]*n4+[('quark_photon',f) for f in charged])
