"""Exhaustive LO meson hard-scattering graphs from external states and g_s order.

No article edge templates are used. Enumerate vertex multisets and all typed
port matchings; require connectedness BEFORE binding hadron projectors.
Domain: four external partons, flavour-changing bilinear current, colour-singlet qqbar,
g_s^2, zero loops. No physical amplitude signs or Dirac algebra are evaluated.
"""
from __future__ import annotations
from utils.layout import project_path

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import combinations_with_replacement, permutations, product
from hashlib import sha256
import json
from pathlib import Path

from utils.contracts import add_momentum, schema_errors

ROOT = Path(__file__).resolve().parents[4]
GENERATOR = 'meson_tree_enumerator'


class GraphEnumerationError(ValueError):
    pass


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def validate_process(process):
    schema = json.loads((project_path(ROOT, 'schemas/graph_process.schema.json')).read_text(encoding='utf-8'))
    errors = schema_errors(process, schema)
    if errors:
        raise GraphEnumerationError('; '.join(errors))
    initial, final = process['initial'], process['final']
    a, b, spectator = initial['active'], final['active'], initial['spectator']
    if final['spectator'] != spectator:
        raise GraphEnumerationError('This profile requires an unchanged spectator species and mass')
    if a['flavor'] == b['flavor']:
        raise GraphEnumerationError('Flavour-diagonal currents remain outside this profile')
    if any(p['flavor'] == 'gluon' or p['flavor'].startswith('anti_') for p in (a, b, spectator)):
        raise GraphEnumerationError('Flavour labels must not collide with gluon or the anti_ particle prefix')
    if a['antiparticle'] != b['antiparticle'] or a['antiparticle'] == spectator['antiparticle']:
        raise GraphEnumerationError('States must be q qbar mesons with unchanged active charge flow')
    if initial['projector'] == final['projector']:
        raise GraphEnumerationError('Initial and final projector IDs must differ')
    ids = [c['id'] for c in process['currents']]
    if len(ids) != len(set(ids)):
        raise GraphEnumerationError('Duplicate current IDs')
    symbols = [initial['momentum'], final['momentum'], initial['spectator_momentum'], final['spectator_momentum']]
    if len(set(symbols)) != 4 or set(symbols) != set(process['momentum_basis']) or len(process['momentum_basis']) != 4:
        raise GraphEnumerationError('Four distinct external momentum symbols must form momentum_basis')


def compatible(a, b):
    return (a['field'] == b['field'] and a['kind'] == b['kind'] and
            (a['kind'] == 'boson' or a['flow'] != b['flow']))


def matchings(ports):
    """Each compatible perfect matching once, with no preselected edges."""
    if not ports:
        yield []
        return
    first = ports[0]
    for i in range(1, len(ports)):
        if compatible(first, ports[i]):
            for tail in matchings(ports[1:i] + ports[i+1:]):
                yield [(first, ports[i]), *tail]


def connected(nodes, pairs):
    neighbors = defaultdict(set)
    for a, b in pairs:
        neighbors[a['node']].add(b['node'])
        neighbors[b['node']].add(a['node'])
    reached, todo = set(), [next(iter(nodes))]
    while todo:
        node = todo.pop()
        if node not in reached:
            reached.add(node)
            todo.extend(neighbors[node] - reached)
    return reached == set(nodes)


def canonical_key(nodes, pairs):
    """ID-independent port graph; external roles and ordered field slots fixed."""
    groups = defaultdict(list)
    for node, label in nodes.items():
        groups[tuple(label)].append(node)
    colors = sorted(groups)
    variants = [permutations(sorted(groups[color])) for color in colors]
    best = None
    for ordering in product(*variants):
        rename, offset = {}, 0
        for group in ordering:
            for i, node in enumerate(group):
                rename[node] = offset + i
            offset += len(group)
        edges = []
        for a, b in pairs:
            ends = sorted([(rename[a['node']], a['slot']), (rename[b['node']], b['slot'])])
            edges.append((a['kind'], a['field'], *ends))
        value = json.dumps([[(color, len(groups[color])) for color in colors], sorted(edges)], separators=(',', ':'))
        best = value if best is None else min(best, value)
    return best


def _ports(process, flavors):
    ports, nodes = [], {}
    initial, final = process['initial'], process['final']

    def fermion(node, field, flow):
        ports.append(dict(node=node, field=field, kind='fermion', flow=flow, slot=flow))

    for role, state, side, incoming in [('active_in', initial, 'active', True),
                                       ('spectator_in', initial, 'spectator', True),
                                       ('active_out', final, 'active', False),
                                       ('spectator_out', final, 'spectator', False)]:
        particle = state[side]
        nodes[role] = ('external', role, particle['flavor'])
        fermion(role, particle['flavor'], 'out' if incoming != particle['antiparticle'] else 'in')
    nodes['current'] = ('current',)
    anti = initial['active']['antiparticle']
    fermion('current', initial['active']['flavor'], 'out' if anti else 'in')
    fermion('current', final['active']['flavor'], 'in' if anti else 'out')
    for i, flavor in enumerate(flavors):
        node = f'v{i}'
        nodes[node] = ('quark_gluon', flavor)
        fermion(node, flavor, 'in')
        fermion(node, flavor, 'out')
        ports.append(dict(node=node, field='gluon', kind='boson', flow='none', slot='g'))
    return nodes, ports


def _path(pairs, start, end):
    neighbors = defaultdict(list)
    for a, b in pairs:
        if a['kind'] == 'fermion':
            neighbors[a['node']].append(b['node'])
            neighbors[b['node']].append(a['node'])
    todo = [(start, [start])]
    while todo:
        node, path = todo.pop()
        if node == end:
            return path
        todo.extend((n, path + [n]) for n in neighbors[node] if n not in path)
    raise GraphEnumerationError('External fermion line has no required partner')


def solve_internal_momenta(vertices, edges):
    """Exact conservation solution, separately from LCDA phase verification."""
    unknown = {e['id']: e for e in edges if 'momentum' not in e}
    while unknown:
        progress = False
        for vertex in vertices:
            incident = [e for e in edges if vertex['id'] in (e['from'], e['to'])]
            missing = [e for e in incident if e['id'] in unknown]
            if len(missing) != 1:
                continue
            residue = {}
            add_momentum(residue, vertex['injection'])
            for edge in incident:
                if edge['id'] not in unknown:
                    add_momentum(residue, edge['momentum'], 1 if edge['to'] == vertex['id'] else -1)
            edge = missing[0]
            sign = 1 if edge['from'] == vertex['id'] else -1
            edge['momentum'] = {s: str(sign * c) for s, c in sorted(residue.items())}
            del unknown[edge['id']]
            progress = True
        if not progress:
            raise GraphEnumerationError('Internal routing has a loop or insufficient constraints')
    residues = {}
    for vertex in vertices:
        residue = {}
        add_momentum(residue, vertex['injection'])
        for edge in edges:
            if edge['from'] == vertex['id']:
                add_momentum(residue, edge['momentum'], -1)
            if edge['to'] == vertex['id']:
                add_momentum(residue, edge['momentum'])
        residues[vertex['id']] = {s: str(c) for s, c in residue.items()}
    if any(residues.values()):
        raise GraphEnumerationError('Inconsistent vertex momentum conservation')
    return residues


def _compile(process, pairs, key, multiplicity):
    initial, final = process['initial'], process['final']
    active = _path(pairs, 'active_in', 'active_out')
    spectator = _path(pairs, 'spectator_in', 'spectator_out')
    active_vertex = next(n for n in active if n.startswith('v'))
    spectator_vertex = next(n for n in spectator if n.startswith('v'))
    before = active.index(active_vertex) < active.index('current')
    topology = 'before_current' if before else 'after_current'
    rename = {'active_in': 'B', 'spectator_in': 'B', 'active_out': 'K',
              'spectator_out': 'K', 'current': 'current', active_vertex: 'active', spectator_vertex: 'spectator'}
    pi, pf = initial['momentum'], final['momentum']
    ki, kf = initial['spectator_momentum'], final['spectator_momentum']
    injections = {'B': {pi: '1'}, 'K': {pf: '-1'}, 'current': {pi: '-1', pf: '1'}, 'active': {}, 'spectator': {}}
    vertices = {n: dict(id=n, rule_id='external_projector' if n in ('B', 'K') else
                         ('vector_current' if n == 'current' else 'quark_gluon'),
                         indices={}, bindings={}, injection=injections[n]) for n in injections}
    vertices['B']['bindings'] = {'projector': initial['projector']}
    vertices['K']['bindings'] = {'projector': final['projector']}
    for node in ('active', 'spectator'):
        vertices[node]['indices'].update(mu=f'rho_{node}', a=f'adj_{node}')
    edges = []
    for path, line in ((active, 'active'), (spectator, 'spectator')):
        for i, (left, right) in enumerate(zip(path, path[1:])):
            a, b = next((a, b) if a['node'] == left else (b, a) for a, b in pairs
                        if {a['node'], b['node']} == {left, right})
            particle = (initial['spectator'] if line == 'spectator' else
                        initial['active'] if a['field'] == initial['active']['flavor'] else final['active'])
            anti = particle['antiparticle']
            external = i == 0 or i == len(path)-2
            eid = f'{line}_in' if i == 0 else (f'{line}_out' if i == len(path)-2 else f'{line}_mid')
            edge = dict(id=eid, **{'from': rename[left], 'to': rename[right]},
                        kind='amputated' if external else 'internal',
                        rule_id='amputated' if external else 'quark_propagator',
                        indices={}, bindings={} if external else {'mass': particle['mass'], 'i0': '+i0'},
                        particle=('anti_' if anti else '') + a['field'],
                        fermion_flow='to_from' if anti else 'from_to')
            for port, suffix in ((a, 'l'), (b, 'r')):
                slot = 'so' if port['flow'] == 'out' else 'si'
                if port['node'] in ('active_in', 'active_out', 'spectator_in', 'spectator_out'):
                    slot = 'si' if slot == 'so' else 'so'
                color_slot = 'co' if slot == 'so' else 'ci'
                tag = eid if external else eid + '_' + suffix
                vertices[rename[port['node']]]['indices'][slot] = 's_' + tag
                vertices[rename[port['node']]]['indices'][color_slot] = 'c_' + tag
                if not external:
                    edge['indices']['si' if slot == 'so' else 'so'] = 's_' + tag
                    edge['indices']['ci' if slot == 'so' else 'co'] = 'c_' + tag
            if external:
                p, k = (pi, ki) if i == 0 else (pf, kf)
                edge['momentum'] = {p: '1', k: '-1'} if line == 'active' else {k: '1'}
            edges.append(edge)
    edges.append(dict(id='hard_gluon', **{'from': 'active', 'to': 'spectator'}, kind='internal',
                      rule_id='gluon_propagator', particle='gluon', fermion_flow='not_applicable',
                      indices={'mu': 'rho_active', 'nu': 'rho_spectator', 'a': 'adj_active', 'b': 'adj_spectator'},
                      bindings={'mass': '0', 'i0': '+i0'}))
    residues = solve_internal_momenta(list(vertices.values()), edges)
    return dict(id=topology, topology_id=topology, current_id='', observables=[],
                vertices=list(vertices.values()), edges=edges, free_indices={}, prefactor='1',
                generation={'source': GENERATOR, 'canonical_key': key, 'multiplicity': multiplicity,
                            'symmetry_factor': '1',
                            'sign_status': 'amplitude_field_order_and_projector_signs_not_evaluated',
                            'momentum_residuals': residues,
                            'routing_status': 'conservation_solved_phase_verification_pending'})


def singlet_one_gluon_zero(nodes, pairs):
    """A singlet external qqbar pair attached to one qqg vertex gives Tr(T^a)=0.

    This is a colour projection zero, not a disconnected graph or a ban on
    annihilation. Only apply after connectedness and tree order were checked.
    """
    neighbor = {}
    for a, b in pairs:
        if a['node'].startswith(('active_', 'spectator_')):
            neighbor[a['node']] = b['node']
        if b['node'].startswith(('active_', 'spectator_')):
            neighbor[b['node']] = a['node']
    for side in ('in', 'out'):
        vertex = neighbor.get('active_' + side)
        if (vertex is not None and vertex == neighbor.get('spectator_' + side)
                and nodes[vertex][0] == 'quark_gluon'):
            return True
    return False


def enumerate_process(process):
    validate_process(process)
    species = sorted({process['initial'][p]['flavor'] for p in ('active', 'spectator')} |
                     {process['final']['active']['flavor']})
    sectors, groups, raw_count, excluded = [], {}, 0, Counter()
    # At gs^2 and four external fermions, pure-gluon vertices cannot form a
    # connected tree containing one bilinear. All allowed qqg multisets remain.
    for flavors in combinations_with_replacement(species, 2):
        nodes, ports = _ports(process, flavors)
        sector = dict(vertex_flavors=list(flavors), raw_contractions=0, accepted_contractions=0, excluded=Counter())
        for pairing in matchings(ports):
            raw_count += 1
            sector['raw_contractions'] += 1
            reason = None
            if not connected(nodes, pairing):
                reason = 'disconnected_parton_graph'
            elif len(pairing)-len(nodes)+1 != 0:
                reason = 'nonzero_loop_order'
            elif singlet_one_gluon_zero(nodes, pairing):
                reason = 'color_singlet_one_gluon_trace_zero'
            if reason:
                excluded[reason] += 1
                sector['excluded'][reason] += 1
                continue
            key = canonical_key(nodes, pairing)
            sector['accepted_contractions'] += 1
            evidence = {'vertex_flavors': list(flavors), 'pairs': [
                [[a['node'], a['slot']], [b['node'], b['slot']]] for a, b in pairing]}
            if key not in groups:
                groups[key] = {'pairs': pairing, 'contractions': []}
            groups[key]['contractions'].append(evidence)
        sector['excluded'] = dict(sector['excluded'])
        sectors.append(sector)
    topologies = [_compile(process, g['pairs'], k, len(g['contractions'])) for k, g in groups.items()]
    topologies.sort(key=lambda g: (g['topology_id'] != 'before_current', g['topology_id']))
    graphs = []
    for current in process['currents']:
        for topology in topologies:
            graph = deepcopy(topology)
            graph.update(id=topology['id']+'_'+current['id'], current_id=current['id'], observables=current['observables'])
            graph['free_indices'] = {s: 'lorentz' for s in (('mu',) if current['kind'] == 'vector' else ('mu', 'nu'))}
            vertex = next(v for v in graph['vertices'] if v['id'] == 'current')
            vertex['rule_id'] = current['kind']+'_current'
            vertex['indices'].update({s: s for s in graph['free_indices']})
            # The three-part endpoint diagram is the authoritative graph
            # representation before the indexed internal adapter is compiled.
            from .standard_diagram import from_internal, compile_diagram
            standard = from_internal(graph, process)
            annotations = {k: v for k, v in graph.items() if k not in ('vertices', 'edges', 'free_indices')}
            graphs.append(compile_diagram(standard, process, annotations))
    fields = {}
    for state, part in ((process['initial'], 'active'), (process['final'], 'active'), (process['initial'], 'spectator')):
        p = state[part]
        fields[('anti_' if p['antiparticle'] else '')+p['flavor']] = {
            'flavor': p['flavor'], 'spin': '1/2', 'representation': 'antifundamental' if p['antiparticle'] else 'fundamental'}
    fields['gluon'] = {'flavor': 'gluon', 'spin': '1', 'representation': 'adjoint'}
    return dict(status='enumerated', representation='channel_graph_set', generator=GENERATOR,
                process_sha256=digest(process), graphs=graphs, fields=fields,
                raw_contractions=raw_count, accepted_contractions=sum(len(g['contractions']) for g in groups.values()),
                accepted_graphs=len(graphs), topology_count=len(topologies), excluded=dict(excluded),
                sectors=sectors, contractions={k: g['contractions'] for k, g in groups.items()},
                coverage={'profile': process['profile'], 'gs_power': 2, 'loops': 0,
                          'external_fock': 'two_parton_qqbar', 'connected_before_projectors': True,
                          'enumeration_complete_within_profile': True,
                          'vertex_selection': 'All qqg flavour multisets at gs^2; colour-singlet qqbar projection removes single-gluon annihilation by Tr(T^a)=0; pure-gluon/ghost vertices cannot connect four external fermions and a bilinear at tree order',
                          'amplitudes_computed': False}, unresolved=[])


def enumerate_wick_graphs(process):
    """Compatibility name; unsafe v1 edge-blueprints deliberately rejected."""
    return enumerate_process(process)


def populate_generated_graphs(spec):
    """Same deterministic step for planning and specification repair."""
    if 'graph_blueprint' in spec:
        raise GraphEnumerationError('Retired graph_blueprint v1; supply graph_process with no edges')
    if 'graph_process' in spec:
        generated = enumerate_process(spec['graph_process'])
        spec['graphs'] = generated['graphs']
        spec['fields'] = generated['fields']
        spec['graph_generation'] = {k: v for k, v in generated.items() if k not in ('graphs', 'fields')}
    return spec
