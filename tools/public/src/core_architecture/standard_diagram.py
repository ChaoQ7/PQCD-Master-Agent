"""Three-part endpoint diagrams; compile connectivity, never an edge template.

The public document has exactly states, vertices and rules. Process physics and
graph-set bookkeeping live in its companion input manifest. F is a fermion
arrow leaving a node, DeltaF an arrow entering it (also at external states).
The internal projector indices use the conjugate slots at external endpoints.
Scope is the existing two-parton qqbar, single bilinear, gs^2 tree protocol.
"""
from copy import deepcopy
import re
from functools import lru_cache
import json
from pathlib import Path


KEYS = {'states', 'vertices', 'rules'}


@lru_cache(maxsize=1)
def _schema():
    return json.loads((Path(__file__).resolve().parents[4] / 'library/feynman/standard_diagram.schema.json').read_text(encoding='utf-8'))


def component_kind(name):
    if name.rstrip("'") not in ('F', 'ΔF', 'B'):
        raise ValueError('Unknown component: ' + str(name))
    return name.rstrip("'")


def endpoints(document):
    """Validate each declared endpoint, including exact one-use connectivity."""
    if not isinstance(document, dict) or set(document) != KEYS:
        raise ValueError('Standard diagram must contain exactly states, vertices, rules')
    from utils.contracts import schema_errors
    errors = schema_errors(document, _schema())
    if errors:
        raise ValueError('Invalid standard diagram: ' + '; '.join(errors))
    result, ids = {}, set()
    for section in ('states', 'vertices'):
        if not isinstance(document[section], list):
            raise ValueError(section + ' must be a list')
        for node in document[section]:
            allowed = {'id', 'components', 'structure', 'lcda'} if section == 'states' else {'id', 'components', 'coupling', 'rule_id'}
            if set(node) - allowed or not {'id', 'components'} <= set(node):
                raise ValueError('Invalid ' + section + ' entry')
            if not isinstance(node['id'], str) or node['id'] in ids:
                raise ValueError('Duplicate or invalid node ID')
            ids.add(node['id'])
            kinds = set()
            for name, value in node['components'].items():
                kind = component_kind(name)
                if kind in kinds:
                    raise ValueError('Repeated component kind at ' + node['id'])
                kinds.add(kind)
                if section == 'vertices':
                    if not isinstance(value, dict) or set(value) != {'ports'}:
                        raise ValueError('Vertex components contain only ports')
                    value = value['ports']
                if not isinstance(value, list):
                    raise ValueError('Ports must be lists')
                for port in value:
                    if not isinstance(port, str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', port) or port in result:
                        raise ValueError('Duplicate or invalid endpoint: ' + str(port))
                    result[port] = (section, node['id'], kind)
            if kinds != {'F', 'ΔF', 'B'}:
                raise ValueError('Each node must declare F, ΔF and B components')
    used = set()
    if not isinstance(document['rules'], list):
        raise ValueError('rules must be a list')
    for rule in document['rules']:
        if set(rule) != {'lhs', 'rhs', 'status'} or rule['status'] != 'active':
            raise ValueError('Connections require lhs, rhs, status=active')
        a, b = rule['lhs'], rule['rhs']
        if a not in result or b not in result:
            raise ValueError('Connection references an undeclared endpoint')
        if a in used or b in used or a == b:
            raise ValueError('Endpoint must be connected exactly once')
        if result[a][1] == result[b][1]:
            raise ValueError('Self connection outside the implemented tree scope')
        kinds = {result[a][2], result[b][2]}
        if kinds not in ({'F', 'ΔF'}, {'B'}):
            raise ValueError('Incompatible endpoint kinds / fermion flow')
        used.update((a, b))
    if used != set(result):
        raise ValueError('Unconnected endpoints: ' + ', '.join(sorted(set(result)-used)))
    return result


def structure_parts(state):
    """Parse the fixed ordered product once; no Python eval or guessed order."""
    value = state.get('structure')
    if not isinstance(value, str) or len(value) > 100:
        raise ValueError('State structure must be a short ordered product')
    parts = [s.strip() for s in value.split('*')]
    names = {component_kind(n): n for n in state['components']}
    alias = 'φ_i' if state['id'] == 'initial' else 'φ_f'
    if parts != [names['F'], alias, names['ΔF']]:
        raise ValueError('State structure must match its ordered F * ' + alias + ' * ΔF LCDA binding')
    if not isinstance(state.get('lcda'), str) or not state['lcda']:
        raise ValueError('Each state must bind a declared LCDA projector')
    return parts


def from_internal(graph, process):
    """Serialize only endpoints and connections, without computed color indices."""
    rename = {'B': 'initial', 'K': 'final1', 'active': 'SC1', 'spectator': 'SC2', 'current': 'J'}
    suffix = {'B': 'i', 'K': 'f', 'active': 's', 'spectator': 'c', 'current': 'J'}
    port_name = {(n, k): c + '_' + suffix[n] for n in rename for k, c in [('F', 'a'), ('ΔF', 'b'), ('B', 'c')]}
    occupied = {(n, k): [] for n in rename for k in ('F', 'ΔF', 'B')}
    rules = []
    for edge in graph['edges']:
        if edge['particle'] == 'gluon':
            a, b = 'B', 'B'
        else:
            if edge['fermion_flow'] not in ('from_to', 'to_from'):
                raise ValueError('Cannot export unresolved fermion flow')
            a, b = ('F', 'ΔF') if edge['fermion_flow'] == 'from_to' else ('ΔF', 'F')
        left, right = port_name[edge['from'], a], port_name[edge['to'], b]
        occupied[edge['from'], a].append(left)
        occupied[edge['to'], b].append(right)
        rules.append({'lhs': left, 'rhs': right, 'status': 'active'})
    states = []
    for n, role in [('B', 'initial'), ('K', 'final')]:
        prime = '' if n == 'B' else "'"
        components = {k + prime: occupied[n, k] for k in ('F', 'ΔF', 'B')}
        phi = 'φ_i' if n == 'B' else 'φ_f'
        states.append({'id': rename[n], 'components': components,
                       'structure': f'F{prime} * {phi} * ΔF{prime}', 'lcda': process[role]['projector']})
    vertices = []
    source = {v['id']: v for v in graph['vertices']}
    for n in ('active', 'current', 'spectator'):
        prime = '' if n == 'current' else "'"
        vertices.append({'id': rename[n], 'components': {k + prime: {'ports': occupied[n, k]} for k in ('F', 'ΔF', 'B')},
                         'rule_id': source[n]['rule_id'], 'coupling': 1 if n == 'current' else 'g_s'})
    result = {'states': states, 'vertices': vertices, 'rules': rules}
    endpoints(result)
    return result


def compile_diagram(document, process, metadata):
    """Rebuild indexed internal graph by tracing the supplied endpoint rules.

    No enumeration or hidden old edges are read. Node IDs and port names can be
    renamed; roles, line species and ordering follow paths and registered rules.
    """
    from .graph_enumerator import validate_process, solve_internal_momenta
    validate_process(process)
    ports = endpoints(document)
    states = {s['id']: s for s in document['states']}
    if set(states) != {'initial', 'final1'} or len(document['vertices']) != 3:
        raise ValueError('Implemented scope requires two states and three interaction vertices')
    for key, role in [('initial', 'initial'), ('final1', 'final')]:
        structure_parts(states[key])
        if states[key]['lcda'] != process[role]['projector']:
            raise ValueError('LCDA binding disagrees with external state')
    nodes = {n['id']: n for n in document['states'] + document['vertices']}
    by_kind = {}
    for p, (_, n, k) in ports.items():
        if (n, k) in by_kind:
            raise ValueError('Only one endpoint per component supported in qqbar tree scope')
        by_kind[n, k] = p
    peer = {}
    for r in document['rules']:
        peer[r['lhs']] = r['rhs']; peer[r['rhs']] = r['lhs']
    current_nodes = [n for n in document['vertices'] if n.get('rule_id') in ('vector_current', 'tensor_current')]
    qcd_nodes = [n for n in document['vertices'] if n.get('rule_id') == 'quark_gluon']
    if len(current_nodes) != 1 or len(qcd_nodes) != 2:
        raise ValueError('Require one registered current and two quark_gluon vertices')
    if any(n.get('coupling') != 'g_s' for n in qcd_nodes) or current_nodes[0].get('coupling') != 1:
        raise ValueError('Registered qqg coupling is g_s; form-factor current coefficient is 1')
    for n in document['states']:
        if (n['id'], 'B') in by_kind:
            raise ValueError('Two-parton LCDA scope has no external gluon endpoint')
    for n in document['vertices']:
        expected = {'F', 'ΔF'} | ({'B'} if n in qcd_nodes else set())
        if {k for owner, k in by_kind if owner == n['id']} != expected:
            raise ValueError('Wrong valence at ' + n['id'])

    def trace(start):
        path, seen, p = [], set(), start
        while True:
            q = peer[p]
            if p in seen or q in seen:
                raise ValueError('Closed or cyclic fermion path outside implemented scope')
            seen.update((p, q)); path.append((p, q))
            section, node, kind = ports[q]
            if section == 'states':
                if node != 'final1':
                    raise ValueError('Fermion path does not connect initial to final state')
                return path
            p = by_kind[node, 'ΔF' if kind == 'F' else 'F']

    anti = process['initial']['active']['antiparticle']
    active = trace(by_kind['initial', 'ΔF' if anti else 'F'])
    spectator = trace(by_kind['initial', 'F' if anti else 'ΔF'])
    if len(active) != 3 or len(spectator) != 2:
        raise ValueError('Require three active and two spectator segments')
    current_node = current_nodes[0]['id']
    active_nodes = [ports[b][1] for _, b in active[:-1]]
    spectator_node = ports[spectator[0][1]][1]
    if current_node not in active_nodes or spectator_node not in {n['id'] for n in qcd_nodes}:
        raise ValueError('Current must lie on the active line')
    active_node = next(n for n in active_nodes if n != current_node)
    if active_node == spectator_node:
        raise ValueError('Active and spectator qqg vertices must differ')
    roles = {'initial': 'B', 'final1': 'K', current_node: 'current', active_node: 'active', spectator_node: 'spectator'}
    before = active_nodes[0] == active_node
    topology = 'before_current' if before else 'after_current'
    current_id = metadata['current_id']
    selected = next((c for c in process['currents'] if c['id'] == current_id), None)
    if selected is None or current_nodes[0]['rule_id'] != selected['kind'] + '_current':
        raise ValueError('Current rule and declared process disagree')
    if metadata['topology_id'] != topology:
        raise ValueError('Topology annotation disagrees with endpoint connectivity')
    pi, pf = process['initial']['momentum'], process['final']['momentum']
    ki, kf = process['initial']['spectator_momentum'], process['final']['spectator_momentum']
    injections = {'B': {pi: '1'}, 'K': {pf: '-1'}, 'current': {pi: '-1', pf: '1'}, 'active': {}, 'spectator': {}}
    vertices = {n: {'id': n, 'rule_id': 'external_projector' if n in ('B','K') else current_nodes[0]['rule_id'] if n == 'current' else 'quark_gluon',
                    'indices': {}, 'bindings': {}, 'injection': injection} for n, injection in injections.items()}
    for n, role in [('B', 'initial'), ('K', 'final')]:
        vertices[n]['bindings'] = {'projector': process[role]['projector']}
    for n in ('active', 'spectator'):
        vertices[n]['indices'].update(mu='rho_' + n, a='adj_' + n)
    free = {k: 'lorentz' for k in (('mu',) if selected['kind'] == 'vector' else ('mu','nu'))}
    vertices['current']['indices'].update({k: k for k in free})
    edges = []
    for path, line in [(active, 'active'), (spectator, 'spectator')]:
        for i, (p, q) in enumerate(path):
            external = i == 0 or i == len(path)-1
            eid = line + ('_in' if i == 0 else '_out' if i == len(path)-1 else '_mid')
            if line == 'spectator':
                particle = process['initial']['spectator']
            else:
                particle = process['initial' if i == 0 or (i == 1 and before) else 'final']['active']
            antiparticle = particle['antiparticle']
            if (ports[p][2] == 'ΔF') != antiparticle:
                raise ValueError('Fermion arrows disagree with process particles')
            edge = {'id': eid, 'from': roles[ports[p][1]], 'to': roles[ports[q][1]],
                    'kind': 'amputated' if external else 'internal', 'rule_id': 'amputated' if external else 'quark_propagator',
                    'indices': {}, 'bindings': {} if external else {'mass': particle['mass'], 'i0': '+i0'},
                    'particle': ('anti_' if antiparticle else '') + particle['flavor'],
                    'fermion_flow': 'to_from' if antiparticle else 'from_to'}
            for endpoint, suffix in [(p, 'l'), (q, 'r')]:
                section, owner, kind = ports[endpoint]
                slot = 'so' if kind == 'F' else 'si'
                if section == 'states': slot = 'si' if slot == 'so' else 'so'
                cs = 'co' if slot == 'so' else 'ci'
                tag = eid if external else eid + '_' + suffix
                vertices[roles[owner]]['indices'].update({slot: 's_' + tag, cs: 'c_' + tag})
                if not external:
                    edge['indices'].update({'si' if slot == 'so' else 'so': 's_' + tag,
                                            'ci' if slot == 'so' else 'co': 'c_' + tag})
            if external:
                statep, statek = (pi, ki) if i == 0 else (pf, kf)
                edge['momentum'] = {statep: '1', statek: '-1'} if line == 'active' else {statek: '1'}
            edges.append(edge)
    if peer[by_kind[active_node, 'B']] != by_kind[spectator_node, 'B']:
        raise ValueError('Hard gluon must connect the two qqg vertices')
    edges.append({'id': 'hard_gluon', 'from': 'active', 'to': 'spectator', 'kind': 'internal',
                  'rule_id': 'gluon_propagator', 'particle': 'gluon', 'fermion_flow': 'not_applicable',
                  'indices': {'mu': 'rho_active', 'nu': 'rho_spectator', 'a': 'adj_active', 'b': 'adj_spectator'},
                  'bindings': {'mass': '0', 'i0': '+i0'}})
    solve_internal_momenta(list(vertices.values()), edges)
    graph = deepcopy(metadata)
    graph.update(vertices=list(vertices.values()), edges=edges, free_indices=free)
    return graph


def fields_for(process):
    fields = {'gluon': {'flavor': 'gluon', 'spin': '1', 'representation': 'adjoint'}}
    for role in ('initial', 'final'):
        for kind in ('active', 'spectator'):
            p = process[role][kind]
            fields[('anti_' if p['antiparticle'] else '') + p['flavor']] = {
                'flavor': p['flavor'], 'spin': '1/2',
                'representation': 'antifundamental' if p['antiparticle'] else 'fundamental'}
    return fields
