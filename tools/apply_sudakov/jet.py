"""Meson threshold prescription from saved CXZ endpoints, without enumeration.

Scope: the standard one-hard-gluon, two-parton B transition and B -> M M
topologies. A two-meson DA is one two-parton state in this prescription.
The endpoint cut below implements the longitudinal routings in Li--Ukai
hep-ph/0211272, Fig. 1(a--d); it is not an arbitrary-graph resummation theorem.
"""
from collections import defaultdict
from .evolution import has_baryon_external_state, state_records, state_partons


REFERENCE = 'hep-ph/0211272, Secs. II-III and Fig. 1; 2012.15074 hard kernels; 2103.00642 appendix'
STRONG = {'quark_gluon', 'quark_photon', 'three_gluon', 'four_gluon'}


def plan_states(plan):
    """Use the same longitudinal chart already used by the LCDA amplitudes."""
    from tools.convolution_measure import from_plan
    charts = {s['state']: s for s in from_plan(plan)['states']}
    result = []
    for state in plan['kinematics']['states']:
        sid = state['state']; chart = charts.get(sid)
        parts = []
        for part in state['partons']:
            p = dict(part)
            if chart is not None and len(state['partons']) == 2:
                p['fraction'] = (chart['fraction'] if p['momentum'] == chart['independent_parton']
                                 else '1-('+chart['fraction']+')')
            parts.append(p)
        # Fraction normalization must retain the declared LCDA bindings and
        # other external-state metadata consumed by the evolution stage.
        result.append(dict(state, partons=parts))
    return result


def _endpoints(document):
    ports = {}; by_node = defaultdict(list); vertex_rules = {}
    for section in ('states', 'vertices'):
        for node in document[section]:
            if section == 'vertices': vertex_rules[node['id']] = node['rule_id']
            for component, value in node['components'].items():
                kind = component.rstrip("'")
                for port in value['ports'] if isinstance(value, dict) else value:
                    if port in ports: raise ValueError('Duplicate CXZ endpoint: '+port)
                    ports[port] = (node['id'], kind, section)
                    by_node[node['id']].append(port)
    peer = {}; lines = []
    for rule in document['rules']:
        if rule['status'] != 'active': continue
        a, b = rule['lhs'], rule['rhs']
        if a not in ports or b not in ports or a in peer or b in peer:
            raise ValueError('Invalid or multiply connected CXZ endpoint')
        peer[a] = b; peer[b] = a
        lines.append(dict(id=a+'__'+b, endpoints=[a,b], vertices=[ports[a][0],ports[b][0]]))
    if set(peer) != set(ports): raise ValueError('Unconnected CXZ endpoint')
    return ports, by_node, vertex_rules, peer, lines


def graph_jet_decision(document, external_states, topology_rules):
    """Classify connectivity, and resolve x vs 1-x from the valence chart.

    No Wick sign, colour tensor, hard amplitude or momentum routing is
    recalculated. The nonfactorizable omission is a specified approximation.
    """
    if has_baryon_external_state(external_states):
        return dict(included=False, function=None, argument_key=None, topology='baryon',
            reason='disabled for every process containing a baryon or antibaryon external state',
            reference='project convention')
    ports, nodes, rules, peer, lines = _endpoints(document)
    states = {s['state']: s for s in state_records(external_states)}
    if 'final' in states and 'final1' not in states: states['final1'] = states.pop('final')
    sids = [s['id'] for s in document['states']]
    if set(sids) != set(states) or 'initial' not in states:
        raise ValueError('Jet prescription requires the CXZ external-state bindings')
    bound = {}
    for sid in sids:
        parts = state_partons(states[sid])
        if len(parts) != 2 or len(nodes[sid]) != 2:
            raise ValueError('Meson jet prescription requires two valence fermions per state')
        for p in parts:
            name = p.get('constituent', p.get('flavor', ''))
            anti = p.get('antiparticle', False) or name.startswith('anti_')
            if name.removeprefix('anti_') not in ('u','d','s','b'):
                raise ValueError('No meson jet prescription for this valence flavor: '+name)
            kind = 'F' if (sid == 'initial') != anti else 'ΔF'
            candidates = [port for port in nodes[sid] if ports[port][1] == kind]
            if len(candidates) != 1 or candidates[0] in bound:
                raise ValueError('Jet prescription needs one quark and one antiquark per meson')
            bound[candidates[0]] = dict(p, state=sid)
    initial = [p for p in bound if bound[p]['state'] == 'initial']
    heavy = [p for p in initial if bound[p].get('constituent',bound[p].get('flavor','')).removeprefix('anti_') == 'b']
    if len(heavy) != 1:
        raise ValueError('Meson jet prescription requires one initial b or anti-b valence leg')
    if any(bound[p].get('constituent',bound[p].get('flavor','')).removeprefix('anti_') == 'b'
           for p in bound if bound[p]['state'] != 'initial'):
        raise ValueError('Meson jet prescription requires light final valence flavors')
    weak = [n for n, rule in rules.items() if rule not in STRONG]
    qcd = [n for n, rule in rules.items() if rule == 'quark_gluon']
    if len(weak) != 1 or len(qcd) != 2 or len(rules) != 3:
        raise ValueError('No jet prescription for this graph: require one local insertion and one hard gluon')
    weak = weak[0]
    if any(ports[p][1] == 'B' for p in nodes[weak]):
        raise ValueError('No jet prescription for a local insertion with boson legs')
    gluons = [line for line in lines if all(ports[p][1] == 'B' for p in line['endpoints'])]
    if len(gluons) != 1 or set(gluons[0]['vertices']) != set(qcd):
        raise ValueError('No jet prescription for this hard-gluon connectivity')
    nweak = len(nodes[weak])
    local = [sid for sid in sids if all(ports[peer[p]][0] == weak for p in nodes[sid])]
    if len(sids) == 2 and nweak == 2:
        topology = 'transition_current'
    elif len(sids) == 3 and nweak == 4:
        if len(local) == 1:
            topology = 'factorizable_annihilation' if local[0] == 'initial' else 'factorizable_emission'
        elif not local:
            # Follow the initial light spectator through qqg vertices, keeping
            # the weak vertex's four fermion ports distinct.
            p = next(p for p in initial if p not in heavy); seen = set()
            while True:
                if p in seen: raise ValueError('Cyclic spectator path in jet classification')
                seen.add(p); other = peer[p]; node, kind, section = ports[other]
                if node == weak:
                    topology = 'nonfactorizable_annihilation'; break
                if section == 'states':
                    topology = 'nonfactorizable_emission'; break
                fermions = [q for q in nodes[node] if q != other and ports[q][1] in ('F','ΔF')]
                if rules[node] != 'quark_gluon' or len(fermions) != 1:
                    raise ValueError('Unsupported spectator path for jet classification')
                p = fermions[0]
        else: raise ValueError('Ambiguous local-current factorization topology')
    else:
        raise ValueError('No jet prescription for this external-state and local-insertion valence')
    rule = topology_rules.get(topology)
    if rule is None: raise ValueError('No jet-function prescription for graph topology: '+topology)
    result = dict(included=bool(rule.get('function')), function=rule.get('function'),
        argument_key=rule.get('argument_key'), topology=topology, local_states=local,
        reference=REFERENCE, reason=rule['reason'])
    if not result['included']: return result
    internal = [line for line in lines if weak in line['vertices'] and
                all(ports[p][2] == 'vertices' and ports[p][1] in ('F','ΔF') for p in line['endpoints'])]
    if len(internal) != 1: raise ValueError('Jet prescription requires one internal-quark endpoint cut')
    line = internal[0]; start = next(v for v in line['vertices'] if v != weak)
    # Treat each external parton as a separate leaf, never connect the two
    # valence legs through the hadron label while finding this component.
    adjacency = defaultdict(set)
    for edge in lines:
        if edge is line: continue
        a,b = [p if ports[p][2] == 'states' else ports[p][0] for p in edge['endpoints']]
        adjacency[a].add(b); adjacency[b].add(a)
    seen = set(); todo = [start]
    while todo:
        node = todo.pop()
        if node not in seen: seen.add(node); todo.extend(adjacency[node]-seen)
    if weak in seen: raise ValueError('Internal-quark endpoint cut does not separate the weak insertion')
    partial = [(sid,[p for p in nodes[sid] if p in seen]) for sid in sids]
    partial = [(sid,ps) for sid,ps in partial if len(ps) == 1]
    if len(partial) != 1: raise ValueError('No unique longitudinal endpoint fraction in this quark branch')
    sid, (port,) = partial[0]; parton = bound[port]
    if not parton.get('fraction'): raise ValueError('Missing LCDA momentum-fraction convention for '+sid)
    result.update(argument_text=parton['fraction'], internal_line='quark_propagator',
        endpoint_state=sid, endpoint_parton=parton.get('momentum'),
        route=dict(internal_line='quark_propagator',edge_id=line['id'],
            endpoints=line['endpoints'],vertices=line['vertices'],
            endpoint_port=port,endpoint_state=sid,endpoint_parton=parton.get('momentum'),
            branch_external_ports=sorted(p for p in bound if p in seen),
            longitudinal_argument=parton['fraction'],
            method='internal-quark cut: complete valence pair plus one longitudinal endpoint parton'))
    return result
