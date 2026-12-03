"""Optional standard-topology reuse for identical pseudoscalar final states.

This is an explicitly selected pQCD prescription, not an identity test of the
unreduced finite-soft-momentum tensors. No Dirac algebra or fitted amplitude
enters the choice of representative: use saved endpoint/port connectivity.
"""
from collections import defaultdict
from copy import deepcopy
from itertools import permutations, product
import hashlib
import json
from pathlib import Path

SCHEMA = 'pqcd.identical_pp_reduction.v1'
PRESCRIPTION = 'identical_pp_standard_topology'


def configuration(value=None):
    if value is None:
        return {'enabled': False}
    if (not isinstance(value, dict) or 'enabled' not in value
            or set(value)-{'enabled','exchange_topologies'}
            or any(type(v) is not bool for v in value.values())):
        raise ValueError('pqcd_reduction requires boolean enabled and optional exchange_topologies')
    return deepcopy(value)


def _state_identity(state):
    # Direction, momentum variables and the swapped n/v axes are coordinate
    # labels, not particle identities. Physical model/shape overrides do matter.
    return {k: v for k, v in state.items() if k not in
            ('state', 'momentum', 'partons', 'lcda_symbols')}


def eligible(plan, lcda_records):
    states = plan['kinematics']['states']
    initial = [s for s in states if s['state'] == 'initial']
    finals = [s for s in states if s['state'] != 'initial']
    if len(initial) != 1 or len(finals) != 2:
        return False, 'Requires one initial meson and two final mesons'
    if len(initial[0]['partons']) != 2 or not any(
            str(p['constituent']).removeprefix('anti_') == 'b'
            for p in initial[0]['partons']):
        return False, 'Initial state is not a two-parton b meson'
    process = plan['task']['description']['process']
    names = {s['id']: s['name'] for s in process['finals']}
    a, b = finals
    if names[a['state']] != names[b['state']] or _state_identity(a) != _state_identity(b):
        return False, 'The two physical final states or their LCDA models differ'
    for state in finals:
        record = lcda_records.get(state.get('lcda'))
        terms = [str(t) for k, items in (record or {}).items()
                 if k.startswith('twist-') and isinstance(items, list) for t in items]
        if (len(state['partons']) != 2 or not record
                or 'meson' not in record.get('type', '')
                or 'heavy' in record.get('type', '')
                or not terms or not all('GA(5)' in t for t in terms)):
            return False, 'Final projectors are not two-parton pseudoscalars'
    # Different chiral-mass/model bindings are physical, even for the same name.
    def physical_aliases(state):
        vectors = {v['id'] for v in plan['kinematics'].get('vectors', [])}
        aliases = state.get('lcda_symbols', {})
        symbols = plan.get('output', {}).get('numeric_parameters', {}).get('symbols', {})
        return {k: symbols.get(v, v) for k, v in aliases.items()
                if k not in ('n', 'v') and v not in vectors}
    if physical_aliases(a) != physical_aliases(b):
        return False, 'Final LCDA scalar bindings differ'
    bindings = plan.get('output', {}).get('numeric_parameters', {}).get('lcda_bindings', {})
    if any(v.get('overrides') for k, v in bindings.items()
           if isinstance(v, dict) and any(s['state'] in k for s in finals)):
        return False, 'State-specific numerical LCDA overrides require an explicit equality definition'
    return True, 'Identical physical pseudoscalar states and shared LCDA definition'


def _signature(graph, definition, external_swap=None):
    swap = external_swap or {}
    groups = defaultdict(list)
    ext = []
    for node, value in graph['nodes'].items():
        if value['kind'] == 'external':
            ext.append((swap.get(node, node), value.get('particle'), value.get('field'),
                        value.get('flow'), value.get('incoming')))
        else:
            groups[(value['kind'], value.get('field', ''))].append(node)
    choices = []
    for number, (_, nodes) in enumerate(sorted(groups.items())):
        labels = [f'v{number}_{j}' for j in range(len(nodes))]
        choices.append([dict(zip(order, labels)) for order in permutations(nodes)])
    candidates = []
    for maps in product(*choices):
        names = dict(swap)
        for mapping in maps:
            names.update(mapping)
        edges=[]
        for e in graph['edges']:
            a=(names.get(e['source'],e['source']),e['source_port'])
            b=(names.get(e['target'],e['target']),e['target_port'])
            # A gluon/photon edge has no fermion arrow. Its stored endpoint
            # order can reverse when identical strong vertices are renamed.
            if e['kind']=='boson':a,b=sorted((a,b))
            edges.append((*a,*b,e['kind'],e['field']))
        edges.sort()
        candidates.append(tuple(edges))
    op = {k: v for k, v in definition.items() if k != 'id'}
    return (json.dumps(op, sort_keys=True), tuple(sorted(ext)),
            tuple((k, len(v)) for k, v in sorted(groups.items())), min(candidates),
            graph.get('gs_power'), graph.get('e_power'))


def _orientation(graph, final_ids):
    # Weak ports remain distinct: connecting the four weak legs here would
    # merge unrelated contractions and implicitly perform an unjustified Fierz.
    adj = defaultdict(set)
    for e in graph['edges']:
        if e['kind'] != 'fermion':
            continue
        ends = [n+'|'+e[p] if graph['nodes'][n]['kind'] == 'operator' else n
                for n, p in ((e['source'], 'source_port'), (e['target'], 'target_port'))]
        adj[ends[0]].add(ends[1]); adj[ends[1]].add(ends[0])
    seen = set(); components = []
    for start in adj:
        if start in seen:
            continue
        stack = [start]; group = set()
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node); group.add(node); stack.extend(adj[node]-seen)
        components.append(group)
    externals = {n: v for n, v in graph['nodes'].items() if v['kind'] == 'external'}
    light = next((n for n, v in externals.items() if v['incoming']
                  and v['particle'].removeprefix('anti_') not in ('b', 'c')), None)
    spectator = next((c for c in components if light in c), set())
    recoil = next((externals[n]['state'] for n in spectator if n in externals
                   and not externals[n]['incoming']), None)
    if recoil:
        return 0 if recoil == final_ids[1] else 1
    for group in components:
        ends = [externals[n] for n in group if n in externals]
        if len(ends) == 2 and all(not v['incoming'] for v in ends) and {v['state'] for v in ends} == set(final_ids):
            if light:
                left=next(v for v in ends if v['state']==final_ids[0])
                # Conjugating the process must conjugate the representative's
                # fermion arrows as well, rather than choosing the other kernel.
                initial_anti=externals[light]['particle'].startswith('anti_')
                return 0 if left['particle'].startswith('anti_')==initial_anti else 1
    return 2


def analyze(plan, topology, lcda_records, config=None, *, documents=None):
    config = configuration(config)
    if config.get('enabled') and config.get('exchange_topologies'):
        from .pqcd_exchange import analyze_exchange
        return analyze_exchange(plan,topology,lcda_records,config,documents=documents)
    result = dict(schema=SCHEMA, **config, prescription=PRESCRIPTION, applicable=False,
                  aliases={}, pairs=[], graph_count=len(topology['graphs']),
                  symmetry_factor=1,
                  convention='Reuse the standard pQCD topology tensor; keep every labeled graph and its flavor weight. No extra factor two or identical-particle phase-space factor.',
                  source='P19 hep-ph/0703162v2, Appendix B special PP reductions; optional standard-topology prescription, not an exact identity of arbitrary finite-x1 raw graphs')
    if not config['enabled']:
        result['reason'] = 'Disabled by strategy'; return result
    ok, reason = eligible(plan, lcda_records)
    result.update(applicable=ok, reason=reason)
    if not ok:
        return result
    finals = [s['state'] for s in plan['kinematics']['states'] if s['state'] != 'initial']
    definitions = {d['id']: d for d in topology['operator_definitions']}
    def swap_id(node):
        for a, b in (finals, finals[::-1]):
            if node.startswith(a+'_'):
                return b+node[len(a):]
        return node
    signatures = defaultdict(list)
    for g in topology['graphs']:
        signatures[_signature(g, definitions[g['operator']])].append(g)
    seen = set()
    for graph in topology['graphs']:
        gid = graph['id']
        if gid in seen:
            continue
        swap = {n: swap_id(n) for n, v in graph['nodes'].items() if v['kind'] == 'external'}
        partners = [g for g in signatures.get(_signature(graph, definitions[graph['operator']], swap), []) if g['id'] != gid]
        if not partners:
            continue
        if len(partners) != 1:
            raise ValueError('Ambiguous identical-final graph partner at '+gid)
        partner = partners[0]
        source, target = sorted((graph, partner), key=lambda g: (_orientation(g, finals), g['id']))
        seen.update((source['id'], target['id']))
        result['aliases'][target['id']] = source['id']
        result['pairs'].append(dict(source_graph_id=source['id'], exchange_graph_id=target['id'],
            state_permutation=dict(zip(finals, finals[::-1])), source_orientation=_orientation(source, finals)))
    result['reused_graph_count'] = len(result['aliases'])
    return result


def apply(stages, report, *, projector_factory=None):
    """Use the source symbolic AND expanded tensor, before stage-three algebra."""
    if not report['enabled'] or not report['applicable']:
        return stages
    if report.get('exchange_topologies'):
        from .pqcd_exchange import apply_exchange
        return apply_exchange(stages,report,projector_factory=projector_factory)
    for stage in ('symbolic', 'expanded'):
        rows = {n['metadata']['graph_id']: n for n in stages[stage]}
        for target_id, source_id in report['aliases'].items():
            original = rows[target_id]
            source = rows[source_id]
            # An automorphism of identical states has equal physical flavor
            # weights. Keep the target ledger, never multiply a multiplicity.
            text=lambda n:str(n['metadata'].get('graph_prefactor','1'))
            if text(source)!=text(original):
                from symbolic.engine_api import scalar as sp
                weight=lambda n:sp.sympify(text(n).replace('Sqrt','sqrt'))
                if sp.expand(weight(source)-weight(original)) != 0:
                    raise ValueError('Identical-state flavor weights disagree: '+target_id)
            copied = deepcopy(source)
            for key in ('graph_id', 'flavor_component', 'graph_prefactor'):
                if key in original['metadata']:
                    copied['metadata'][key] = deepcopy(original['metadata'][key])
            copied['metadata']['pqcd_reduction'] = dict(enabled=True, applied=True,
                prescription=report['prescription'], source_graph_id=source_id,
                exchange_graph_id=target_id, scope='symbolic and expanded standard-topology tensors',
                original_internal_momenta=deepcopy(original['metadata']['internal_momenta']),
                original_routing='Retained for provenance; computation uses the representative topology and its fixed coordinate convention',
                phase_space_factor_included=False, extra_multiplicity=1)
            rows[target_id] = copied
        stages[stage] = [rows[n['metadata']['graph_id']] for n in stages[stage]]
    stages['pqcd_reduction'] = deepcopy(report)
    return stages


def write_report(directory, report=None):
    import yaml
    from .common import LCDA_LIBRARY
    from .strategy import load_strategy
    from .python_artifact import _register
    directory = Path(directory)
    plan_path = directory/'plan.yaml'; strategy_path = directory/'strategy.yaml'
    top_path = directory/'exec/topologies.json'
    plan = yaml.safe_load(plan_path.read_text())
    strategy = load_strategy(strategy_path)
    records = {r['name']: r for path in LCDA_LIBRARY.glob('LCDA*.cq')
               for r in json.loads(path.read_text())}
    cxz=directory/'exec/feynman.cxz'
    if report is None:
        documents=list(yaml.safe_load_all(cxz.read_text()))
        report = analyze(plan, json.loads(top_path.read_text()), records, strategy.get('pqcd_reduction'),documents=documents)
    report['input_hashes'] = {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (plan_path, strategy_path, top_path,cxz)}
    target = directory/'exec/pqcd.reduction.json'
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    _register(target, hashlib.sha256(target.read_bytes()).hexdigest())
    return dict(status='ok', tool='pqcd_reduction', **report,
                artifacts={'pqcd_reduction': str(target)})
