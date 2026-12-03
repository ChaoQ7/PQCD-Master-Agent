from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from pathlib import Path

from utils.contracts import add_momentum, schema_errors
from utils.io_utils import write_json


EXPRESSION_OPS = {'Times', 'Plus', 'Power', 'Symbol', 'Gamma', 'Gamma5', 'Sigma', 'SigmaGamma5',
                  'Generator', 'ColorDelta', 'AdjointDelta', 'Metric', 'Slash',
                  'AxialGamma', 'StructureConstant', 'MomentumComponent', 'Identity', 'NCProduct', 'ExternalProjector', 'BaryonProjector', 'DiracNumerator', 'FeynmanDenominator', 'DipoleMatrix','ChiralSigma','ExternalPolarization','Transpose','ChargeConjugationMatrix'}


def template_errors(node, bindings, indices):
    if isinstance(node, dict):
        if set(node) == {'binding'}:
            return [] if node['binding'] in bindings else ['unknown binding placeholder']
        if set(node) == {'index'}:
            return [] if node['index'] in indices else ['unknown index placeholder']
        if not isinstance(node.get('op'), str) or node['op'] not in EXPRESSION_OPS:
            return ['unregistered expression operation']
        if node['op'] == 'Symbol':
            return [] if isinstance(node.get('name'), str) and node['name'] else ['invalid symbol']
        if not isinstance(node.get('args'), list):
            return ['expression args must be an array']
        return [e for child in node['args'] for e in template_errors(child, bindings, indices)]
    if isinstance(node, list):
        return [e for child in node for e in template_errors(child, bindings, indices)]
    return [] if type(node) in (int, float, str) else ['invalid expression leaf']


class SpecificationValidator:
    """SCHECK validates graph inputs; derived routing is an AMPLITUDE output."""

    def __init__(self, schema: dict, rules: dict):
        self.schema = schema
        self.rules = rules.get('rules', {}) if isinstance(rules, dict) else {}

    def validate(self, spec: dict, destination: Path | None = None, *, amplitude_only=False) -> dict:
        checks = []
        deferred = []

        def check(kind, location, passed, evidence):
            checks.append({'kind': kind, 'location': location,
                           'status': 'pass' if passed else 'fail',
                           'executed': True, 'evidence': evidence})

        registry_errors = []
        if not isinstance(self.rules, dict) or not self.rules:
            registry_errors.append('rules must be a nonempty object')
        else:
            for name, rule in self.rules.items():
                if not isinstance(rule, dict) or not isinstance(rule.get('kind'), str) or rule['kind'] not in {'vertex', 'propagator'} or not isinstance(rule.get('bindings'), list) or not isinstance(rule.get('indices'), dict):
                    registry_errors.append(f'{name}: invalid rule signature')
                    continue
                if not all(isinstance(b, str) for b in rule['bindings']) or not all(t in {'spinor', 'fundamental', 'adjoint', 'lorentz'} for t in rule['indices'].values()):
                    registry_errors.append(f'{name}: invalid binding/index signature')
                    continue
                registry_errors.extend(f'{name}: {e}' for e in template_errors(rule.get('expression'), rule['bindings'], rule['indices']))
        check('rule_registry', 'fixed_rules', not registry_errors, registry_errors)
        schema = self.schema
        if amplitude_only:
            schema = deepcopy(schema)
            schema['required'] = ['graphs', 'fields', 'momentum_basis', 'projectors', 'unresolved']
            schema['properties']['graphs']['items']['required'].remove('observables')
        errors = schema_errors(spec, schema)
        check('schema', '$', not errors, errors or ['schema pqcd.channel.v2'])
        if not errors and not registry_errors:
            if not amplitude_only:
                from validation.graph_generation import generation_errors
                generation = generation_errors(spec)
                check('graph_generation_provenance', '$', not generation, generation)
            check('unresolved_inputs', 'unresolved', not spec['unresolved'], spec['unresolved'])
            for name, projector in spec['projectors'].items():
                expression_errors = [e for key in ('matrix', 'normalization', 'amplitude')
                                     for e in template_errors(projector[key], [], [])]
                check('projector_expression', f'projectors.{name}', not expression_errors, expression_errors)
            graph_ids = [g['id'] for g in spec['graphs']]
            check('unique_ids', 'graphs', len(graph_ids) == len(set(graph_ids)), graph_ids)
            for graph in spec['graphs']:
                loc = f'graphs.{graph["id"]}'
                vertices = {v['id']: v for v in graph['vertices']}
                edge_ids = [e['id'] for e in graph['edges']]
                check('unique_ids', loc, len(vertices) == len(graph['vertices']) and
                      len(edge_ids) == len(set(edge_ids)), {'vertices': list(vertices), 'edges': edge_ids})
                incidence = {name: {} for name in vertices}
                unknown_momenta = defaultdict(list)
                neighbors = defaultdict(set)
                counts, types = Counter(), defaultdict(set)
                factors = list(graph['vertices']) + [e for e in graph['edges'] if e['kind'] == 'internal']
                source_ids = [factor['id'] for factor in factors]
                check('construction_source_ids', loc, len(source_ids) == len(set(source_ids)), source_ids)
                for factor in factors:
                    fid = loc + '.' + factor['id']
                    rule = self.rules.get(factor['rule_id'])
                    if rule is None:
                        check('registered_rule', fid, False, factor['rule_id'])
                        continue
                    expected_kind = 'propagator' if factor in graph['edges'] else 'vertex'
                    check('rule_kind', fid, rule['kind'] == expected_kind, rule['kind'])
                    required_bindings = set(rule['bindings'])
                    supplied_bindings = set(factor['bindings'])
                    if expected_kind == 'propagator' and 'momentum' in required_bindings:
                        required_bindings.discard('momentum')
                        supplied_bindings.discard('momentum')
                    check('rule_bindings', fid, supplied_bindings == required_bindings,
                          {'required': sorted(required_bindings), 'supplied': list(factor['bindings']),
                           'internal_momentum': 'resolved_by_amplitude'})
                    check('rule_indices', fid, set(factor['indices']) == set(rule['indices']) - set(rule.get('local_indices', [])),
                          {'required': rule['indices'], 'supplied': factor['indices']})
                    if factor['rule_id'] == 'external_projector':
                        projector = factor['bindings'].get('projector')
                        check('projector_reference', fid, isinstance(projector, str) and projector in spec['projectors'], projector)
                    for slot, name in factor['indices'].items():
                        counts[name] += 1
                        types[name].add(rule['indices'].get(slot, 'unknown'))
                free = graph['free_indices']
                all_names = set(counts) | set(free)
                for name in sorted(all_names):
                    expected = 1 if name in free else 2
                    check('index_closure', loc + '.' + name,
                          counts[name] == expected and len(types[name]) == 1 and
                          (name not in free or types[name] == {free[name]}),
                          {'count': counts[name], 'expected': expected, 'types': sorted(types[name])})
                for edge in graph['edges']:
                    check('particle_reference', loc + '.' + edge['id'],
                          edge['particle'] in spec['fields'], edge['particle'])
                    check('fermion_flow_declaration', loc + '.' + edge['id'],
                          edge['fermion_flow'] != 'unresolved', edge['fermion_flow'])
                    src, dst = edge['from'], edge['to']
                    valid = src in vertices and dst in vertices and src != dst
                    check('edge_endpoints', loc + '.' + edge['id'], valid, [src, dst])
                    if not valid:
                        continue
                    neighbors[src].add(dst)
                    neighbors[dst].add(src)
                    if 'momentum' in edge:
                        try:
                            add_momentum(incidence[src], edge['momentum'], -1)
                            add_momentum(incidence[dst], edge['momentum'], 1)
                        except (ValueError, ZeroDivisionError):
                            check('momentum_encoding', loc + '.' + edge['id'], False, edge['momentum'])
                        check('momentum_basis', loc + '.' + edge['id'],
                              set(edge['momentum']) <= set(spec['momentum_basis']), list(edge['momentum']))
                    else:
                        check('external_momentum_input', loc + '.' + edge['id'],
                              edge['kind'] == 'internal', 'Only internal routing may be omitted')
                        unknown_momenta[src].append(edge['id'])
                        unknown_momenta[dst].append(edge['id'])
                    # A propagator's endpoint indices must attach to its declared vertices.
                    src_indices = set(vertices[src]['indices'].values())
                    dst_indices = set(vertices[dst]['indices'].values())
                    if edge['kind'] == 'internal':
                        candidate_matches = ('momentum' not in edge['bindings'] or
                                             ('momentum' in edge and
                                              edge['bindings']['momentum'] == edge['momentum']))
                        check('propagator_binding', loc + '.' + edge['id'],
                              candidate_matches and
                              isinstance(edge['bindings'].get('i0'), str) and edge['bindings']['i0'] in {'+i0', '-i0'} and
                              isinstance(edge['bindings'].get('mass'), str), edge['bindings'])
                        edge_indices = set(edge['indices'].values())
                        attached = bool(edge_indices & src_indices) and bool(edge_indices & dst_indices)
                        attached = attached and edge_indices <= src_indices | dst_indices
                    else:
                        attached = bool(src_indices & dst_indices)
                    check('edge_index_attachment', loc + '.' + edge['id'], attached,
                          {'from': sorted(src_indices), 'to': sorted(dst_indices)})
                for name, vertex in vertices.items():
                    try:
                        add_momentum(incidence[name], vertex['injection'])
                        residue = {k: str(v) for k, v in incidence[name].items()}
                        if unknown_momenta[name]:
                            deferred.append({'kind': 'vertex_momentum', 'location': loc + '.' + name,
                                             'executed': False, 'responsible_stage': 'amplitude',
                                             'unknown_edges': unknown_momenta[name],
                                             'reason': 'Internal momenta must be solved from graph/phase rules'})
                        else:
                            check('vertex_candidate_momentum', loc + '.' + name,
                                  not residue, {'residual': residue})
                        check('momentum_basis', loc + '.' + name,
                              set(vertex['injection']) <= set(spec['momentum_basis']), list(vertex['injection']))
                    except (ValueError, ZeroDivisionError):
                        check('momentum_encoding', loc + '.' + name, False, vertex['injection'])
                reached, pending = set(), [next(iter(vertices))]
                while pending:
                    node = pending.pop()
                    if node not in reached:
                        reached.add(node)
                        pending.extend(neighbors[node] - reached)
                check('connected_graph', loc, reached == set(vertices), sorted(reached))
                if not amplitude_only:
                    check('observable_reference', loc, set(graph['observables']) <= set(spec['observables']), graph['observables'])
        result = {'status': 'pass' if all(c['status'] == 'pass' for c in checks) else 'fail',
                  'checks': checks,
                  'deferred_checks': deferred,
                  'coverage': ['schema', 'graph_references', 'typed_index_counts', 'available_candidate_momenta'],
                  'not_checked': ['physical_charge_and_flavor', 'on_shell_scalar_products',
                                  'graph_enumeration_completeness', 'projector_physics', 'power_counting',
                                  'lcda_phase_to_routing', 'fermion_permutation_sign', 'amplitude_construction'],
                  'note': 'SCHECK pass concerns graph inputs only. AMPLITUDE must derive routing and record its evidence before algebra.'}
        if destination:
            write_json(destination, result)
        return result
