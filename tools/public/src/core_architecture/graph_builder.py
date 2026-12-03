from __future__ import annotations

from copy import deepcopy


def substitute(node, bindings, indices):
    """Instantiate a fixed JSON expression; never evaluate model text as code."""
    if isinstance(node, dict):
        if set(node) == {'binding'}:
            return deepcopy(bindings[node['binding']])
        if set(node) == {'index'}:
            return {'index': indices[node['index']]}
        return {key: substitute(value, bindings, indices) for key, value in node.items()}
    if isinstance(node, list):
        return [substitute(value, bindings, indices) for value in node]
    return node


class GraphBuilder:
    """Compile graph templates; physical amplitudes belong to the fixed Math stage."""

    def __init__(self, rules: dict):
        self.rules = rules['rules']

    def build(self, spec: dict) -> dict:
        expressions = []
        for graph in spec['graphs']:
            factors = []
            for item in graph['vertices'] + [e for e in graph['edges'] if e['kind'] == 'internal']:
                rule = self.rules[item['rule_id']]
                bindings = deepcopy(item['bindings'])
                if item['rule_id'] == 'external_projector':
                    bindings['projector'] = deepcopy(spec['projectors'][bindings['projector']])
                if rule['kind'] == 'propagator' and 'momentum' in rule['bindings']:
                    # The amplitude handler resolves this reference from constraints.
                    # Candidate momenta remain in routing, never in the physical numerator.
                    bindings['momentum'] = {'op': 'InternalMomentum', 'edge_id': item['id']}
                factors.append({'source_id': item['id'], 'rule_id': item['rule_id'],
                                'expression': substitute(rule['expression'], bindings, item['indices'])})
            expressions.append({'graph_id': graph['id'], 'topology_id': graph['topology_id'],
                                'current_id': graph['current_id'], 'observables': graph['observables'],
                                'prefactor': graph['prefactor'], 'free_indices': graph['free_indices'],
                                'dummy_indices': sorted({name for item in graph['vertices'] +
                                    [e for e in graph['edges'] if e['kind'] == 'internal']
                                    for name in item['indices'].values()} - set(graph['free_indices'])),
                                'expression': {'op': 'TensorContractProduct', 'factors': factors},
                                'routing': deepcopy(graph['edges']),
                                'routing_status': 'candidate_not_derived'})
        return {'status': 'constructed', 'representation': 'indexed_graph_template_v2',
                'graphs': expressions, 'amplitudes_generated': False, 'coefficients_computed': False}
