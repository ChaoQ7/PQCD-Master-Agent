from __future__ import annotations

from collections import Counter


def _unresolved_expression_errors(node, location):
    errors = []
    if isinstance(node, dict):
        if node.get('op') == 'InternalMomentum':
            errors.append(f'{location}: unresolved internal momentum reference')
        if set(node) == {'binding'}:
            errors.append(f'{location}: uninstantiated binding placeholder')
        for key, child in node.items():
            errors.extend(_unresolved_expression_errors(child, f'{location}.{key}'))
    elif isinstance(node, list):
        for index, child in enumerate(node):
            errors.extend(_unresolved_expression_errors(child, f'{location}[{index}]'))
    return errors


def amplitude_errors(result: dict, spec: dict, fixed_rules: dict) -> list[str]:
    """Check schema-valid amplitude structure and provenance, not physical truth."""
    errors = []
    if result['unresolved']:
        errors.append('amplitude: unresolved items remain')
    graphs = {graph['id']: graph for graph in spec['graphs']}
    counts = Counter(amplitude['graph_id'] for amplitude in result['amplitudes'])
    if set(counts) != set(graphs) or any(count != 1 for count in counts.values()):
        errors.append('amplitude: graph IDs must cover every approved graph exactly once')

    rules = fixed_rules['rules']
    known_basis = set(spec['momentum_basis'])
    convention_id = spec['convention_lock']['id']
    for amplitude in result['amplitudes']:
        graph_id = amplitude['graph_id']
        if graph_id not in graphs:
            continue
        graph = graphs[graph_id]
        location = f'amplitudes.{graph_id}'
        errors.extend(_unresolved_expression_errors(amplitude['expression'], location + '.expression'))

        internal_edges = [edge for edge in graph['edges'] if edge['kind'] == 'internal']
        solution = amplitude['momentum_solution']
        momenta = solution['internal_momenta']
        if set(momenta) != {edge['id'] for edge in internal_edges}:
            errors.append(f'{location}.momentum_solution: internal edge coverage differs from the graph')
        loops = solution['loop_momenta']
        if len(loops) != len(set(loops)) or set(loops) & known_basis:
            errors.append(f'{location}.momentum_solution: loop momenta must be distinct and independent of declared basis names')
        allowed_basis = known_basis | set(loops)
        for edge_id, momentum in momenta.items():
            if not set(momentum) <= allowed_basis:
                errors.append(f'{location}.momentum_solution.{edge_id}: undeclared momentum basis')

        factors = graph['vertices'] + internal_edges
        sources = {factor['id']: factor['rule_id'] for factor in factors}
        if len(sources) != len(factors):
            errors.append(f'{location}: construction factor source IDs are ambiguous')
        covered = set()
        for index, match in enumerate(amplitude['rule_matches']):
            match_location = f'{location}.rule_matches[{index}]'
            rule_id = match['rule_id']
            if rule_id not in rules:
                errors.append(f'{match_location}: unknown fixed rule {rule_id}')
            if match['convention_id'] != convention_id:
                errors.append(f'{match_location}: convention ID differs from the approved specification')
            for source_id in match['source_ids']:
                if source_id not in sources or sources[source_id] != rule_id:
                    errors.append(f'{match_location}: source {source_id} does not match rule {rule_id}')
                else:
                    covered.add(source_id)
        if covered != set(sources):
            errors.append(f'{location}.rule_matches: construction factors are not fully covered')
    return errors
