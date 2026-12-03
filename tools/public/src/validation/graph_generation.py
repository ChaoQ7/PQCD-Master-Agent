"""Verify generated artifacts against their exact process and generator version."""
from core_architecture.graph_enumerator import GraphEnumerationError, enumerate_process


def generation_errors(spec):
    if 'graph_blueprint' in spec:
        return ['Retired graph_blueprint v1; supply graph_process with no edges']
    if 'graph_generation' not in spec and 'graph_process' not in spec:
        return []
    if 'graph_process' not in spec:
        return ['Generated graph provenance has no graph_process']
    try:
        expected = enumerate_process(spec['graph_process'])
    except (GraphEnumerationError, TypeError, KeyError) as exc:
        return [str(exc)]
    errors = []
    for key in ('graphs','fields'):
        if spec.get(key) != expected[key]:
            errors.append(key+' differ from deterministic enumeration of graph_process')
    metadata = {k:v for k,v in expected.items() if k not in ('graphs','fields')}
    if spec.get('graph_generation') != metadata:
        errors.append('Missing, stale or altered graph_generation metadata')
    if spec.get('momentum_basis') != spec['graph_process']['momentum_basis']:
        errors.append('Specification momentum basis differs from graph_process')
    return errors
