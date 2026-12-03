"""Two LCDA stages inside the amplitude tool, without Dirac reduction."""
from copy import deepcopy
from .baryon_projector import PROJECTOR_RULES, symbolic_terms


def symbolic_projectors(projectors):
    """Retain projector slots and normalization, hiding its entire DA matrix."""
    result = {}
    for key, projector in projectors.items():
        p = {k: deepcopy(v) for k, v in projector.items()
             if k not in ('matrix', 'amplitude', 'cq_terms')}
        p['matrix'] = symbolic_terms(projector,key) if projector.get('kind')=='baryon' else {'op': 'LCDAPlaceholder', 'name': 'M_' + key}
        p['amplitude'] = 1
        result[key] = p
    return result


def expand_network(network, projectors):
    """Substitute matrices at the original external ports; never rebuild a graph."""
    result = deepcopy(network)
    for f in result['factors']:
        if f['rule_id'] not in PROJECTOR_RULES:
            continue
        key = f['bindings']['projector']
        f['projector'] = deepcopy(projectors[key])
    result['metadata']['lcda_stage'] = 'expanded'
    return result


def symbolic_network(network):
    """Make the raw view of an existing indexed graph without changing its edges."""
    result = deepcopy(network)
    projectors = {f['bindings']['projector']: f['projector'] for f in result['factors']
                  if f['rule_id'] in PROJECTOR_RULES}
    symbols = symbolic_projectors(projectors)
    for f in result['factors']:
        if f['rule_id'] in PROJECTOR_RULES:
            f['projector'] = symbols[f['bindings']['projector']]
    result['metadata']['lcda_stage'] = 'symbolic'
    return result


def validate_pair(symbolic, expanded):
    """The second internal stage may change only projector definitions."""
    if len(symbolic) != len(expanded):
        raise ValueError('LCDA stages have different graph counts')
    for raw, concrete in zip(symbolic, expanded):
        check = deepcopy(concrete)
        check['metadata']['lcda_stage'] = 'symbolic'
        for before, after in zip(raw['factors'], check['factors']):
            if before['rule_id'] in PROJECTOR_RULES:
                after['projector'] = deepcopy(before['projector'])
        if raw != check:
            raise ValueError('LCDA expansion changed graph tensors or their index connections')
