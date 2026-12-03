"""Exact LCDA term coefficients, keeping source labels distinct from DA names.

Enumerate source combinations before contraction. Strip declared scalar DA
factors, contract each combination separately, and store every result directly.
Physical-basis projection stays in stage four.
"""
import ast
from collections import Counter
from copy import deepcopy
from itertools import product

from symbolic.engine_api import scalar as sp
from symbolic.reporting.calculation_record import expression


def _op(name, *args):
    return dict(op=name, args=list(args))


def _names(value):
    if isinstance(value, str):
        try:
            return {n.id for n in ast.walk(ast.parse(value, mode='eval')) if isinstance(n, ast.Name)}
        except SyntaxError:
            return set()
    if isinstance(value, dict):
        return set().union(*(_names(v) for v in value.values()))
    if isinstance(value, (list, tuple)):
        return set().union(*(_names(v) for v in value))
    return set()


def _strip(tree, distributions):
    """Factor only declared DA atoms; signs, masses and decay constants stay."""
    if isinstance(tree, str) and _names(tree) & distributions:
        from symbolic.lcda_cq import compile_expression
        compiled = compile_expression(tree)
        if isinstance(compiled, str):
            raise ValueError('DA inside an unsupported scalar function: '+tree)
        tree = compiled
    if not isinstance(tree, dict):
        return (), deepcopy(tree)
    op = tree.get('op')
    if op == 'Symbol' and tree['name'] in distributions:
        return (tree['name'],), 1
    if op in ('Times', 'NCProduct'):
        parts = [_strip(a, distributions) for a in tree['args']]
        return tuple(sorted(x for names, _ in parts for x in names)), _op(op, *(a for _, a in parts))
    if op == 'Plus':
        parts = [_strip(a, distributions) for a in tree['args']]
        nonzero = [(names, a) for names, a in parts if a != 0]
        names = nonzero[0][0] if nonzero else ()
        if any(other != names for other, _ in nonzero):
            raise ValueError('A CQ term mixes different DA products; declare separate source terms')
        return names, _op(op, *(a for _, a in parts))
    if op == 'Transpose':
        names, bare = _strip(tree['args'][0], distributions)
        return names, _op(op, bare)
    if _names(tree) & distributions:
        raise ValueError('DA must multiply its CQ matrix linearly')
    return (), deepcopy(tree)


def _meson_terms(projector):
    from symbolic.lcda_cq import split_terms
    matrix = projector['matrix']
    sources = projector.get('cq_terms', [])
    count = len(sources) or (len(matrix['args']) if matrix.get('op') == 'Plus' else 1)
    # The outer sum is the declared source-term sum, even if one of its
    # individual Dirac structures contains another sum of the same length.
    matrices = matrix['args'] if count > 1 and matrix.get('op') == 'Plus' and len(matrix['args']) == count else split_terms(matrix, count)
    twists = projector.get('cq_twist_labels')
    if twists is None:
        saved = projector.get('twists', [])
        twists = ['twist-'+str(x) for x in saved] if len(saved) == count and all(type(x) is int for x in saved) else [None]*count
    if len(twists) != count:
        raise ValueError('CQ source term/twist label count mismatch')
    counts = Counter()
    terms = []
    for index, (twist, tree) in enumerate(zip(twists, matrices)):
        counts[twist] += 1
        label = twist+':'+str(counts[twist]) if twist else 'term:'+str(index+1)
        terms.append(dict(label=label, twist=twist, matrix=tree,
                          cq_expression=sources[index] if sources else None))
    return terms


class ComponentExpansion:
    """A fixed inventory of CQ combinations, never a tagged total expression."""
    def __init__(self, network):
        self.network = deepcopy(network)
        self.projectors = []
        factors = sorted((f for f in self.network['factors'] if f['rule_id'] in ('external_projector', 'baryon_projector')),
                         key=lambda f: (f['projector'].get('state') != 'initial', f['projector'].get('state', ''), f['id']))
        for factor in factors:
            p = factor['projector']
            baryon = factor['rule_id'] == 'baryon_projector'
            terms = p['matrix']['terms'] if baryon else _meson_terms(p)
            distributions = set(p.get('distribution_arguments', {}))
            distributions |= {name for name in _names([p.get('cq_terms', []), p.get('amplitude', 1)]) if name.startswith(('phi_', 'psi_'))}
            amplitude_names, amplitude = _strip(p.get('amplitude', 1), distributions)
            p['amplitude'] = amplitude
            choices, labels = [], set()
            for term in terms:
                label = term['label']
                if label in labels:
                    raise ValueError('Duplicate CQ source label: '+label)
                labels.add(label)
                if baryon:
                    first, pair = _strip(term['pair'], distributions)
                    second, external = _strip(term['external_matrix'], distributions)
                    names = tuple(sorted((*amplitude_names, *first, *second)))
                    bare = dict(term, pair=pair, external_matrix=external)
                    source = dict(cq_pair=term.get('cq_pair'), cq_spinor=term.get('cq_spinor'),
                                  auxiliary_rank=term['auxiliary_rank'], external_spinor=term['external_spinor'])
                else:
                    first, bare = _strip(term['matrix'], distributions)
                    names = tuple(sorted((*amplitude_names, *first)))
                    source = dict(cq_expression=term['cq_expression'])
                choices.append(dict(label=label, twist=label.rsplit(':', 1)[0] if baryon else term['twist'],
                                    distribution_names=names, source=source, bare=bare))
            if not choices:
                raise ValueError('Empty CQ source-term list')
            self.projectors.append(dict(factor_id=factor['id'], projector=factor['bindings']['projector'],
                state=p.get('state'), lcda=p.get('lcda', factor['bindings']['projector']),
                baryon=baryon, distribution_arguments=p.get('distribution_arguments', {}), choices=choices))
        # Construct this inventory before the first matrix is evaluated. Labels,
        # not DA values, distinguish equal, vanishing and cancelling structures.
        self.inventory = {
            'component_'+str(i): choices
            for i, choices in enumerate(product(*(p['choices'] for p in self.projectors)), 1)
        }

    def bind(self, read):
        self.weights = {
            key: sp.prod(read(name) for term in choices for name in term['distribution_names'])
            for key, choices in self.inventory.items()
        }

    def combinations(self):
        for key, choices in self.inventory.items():
            # Only projector dictionaries are changed. The graph's hard rules,
            # momentum routing, normalizations and Wick sign remain identical.
            selected = dict(self.network, factors=list(self.network['factors']))
            by_id = {p['factor_id']: (p, t) for p, t in zip(self.projectors, choices)}
            for i, factor in enumerate(selected['factors']):
                if factor['id'] not in by_id:
                    continue
                projector, term = by_id[factor['id']]
                p = dict(factor['projector'])
                p['matrix'] = (dict(p['matrix'], terms=[term['bare']])
                               if projector['baryon'] else term['bare'])
                selected['factors'][i] = dict(factor, projector=p)
            yield key, selected

    def finish(self, results):
        """Assemble saved component results; never extract from a total."""
        if set(results) != set(self.inventory):
            raise ValueError('LCDA component inventory does not reconstruct the graph: missing or extra results')
        parts, descriptions, records = {}, {}, []
        endpoints, names = {}, {}
        for key, choices in self.inventory.items():
            obj, record = results[key]
            records.append(record)
            selected_chains = {}
            for local_name, value in obj.get('open_spinor_coefficients', {}).items():
                desc = record['open_spinor_chains'][local_name]
                endpoint = (tuple(desc['free_component']), desc['left']['name'], desc['right']['name'])
                name = names.setdefault(endpoint, 'chain_'+str(len(names)+1))
                endpoints.setdefault(name, dict(desc, coefficient=None))
                selected_chains[name] = value
            coefficient = obj['expression']
            parts[key] = dict(distribution_product=self.weights[key], coefficient=coefficient,
                              open_spinor_coefficients=selected_chains)
            descriptions[key] = dict(selections=[dict(factor_id=p['factor_id'], projector=p['projector'],
                state=p['state'], lcda=p['lcda'], label=t['label'], twist=t['twist'],
                distribution_names=list(t['distribution_names']), source=t['source'])
                for p, t in zip(self.projectors, choices)],
                zero=all(x == 0 for x in coefficient) if isinstance(coefficient, sp.MatrixBase) else coefficient == 0)
        first_obj, first_record = results[next(iter(self.inventory))]
        prototype = first_obj['expression']
        zero = sp.zeros(*prototype.shape) if isinstance(prototype, sp.MatrixBase) else sp.S.Zero
        # A downstream total is a sum of the already computed rows. No global
        # rational normalization or reverse DA decomposition is performed.
        total = sum((p['distribution_product']*p['coefficient'] for p in parts.values()), zero)
        chains = {}
        for name in endpoints:
            example = next(p['open_spinor_coefficients'][name] for p in parts.values()
                           if name in p['open_spinor_coefficients'])
            empty = sp.zeros(*example.shape)
            for part in parts.values():
                part['open_spinor_coefficients'].setdefault(name, empty)
            chains[name] = sum((p['distribution_product']*p['open_spinor_coefficients'][name]
                                for p in parts.values()), empty)
        record = dict(first_record, open_spinor_chains=endpoints)
        record['external_spinors'] = {k: v for r in records for k, v in r.get('external_spinors', {}).items()}
        for name in chains:
            record['open_spinor_chains'][name]['coefficient'] = dict(
                representation='lcda_component_sum', component_ids=list(parts), open_chain=name)
        record['lcda_decomposition'] = dict(projector_order=[p['projector'] for p in self.projectors],
            distribution_arguments={p['state'] or p['projector']: p['distribution_arguments'] for p in self.projectors},
            components=descriptions, component_count=len(parts), reconstruction_residual=expression(zero),
            reconstruction_checked=True, reconstruction_method='complete_component_inventory_and_linear_assembly',
            computation_method='separate_cq_combinations', physical_basis_projected=False,
            convention='Each CQ combination is contracted and stored separately; I_g is the weighted sum of these rows. Coefficients include normalization, weak factors and denominators; external convolution remains unevaluated')
        return dict(expression=total, denominators=first_obj.get('denominators', []),
                    open_spinor_coefficients=chains, lcda_components=parts), record
