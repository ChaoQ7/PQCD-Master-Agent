"""Plan and reuse exact Dirac contractions outside the contraction subroutine.

Operator numbers are never used as equivalence rules. A key retains the ordered
spin/Lorentz connections, chirality, propagators, full paired CQ basis and both
hard/LCDA contexts. Only separable colour, Wick and weak scalar weights leave
the key. Bosonic additive branches keep their colour and Lorentz factors paired.
"""
from copy import deepcopy
import hashlib
from itertools import product

from symbolic.engine_api import scalar as sp, algebra, NAME
from symbolic.reporting.calculation_record import expression
from .lcda_components import ComponentExpansion, _names
from .symbolic_tensor import color_factor, _nodes


def _freeze(value):
    if isinstance(value, dict):
        return tuple((k, _freeze(v)) for k, v in sorted(value.items()))
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(v) for v in value)
    if isinstance(value, sp.MatrixBase):
        return (value.shape, tuple(value))
    return value


def _without_colour(tree):
    from .tensor_reduction import COLOR_NODES
    if not isinstance(tree, dict):
        return tree
    if tree.get('op') in COLOR_NODES:
        return 1
    return {k: [_without_colour(a) for a in v] if k == 'args' else v
            for k, v in tree.items()}


def _is_one(tree):
    return tree == 1 or (isinstance(tree, dict) and tree.get('op') == 'Times'
                         and all(_is_one(a) for a in tree['args']))


def _signature(network, expansion, ctx, lcda_context):
    """Conservative exact key, independent of operator and dummy index names."""
    indices, factors = {}, []
    projectors = {p['factor_id']: p for p in expansion.projectors}
    for factor in network['factors']:
        tree = _without_colour(factor['expression'])
        ports = [(k, v) for k, v in factor['indices'].items()
                 if network['indices'][v] in ('spinor', 'lorentz')]
        if not ports and _is_one(tree):
            continue
        slots = []
        for port, original in sorted(ports):
            kind = network['indices'][original]
            if original not in indices:
                indices[original] = (kind, len(indices))
            slots.append((port, indices[original]))
        bindings = tuple((k, _freeze(ctx.binding(v)))
                         for k, v in sorted(factor.get('bindings', {}).items())
                         if k != 'projector')
        projector = None
        if factor['id'] in projectors:
            inventory = projectors[factor['id']]
            p = factor['projector']
            # CQ provenance prose and colour definitions do not define the
            # matrix operation. Paired terms and spinor labels do.
            definitions = {k: p.get(k) for k in (
                'normalization', 'amplitude', 'color_normalization',
                'symbol_aliases', 'matrix_definitions', 'reference_vectors')}
            definitions['color_normalization'] = p.get(
                'color_normalization', p.get('color', {}).get('normalization', '1'))
            terms = [{k: t[k] for k in ('label', 'twist', 'bare')}
                     for t in inventory['choices']]
            for term in terms:
                if isinstance(term['bare'], dict):
                    term['bare'] = {k: v for k, v in term['bare'].items()
                                    if k not in ('cq_pair', 'cq_spinor')}
            used = _names([definitions, terms])
            scalar_values = tuple((name, lcda_context.names.get(name, sp.Symbol(name)))
                                  for name in sorted(used))
            projector = (factor['bindings']['projector'], _freeze(definitions),
                         _freeze(terms), scalar_values)
        scalar_values = tuple((name, ctx.names.get(name, sp.Symbol(name)))
                              for name in sorted(_names(tree)))
        factors.append((factor['rule_id'], tuple(slots), _freeze(tree), bindings,
                        scalar_values, projector))
    vectors = lambda context: tuple((k, tuple(v)) for k, v in sorted(context.vectors.items()))
    return (NAME, algebra.GetBackend(), tuple(factors),
            tuple(network['free_indices'].items()), vectors(ctx), vectors(lcda_context))


def _branches(network):
    from .tensor_reduction import monomials
    choices = [monomials(f['expression']) for f in network['factors']]
    for number, selected in enumerate(product(*(range(len(t)) for t in choices)), 1):
        factors, terms = [], {}
        for factor, options, index in zip(network['factors'], choices, selected):
            tree = options[index]
            factors.append(dict(factor, expression=tree,
                rule_id='expanded_boson_tensor' if factor['rule_id'] == 'four_gluon' else factor['rule_id']))
            if len(options) > 1:
                terms[factor['id']] = dict(term=index+1, expression=deepcopy(tree))
        yield number, dict(network, factors=factors), terms


def _neutral(branch, ctx):
    weight = sp.Integer(branch['sign'])*ctx.read(branch['metadata'].get('graph_prefactor', '1'))
    factors = []
    for factor in branch['factors']:
        # Strip only the scalar coefficient form declared by the producer.
        # Arbitrary custom tensors remain in the key and contraction unchanged.
        if (factor['id'] == 'weak_coefficient' and not factor['indices']
                and factor['expression'] == {'binding': 'value'}):
            weight *= ctx.binding(factor['bindings']['value'])
            factors.append(dict(factor, expression=1, bindings={}))
        else:
            factors.append(factor)
    return dict(branch, sign=1, factors=factors,
                metadata=dict(branch['metadata'], graph_prefactor='1')), weight


def _denominators(network, ctx):
    values = []
    for factor in network['factors']:
        for node in _nodes(factor['expression'], 'FeynmanDenominator'):
            def bound(n):
                return ctx.binding(factor['bindings'][n['binding']]) if isinstance(n, dict) and 'binding' in n else sp.Integer(n)
            p, m, epsilon = map(bound, node['args'])
            values.append(algebra.PropagatorDenominator(p, m)+sp.I*epsilon)
    return values


class HardTensorReuse:
    """One invocation-local inventory/cache shared by the stage-three parent."""
    def __init__(self, storage=None):
        self.families = {}
        self.storage = storage
        self.graphs = 0
        self.requests = 0
        self.hits = 0
        self.zero_branches = 0

    def prepare(self, network, ctx, lcda_context):
        from .tensor_reduction import _normalization_factors
        expansion = ComponentExpansion(network)
        expansion.bind(lcda_context.read)
        first = next(expansion.combinations())[1]
        ledger, _ = _normalization_factors(first, ctx, lcda_context)
        branches = []
        gid = network['metadata']['graph_id']
        for number, branch, terms in _branches(network):
            colour = ctx.read(str(color_factor(branch)))
            ledger['color_branches'].append(dict(branch_id=number,
                color_factor=expression(colour), zero=colour == 0, rule_terms=terms))
            neutral, scalar = _neutral(branch, ctx)
            family = None
            if colour != 0:
                candidate = ComponentExpansion(neutral)
                key = _signature(neutral, candidate, ctx, lcda_context)
                if key not in self.families:
                    kernel_id = 'hard_'+hashlib.sha256(repr(key).encode()).hexdigest()[:20]
                    self.families[key] = dict(id=kernel_id, graph_id=gid, branch_id=number,
                        network=neutral, expansion=candidate, ctx=ctx, lcda_context=lcda_context,
                        result=None, references=0)
                family = self.families[key]
                family['references'] += 1
                self.requests += 1
            else:
                self.zero_branches += 1
            branches.append(dict(number=number, graph=branch, family=family, weight=scalar*colour))
        self.graphs += 1
        return dict(network=network, ctx=ctx, lcda_context=lcda_context,
                    expansion=expansion, branches=branches, ledger=ledger)

    def _calculate(self, family, progress):
        from .tensor_reduction import _reduce_network
        results = {}
        # The existing child accepts its graph-local cache. Unit colour is
        # supplied here; the original branch colour is reapplied by the parent.
        cache = {'colors': {1: sp.S.One}}
        expansion = family['expansion']
        for i, (key, selected) in enumerate(expansion.combinations()):
            if progress:
                progress(i, len(expansion.inventory), key)
            results[key] = _reduce_network(selected, family['ctx'], family['lcda_context'], cache=cache)
        family['result'] = results
        if progress:
            progress(len(results), len(results), None)

    def reduce(self, job, *, progress=None):
        network, ctx, expansion = job['network'], job['ctx'], job['expansion']
        sources = []
        for branch in job['branches']:
            family = branch['family']
            reused = family is not None and (family['result'] is not None or family.get('stored', False))
            if family is not None:
                if reused:
                    self.hits += 1
                    if family['result'] is None:
                        family['result'] = self.storage.load_kernel(family['id'])
                else:
                    self._calculate(family, progress)
                    if self.storage is not None:
                        self.storage.kernel(family)
                        family['stored'] = True
            sources.append(dict(branch_id=branch['number'], kernel_id=family['id'] if family else None,
                representative_graph=family['graph_id'] if family else None,
                representative_branch=family['branch_id'] if family else None,
                reused=reused, zero_colour=family is None, weight=expression(branch['weight'])))
        denominators = _denominators(network, ctx)
        free = list(network['free_indices'])
        empty = (sp.zeros(4**max(1, len(free)-1), 1 if len(free) == 1 else 4)
                 if free else sp.S.Zero)
        results = {}
        for key, choices in expansion.inventory.items():
            total, matrices, endpoints, prototype = empty, {}, {}, None
            for branch in job['branches']:
                family = branch['family']
                if family is None:
                    continue
                obj, record = family['result'][key]
                prototype = record if prototype is None else prototype
                weight = branch['weight']
                total += weight*obj['expression']
                # Union by physical spinor endpoints, not representative-local
                # chain numbers: different bosonic branches may order them differently.
                for name, matrix in obj['open_spinor_coefficients'].items():
                    desc = record['open_spinor_chains'][name]
                    endpoint = (tuple(desc['free_component']), desc['left']['name'], desc['right']['name'])
                    matrices[endpoint] = matrices.get(endpoint, sp.zeros(*matrix.shape))+weight*matrix
                    endpoints[endpoint] = desc
            record = dict(prototype or {}, normalization=job['ledger'],
                free_indices=free, free_shape=[4]*len(free),
                internal_momenta=network['metadata'].get('internal_momenta', {}),
                routing_residuals=network['metadata'].get('routing_residuals', {}),
                reduction_conventions=ctx.conventions,
                hard_tensor_reuse=dict(method='ordered_tensor_scalar_weight_separation', branches=sources))
            selected = {p['factor_id']: t['bare'] for p, t in zip(expansion.projectors, choices) if p['baryon']}
            from .tensor_reduction import layout
            record['matrix_order'] = layout(network, selected)
            chains, descriptors = {}, {}
            for i, (endpoint, matrix) in enumerate(matrices.items(), 1):
                name = 'chain_'+str(i)
                chains[name] = matrix
                descriptors[name] = dict(endpoints[endpoint], coefficient=None)
            record['open_spinor_chains'] = descriptors
            record.setdefault('external_spinors', {})
            record.setdefault('formal_vector_components', deepcopy(ctx.vector_definitions))
            ctx.spinors.update(record['external_spinors'])
            results[key] = (dict(expression=total, denominators=denominators,
                                 open_spinor_coefficients=chains), record)
        objects, record = expansion.finish(results)
        record['tensor_contraction'] = network
        record['hard_tensor_reuse'] = dict(method='ordered_tensor_scalar_weight_separation', branches=sources)
        return objects, record

    def release(self, job):
        """Retain references, not every contracted family, after a graph flush."""
        if self.storage is not None:
            for branch in job['branches']:
                if branch['family'] is not None:
                    branch['family']['result'] = None

    def summary(self):
        return dict(schema='pqcd.hard_tensor_reuse.v1', graph_count=self.graphs,
            nonzero_branch_requests=self.requests, unique_hard_tensors=len(self.families),
            reusable_branch_requests=self.requests-len(self.families),
            independent_cq_contractions=sum(len(f['expansion'].inventory) for f in self.families.values()),
            reused_branches=self.hits, zero_colour_branches=self.zero_branches,
            scope='Exact ordered tensors and contexts; no operator-name, Fierz or endpoint-reflection assumption')
