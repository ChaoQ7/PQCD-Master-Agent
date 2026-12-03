"""Explicit, reusable kinematic rules; no global assumptions or backend changes.

The five public factories capture a configuration and return a callable.
Momentum keys are independent columns created by fv. Invariant rules act on
scalar expressions, explicit matrices and coefficients of abstract Dirac words.
They do not choose an energy branch or impose external-state Dirac equations.
"""
from dataclasses import dataclass
from functools import cached_property, lru_cache
from collections.abc import Mapping

import sympy as sp

from .fourvectors import _validate_mass
from .lorentz import LorentzProduct, _column, _name

_BINDERS = (sp.Integral, sp.Sum, sp.Product, sp.Derivative, sp.Lambda)


def _momentum(value):
    value = _column(value)
    if _name(value) is None:
        raise ValueError('Configuration keys must be named four-momenta created by fv')
    return value


def _scalar(value):
    value = sp.sympify(value)
    if (not isinstance(value, sp.Expr) or value.is_commutative is not True
            or value.is_finite is False):
        raise ValueError('Expected a finite commutative scalar')
    return value


def _items(config):
    if not isinstance(config, Mapping):
        raise TypeError('Configuration must be a mapping')
    return tuple(config.items())


def _resolved(replacements):
    """Resolve acyclic scalar substitutions, keeping application simultaneous."""
    pending = dict(replacements)
    resolved = {}
    while pending:
        ready = [key for key, value in pending.items()
                 if not (value.free_symbols & pending.keys())]
        if not ready:
            raise ValueError('Cyclic or self-referential substitution rules')
        for key in ready:
            resolved[key] = pending.pop(key).xreplace(resolved)
        pending = {key: value.xreplace(resolved) for key, value in pending.items()}
    return resolved


def _map(expression, operation):
    if isinstance(expression, sp.MatrixBase):
        return sp.ImmutableMatrix(expression.applyfunc(lambda x: _map(x, operation)))
    from .spinors import SpinorChain, map_chain_coefficients
    if isinstance(expression, sp.Basic) and expression.has(SpinorChain):
        return map_chain_coefficients(expression, operation)
    from .general import DiracExpression, simplify
    if isinstance(expression, DiracExpression):
        # Reduce Clifford words, but do not silently sum component slots.
        expression = simplify(expression, contract=False)
        return DiracExpression(*((operation(c), w) for c, w in expression.args))
    return operation(_scalar(expression))


def _substitute(expression, replacements):
    from .general import normalize
    expression = sp.sympify(expression)
    protected = {node: sp.Dummy() for node in sp.preorder_traversal(expression)
                 if isinstance(node, _BINDERS)}
    expression = expression.xreplace(protected).xreplace(replacements)
    result = _map(expression, lambda value: sp.factor(normalize(value)))
    return result.xreplace({v: k for k, v in protected.items()})


@dataclass(frozen=True)
class _MassRules:
    masses: tuple
    values: tuple

    def __call__(self, expression):
        return _substitute(expression, dict(self.values))

    def mass(self, momentum):
        """Look up a registered mass, including configured mass substitutions."""
        momentum = _momentum(momentum)
        try:
            return dict(self.masses)[momentum].xreplace(dict(self.values))
        except KeyError:
            raise ValueError('No mass registered for this momentum') from None


def MassSimplify(masses, *, values=None):
    """Register {momentum: mass}; optionally substitute {mass_symbol: value}.

    The returned callable changes only the explicitly configured mass symbols.
    Its mass(momentum) method can supply the mass argument of U/V. Merely
    registering a mass never imposes a mass shell or changes a four-momentum.
    """
    masses = tuple((_momentum(p), _validate_mass(m)) for p, m in _items(masses))
    values = tuple(_items({} if values is None else values))
    if any(not isinstance(key, sp.Symbol) for key, _ in values):
        raise ValueError('Mass substitutions must have scalar Symbol keys')
    replacements = _resolved({key: _validate_mass(value) for key, value in values})
    components = {c for p, _ in masses for c in p}
    if components & replacements.keys():
        raise ValueError('Mass substitutions cannot replace momentum components')
    for _, mass in masses:
        if mass.free_symbols & components:
            raise ValueError('Mass parameters must be independent of momentum components')
        _validate_mass(mass.xreplace(replacements))
    return _MassRules(masses, tuple(replacements.items()))


@dataclass(frozen=True)
class _InvariantRules:
    kind: str
    products: tuple

    @cached_property
    def components(self):
        return tuple(sorted({c for p, q, _ in self.products for v in (p, q) for c in v},
                            key=sp.default_sort_key))

    @cached_property
    def basis(self):
        if not self.products:
            return None
        equations = [LorentzProduct(p, q).doit() - value for p, q, value in self.products]
        return sp.groebner(equations, *self.components, order='lex', domain=sp.EX)

    def __call__(self, expression):
        from .general import EpsilonProduct, VectorComponent, scalar_product
        known = {LorentzProduct(p, q): value for p, q, value in self.products}
        opaque_types = (LorentzProduct, EpsilonProduct, VectorComponent, *_BINDERS)

        def remainder(value):
            if not self.components or not (value.free_symbols & set(self.components)):
                return value
            # Tensor arguments are momentum data, not polynomial indeterminates.
            opaque = {atom: sp.Dummy() for atom in sp.preorder_traversal(value)
                      if isinstance(atom, opaque_types)}
            masked = value.xreplace(opaque)
            if not (masked.free_symbols & set(self.components)):
                return value
            numerator, denominator = sp.fraction(sp.together(masked))
            try:
                numerator = sp.Poly(numerator, *self.components, domain=sp.EX)
                denominator = sp.Poly(denominator, *self.components, domain=sp.EX)
            except sp.PolynomialError:
                return value
            reduced_denominator = self.basis.reduce(denominator.as_expr())[1]
            if reduced_denominator == 0:
                raise ValueError('Kinematic conditions set an expression denominator to zero')
            result = self.basis.reduce(numerator.as_expr())[1] / reduced_denominator
            return sp.factor(result).xreplace({v: k for k, v in opaque.items()})

        @lru_cache(maxsize=None)
        def visit(value):
            if isinstance(value, LorentzProduct):
                return sp.factor(scalar_product(*value.args).xreplace(known))
            if isinstance(value, opaque_types):
                return value
            if value.is_Atom:
                return value
            if isinstance(value, sp.MatrixBase):
                return value
            updated = value.func(*(visit(a) for a in value.args))
            if updated.has(sp.zoo, sp.nan):
                raise ValueError('Kinematic conditions make the expression singular')
            return remainder(updated)

        def reduce_scalar(value):
            # Recover metric invariants before component elimination. This
            # lets separately configured shell and inner-product callables
            # compose on helicity traces without losing the invariant form.
            if value.free_symbols & set(self.components) and not value.has(*opaque_types):
                from .lorentz import vector_form
                try:
                    value = vector_form(value)
                except ValueError:
                    # Free components/non-invariant polynomials are still
                    # valid inputs and are reduced by the component ideal.
                    pass
            return sp.factor(visit(value))

        return _map(expression, reduce_scalar)


def _invariants(kind, products):
    known = {}
    vectors = set()
    for p, q, value in products:
        p, q, value = _momentum(p), _momentum(q), _scalar(value)
        key = LorentzProduct(p, q)
        if key in known and sp.simplify(known[key] - value) != 0:
            raise ValueError('Conflicting assignments for the same symmetric scalar product')
        known[key] = value
        vectors.update((p, q))
    components = {c for p in vectors for c in p}
    if any(value.free_symbols & components for value in known.values()):
        raise ValueError('Invariant values must use independent scalar parameters, not momentum components')
    return _InvariantRules(kind, tuple((*key.args, value) for key, value in known.items()))


def OnShellSimplify(masses):
    """Configure {momentum: mass}, explicitly putting only these momenta on shell.

    Mass zero denotes a massless on-shell momentum. Expanded polynomial and
    rational component expressions are reduced without selecting an energy
    sign; scalar roots/functions are processed through their arguments.
    """
    return _invariants('on_shell', [(p, p, _validate_mass(m)**2) for p, m in _items(masses)])


def ScalarProductSimplify(products):
    """Configure {(p, q): invariant}; symmetric pairs denote the same inner product."""
    rows = []
    for pair, value in _items(products):
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise ValueError('Scalar-product keys must be (momentum, momentum) pairs')
        rows.append((*pair, value))
    return _invariants('scalar_product', rows)


@dataclass(frozen=True)
class _MomentumRules:
    replacements: tuple

    def __call__(self, expression):
        return _substitute(expression, dict(self.replacements))


def MomentumSimplify(replacements):
    """Configure {momentum_to_eliminate: replacement_column}.

    Choose the dependent momenta explicitly; no direction is inferred from a
    conservation equation. Acyclic chains are resolved once at configuration
    time. Values may be momentum combinations or explicit component columns.
    """
    components = {}
    for p, value in _items(replacements):
        p, value = _momentum(p), _column(value)
        for entry in value:
            _scalar(entry)
        components.update(zip(p, value))
    return _MomentumRules(tuple(_resolved(components).items()))


_NO_EXPRESSION = object()


@dataclass(frozen=True)
class _CheckRules:
    configurations: tuple

    def __call__(self, expression=_NO_EXPRESSION):
        """Return an algebraic consistency report, or check and pass an expression."""
        from .general import scalar_product
        substitutions = {}
        conditions = []
        unresolved = []

        def assess(residual):
            residual = sp.simplify(residual)
            if residual == 0 or residual.is_zero is True:
                return
            if residual.is_zero is False:
                raise ValueError('Conflicting kinematic conditions: ' + str(residual))
            condition = sp.Eq(residual, 0, evaluate=False)
            if condition not in unresolved:
                unresolved.append(condition)

        def add_substitutions(pairs):
            for key, value in pairs:
                if key in substitutions:
                    conditions.append(substitutions[key] - value)
                else:
                    substitutions[key] = value

        masses = {}
        products = []
        for config in self.configurations:
            if isinstance(config, _MassRules):
                add_substitutions(config.values)
                for p, m in config.masses:
                    if p in masses:
                        conditions.append(masses[p] - m)
                    else:
                        masses[p] = m
            elif isinstance(config, _MomentumRules):
                add_substitutions(config.replacements)
            else:
                products.extend(config.products)
        # Compare registered masses even if mass registration follows on-shell rules.
        for config in self.configurations:
            if isinstance(config, _InvariantRules) and config.kind == 'on_shell':
                for p, _, square in config.products:
                    if p in masses:
                        conditions.append(masses[p]**2 - square)
        substitutions = _resolved(substitutions)
        for mass in masses.values():
            _validate_mass(mass.xreplace(substitutions))
        for residual in conditions:
            assess(residual.xreplace(substitutions))

        # Linear elimination in Lorentz invariants, with no division by a
        # coefficient unless its nonzero status is established. Uncertain
        # parameter relations are reported, never silently asserted true.
        pivots = {}
        assumptions = []
        for p, q, value in products:
            left = scalar_product(p.xreplace(substitutions), q.xreplace(substitutions))
            left = left.replace(
                lambda x: isinstance(x, LorentzProduct) and any(_name(v) is None for v in x.args),
                lambda x: x.doit())
            residual = sp.expand(left - value.xreplace(substitutions))
            assumptions.append(sp.Eq(left, value.xreplace(substitutions), evaluate=False))
            for pivot, replacement in pivots.items():
                residual = sp.expand(residual.xreplace({pivot: replacement}))
            invariants = sorted(residual.atoms(LorentzProduct), key=sp.default_sort_key)
            selected = next((v for v in invariants
                             if residual.coeff(v).is_zero is False
                             and not residual.coeff(v).has(LorentzProduct)), None)
            if selected is not None:
                coefficient = residual.coeff(selected)
                replacement = sp.expand(-(residual - coefficient*selected)/coefficient)
                pivots = {k: sp.expand(v.xreplace({selected: replacement})) for k, v in pivots.items()}
                pivots[selected] = replacement
            else:
                assess(residual)
        if expression is not _NO_EXPRESSION:
            if unresolved:
                raise ValueError('Kinematic consistency is undetermined; call the checker without an expression to inspect conditions')
            return expression
        return {'status': 'undetermined' if unresolved else 'consistent',
                'assumptions': tuple(assumptions), 'unresolved': tuple(unresolved)}


def KinematicsCheck(*configurations):
    """Configure an explicit consistency check over any of the four rule types.

    check() returns a report; check(expr) passes expr through only when no
    conflict or unresolved compatibility condition is found. Contradictions
    raise ValueError. This checks algebraic compatibility of the supplied
    relations, not existence of real positive-energy phase space or Gram bounds.
    """
    if any(not isinstance(c, (_MassRules, _InvariantRules, _MomentumRules)) for c in configurations):
        raise TypeError('Pass configured Mass/OnShell/ScalarProduct/Momentum simplifiers')
    return _CheckRules(tuple(configurations))
