"""Exact, checked rewriting of component scalars in terms of Lorentz products.

This is not a general tensor reduction engine: the invariant basis contains
only metric contractions, with polynomial degree at most eight in momenta.
Numerators and denominators are treated separately. Unsupported expressions
raise rather than discarding components or parity-odd information.
"""
import keyword
import re

import sympy as sp

from .helicity import MinkowskiDot


def _named_column(vector):
    """Build the canonical component column for a named momentum label."""
    if isinstance(vector, str):
        name = vector
    elif isinstance(vector, sp.Symbol) and not isinstance(vector, sp.Dummy):
        name = vector.name
    else:
        return None
    if not name.isidentifier() or name.startswith('_') or keyword.iskeyword(name):
        raise ValueError('Four-vector name must be a public identifier')
    return sp.ImmutableMatrix([sp.Symbol(f'{name}_{i}', real=True) for i in range(4)])


def _column(vector):
    named = _named_column(vector)
    vector = named if named is not None else sp.ImmutableMatrix(vector)
    if vector.shape != (4, 1):
        raise ValueError('Lorentz products require four-component columns')
    return vector


def _name(vector):
    first = vector[0]
    if not isinstance(first, sp.Symbol) or not first.name.endswith('_0'):
        return None
    name = first.name[:-2]
    expected = sp.ImmutableMatrix([sp.Symbol(f'{name}_{i}', real=True) for i in range(4)])
    return sp.Symbol(name) if vector == expected else None


class LorentzProduct(sp.Function):
    """A scalar metric contraction; doit() recovers its component expression."""
    nargs = 2
    is_commutative = True

    @classmethod
    def eval(cls, left, right):
        try:
            left, right = _column(left), _column(right)
        except (ValueError, TypeError):
            return None
        if left.is_zero_matrix or right.is_zero_matrix:
            return sp.S.Zero
        if sp.default_sort_key(right) < sp.default_sort_key(left):
            return cls(right, left)

    def doit(self, **hints):
        return sp.expand(MinkowskiDot(*self.args))

    def _eval_derivative(self, symbol):
        left, right = self.args
        if not all(isinstance(v, sp.MatrixBase) for v in (left, right)):
            return super()._eval_derivative(symbol)
        # A Lorentz product is scalar, although its arguments are columns.
        # SymPy's generic Function chain rule otherwise introduces matrices.
        return (type(self)(left.diff(symbol), right)
                + type(self)(left, right.diff(symbol)))

    def _sympystr(self, printer):
        names = [_name(v) for v in self.args]
        values = [printer.doprint(n if n is not None else v)
                  for n, v in zip(names, self.args)]
        return f'SP({values[0]}, {values[1]})'

    def _latex(self, printer):
        names = [_name(v) for v in self.args]
        values = [printer.doprint(n if n is not None else v)
                  for n, v in zip(names, self.args)]
        return r'\left(' + values[0] + r'\!\cdot\!' + values[1] + r'\right)'


def _momenta(expression, momenta):
    if momenta is None:
        groups = {}
        for symbol in expression.free_symbols:
            match = re.fullmatch(r'(.+)_([0-3])', symbol.name)
            if match and symbol == sp.Symbol(symbol.name, real=True):
                groups.setdefault(match[1], set()).add(int(match[2]))
        if any(indices != {0, 1, 2, 3} for indices in groups.values()):
            raise ValueError('Incomplete named momentum: supply momenta=(p, q, ...) explicitly')
        momenta = [sp.ImmutableMatrix([sp.Symbol(f'{name}_{i}', real=True) for i in range(4)])
                   for name in sorted(groups)]
        if not momenta and expression.free_symbols:
            raise ValueError('Cannot infer named momenta; supply momenta=(p, q, ...)')
    vectors = tuple(_column(v) for v in momenta)
    components = tuple(c for vector in vectors for c in vector)
    if any(not isinstance(c, sp.Symbol) for c in components) or len(set(components)) != len(components):
        raise ValueError('Invariant basis requires independent symbolic four-vector components')
    return vectors, components


def _pairings(degrees):
    if not any(degrees):
        return {()}
    remaining = list(degrees)
    first = next(i for i, count in enumerate(remaining) if count)
    remaining[first] -= 1
    result = set()
    for second, count in enumerate(remaining):
        if count:
            tail = remaining.copy()
            tail[second] -= 1
            for pairs in _pairings(tuple(tail)):
                result.add(tuple(sorted(((first, second), *pairs))))
    return result


def _rewrite_polynomial(expression, vectors, components):
    if not components:
        return expression
    try:
        terms = sp.Poly(expression, *components).terms()
    except sp.PolynomialError as exc:
        raise ValueError('Vector form requires rational polynomial momentum dependence') from exc
    groups = {}
    for powers, coefficient in terms:
        degrees = tuple(sum(powers[4*i:4*i+4]) for i in range(len(vectors)))
        groups.setdefault(degrees, {})[powers] = coefficient
    result = sp.S.Zero
    for degrees, target in groups.items():
        degree = sum(degrees)
        if not degree:
            result += sum(target.values())
            continue
        if degree % 2 or degree > 8:
            raise ValueError('Metric-only vector form supports even momentum degree up to eight')
        pairings = sorted(_pairings(degrees))
        candidates = [sp.prod(MinkowskiDot(vectors[i], vectors[j]) for i, j in pairs)
                      for pairs in pairings]
        # Select a full-rank set of coefficient equations using exact arithmetic.
        rows = {}
        for column, candidate in enumerate(candidates):
            for powers, coefficient in sp.Poly(candidate, *components).terms():
                rows.setdefault(powers, {})[column] = coefficient
        echelon, selected = {}, []
        size = len(candidates)
        for powers, sparse in rows.items():
            row = [sparse.get(j, sp.S.Zero) for j in range(size)]
            for pivot in sorted(echelon):
                if row[pivot]:
                    factor = row[pivot]
                    row = [a-factor*b for a,b in zip(row,echelon[pivot])]
            pivot = next((j for j, value in enumerate(row) if value), None)
            if pivot is not None:
                divisor = row[pivot]
                echelon[pivot] = [value/divisor for value in row]
                selected.append(powers)
                if len(selected) == size:
                    break
        if len(selected) != size:
            raise ValueError('Dependent invariant basis is not supported')
        matrix = sp.Matrix([[rows[key].get(j, 0) for j in range(size)] for key in selected])
        coefficients = matrix.inv()*sp.Matrix([target.get(key, 0) for key in selected])
        original = sum(coefficient*sp.prod(c**power for c,power in zip(components,powers))
                       for powers,coefficient in target.items())
        residual = sp.expand(original-sum(c*b for c,b in zip(coefficients,candidates)))
        if residual != 0:
            raise ValueError('Trace is not expressible using metric contractions alone; use component form')
        result += sum(coefficient*sp.prod(LorentzProduct(vectors[i], vectors[j]) for i,j in pairs)
                      for coefficient,pairs in zip(coefficients,pairings))
    return result


def vector_form(expression, *, momenta=None):
    """Rewrite an invariant scalar exactly, checking full component equality."""
    expression = sp.cancel(sp.sympify(expression))
    vectors, components = _momenta(expression, momenta)
    numerator, denominator = sp.fraction(expression)
    result = (_rewrite_polynomial(numerator, vectors, components)
              / _rewrite_polynomial(denominator, vectors, components))
    return sp.factor(result)
