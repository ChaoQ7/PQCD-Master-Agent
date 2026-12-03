from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
import keyword
import symengine as se
from .scalar import scalar, function, normalize, ZERO, ONE
from .tensors import wrap

dg = (1, -1, -1, -1)


@dataclass(frozen=True)
class Momentum:
    name: str | None
    values: tuple

    def __iter__(self):
        return iter(self.values)

    def __getitem__(self, i):
        return self.values[i]

    def __repr__(self):
        return self.name if self.name else str(self.values)

    def __add__(self, other):
        other = momentum(other)
        return momentum(tuple(a+b for a, b in zip(self, other)))

    def __sub__(self, other):
        return self + (-momentum(other))

    def __neg__(self):
        return momentum(tuple(-a for a in self))

    def __mul__(self, other):
        return momentum(tuple(a*scalar(other) for a in self))

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self*(1/scalar(other))


@lru_cache(maxsize=256)
def named_momentum(name):
    if not name.isidentifier() or name.startswith('_') or keyword.iskeyword(name):
        raise ValueError('Momentum name must be a public identifier')
    return Momentum(name, tuple(se.Symbol(f'{name}_{i}') for i in range(4)))


def momentum(value):
    if isinstance(value, Momentum):
        return value
    if isinstance(value, (str, se.Symbol)):
        return named_momentum(str(value))
    entries = tuple(scalar(x) for x in value)
    if len(entries) != 4:
        raise ValueError('Four-momentum needs four Cartesian components')
    return Momentum(None, entries)


def Fv(p, mu=None):
    p = momentum(p)
    if mu is None:
        return p
    if isinstance(mu, int) or (isinstance(mu, se.Basic) and mu.is_Integer):
        index = int(mu)
        if index not in range(4):
            raise ValueError('Lorentz component must be 0..3')
        return p[index]
    if p.name is None:
        raise ValueError('Symbolic component needs a named momentum')
    mu=scalar(mu)
    if not isinstance(mu,se.Symbol):
        raise ValueError('Lorentz component must be 0..3 or a symbolic index')
    return wrap(function('Fv')(se.Symbol(p.name), mu))


def SP(p, q):
    p, q = momentum(p), momentum(q)
    if p.name is not None and q.name is not None:
        a, b = sorted((p.name, q.name))
        return wrap(function('SP')(se.Symbol(a), se.Symbol(b)))
    return dot_components(p, q)


def dot_components(p, q):
    return sum((sign*a*b for sign, a, b in zip(dg, momentum(p), momentum(q))), ZERO)


def G(mu, nu):
    mu, nu = scalar(mu), scalar(nu)
    for index in (mu,nu):
        if not (isinstance(index,se.Symbol) or index.is_Integer and int(index) in range(4)):
            raise ValueError('Metric indices must be 0..3 or symbolic indices')
    if mu.is_Integer and nu.is_Integer:
        a, b = int(mu), int(nu)
        if a not in range(4) or b not in range(4):
            raise ValueError('Metric indices must be 0..3')
        return se.Integer(dg[a] if a == b else 0)
    a, b = sorted((mu, nu), key=str)
    return wrap(function('G')(a, b))


def _pairings(items):
    if not items:
        yield ()
        return
    first = items[0]
    for j in range(1, len(items)):
        for rest in _pairings(items[1:j]+items[j+1:]):
            yield tuple(sorted(((min(first, items[j]), max(first, items[j])), *rest)))


def vector_form(value):
    """Recover invariants from an actual component polynomial, with exact check.

    Prototype supports scalar momentum degree <= 4. No provenance shortcut.
    """
    value = normalize(value)
    names = set()
    for symbol in value.free_symbols:
        text = str(symbol)
        if len(text) > 2 and text[-2] == '_' and text[-1] in '0123':
            names.add(text[:-2])
    if not names:
        return value
    vectors = [named_momentum(n) for n in sorted(names)]
    components = [c for p in vectors for c in p]
    # Collect degrees in momentum components; all other objects are coefficients.
    def polynomial(expr):
        groups = {}
        expanded = se.expand(expr)
        terms = expanded.args if isinstance(expanded, se.Add) else (expanded,)
        for term in terms:
            powers = [0]*len(components)
            coefficient = ONE
            factors = term.args if isinstance(term, se.Mul) else (term,)
            for item in factors:
                base, exponent = item, 1
                if isinstance(item, se.Pow) and item.args[1].is_Integer:
                    base, exponent = item.args[0], int(item.args[1])
                if base in components:
                    if exponent < 0:
                        raise ValueError('Momentum denominators require invariant polynomials')
                    powers[components.index(base)] += exponent
                elif item.free_symbols.intersection(components):
                    raise ValueError('Nonpolynomial momentum dependence')
                else:
                    coefficient *= item
            key = tuple(powers)
            groups[key] = groups.get(key, ZERO)+coefficient
        return groups

    def rewrite(expr):
        grouped = {}
        for powers, coefficient in polynomial(expr).items():
            degrees = tuple(sum(powers[4*i:4*i+4]) for i in range(len(vectors)))
            grouped.setdefault(degrees, {})[powers] = coefficient
        output = ZERO
        for degrees, target in grouped.items():
            degree = sum(degrees)
            if degree == 0:
                output += sum(target.values(), ZERO)
                continue
            if degree % 2 or degree > 4:
                raise ValueError('Prototype invariant restoration supports degree 2 or 4')
            items = tuple(i for i, d in enumerate(degrees) for _ in range(d))
            pairings = sorted(set(_pairings(items)))
            candidates, formal = [], []
            for pairs in pairings:
                expanded, abstract = ONE, ONE
                for i, j in pairs:
                    expanded *= dot_components(vectors[i], vectors[j])
                    abstract *= scalar(SP(vectors[i], vectors[j]))
                candidates.append(polynomial(expanded))
                formal.append(abstract)
            rows, selected = {}, []
            for key in sorted(set().union(*(set(c) for c in candidates))):
                row = [c.get(key, ZERO) for c in candidates]
                for pivot, known in sorted(rows.items()):
                    scale = row[pivot]
                    row = [normalize(a-scale*b) for a, b in zip(row, known)]
                pivot = next((j for j, c in enumerate(row) if c != 0), None)
                if pivot is not None:
                    scale = row[pivot]
                    rows[pivot] = [normalize(c/scale) for c in row]
                    selected.append(key)
                if len(selected) == len(candidates):
                    break
            if len(selected) != len(candidates):
                raise ValueError('Dependent invariant basis')
            matrix = se.DenseMatrix([[c.get(key, ZERO) for c in candidates] for key in selected])
            rhs = se.DenseMatrix([target.get(key, ZERO) for key in selected])
            solution = matrix.inv()*rhs
            for key in set(target).union(*(set(c) for c in candidates)):
                if normalize(target.get(key, ZERO)-sum(
                        (solution[i]*c.get(key, ZERO) for i, c in enumerate(candidates)), ZERO)) != 0:
                    raise ValueError('Expression is not a metric invariant')
            output += sum((normalize(solution[i])*formal[i] for i in range(len(formal))), ZERO)
        return output

    n, d = value.as_numer_denom()
    return normalize(rewrite(n)/rewrite(d))
