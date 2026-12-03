"""Actual helicity spinors with local, exact spherical algebraic relations."""
from dataclasses import dataclass
from itertools import count
import symengine as se
from .scalar import scalar, normalize, Conjugate, ZERO, I
from .vectors import momentum, Fv
from .dirac import ExplicitOperator, DiracExpression, Gamma, gamma_matrix, _indices

oh = se.Rational(1, 2)
_serial = count()


@dataclass(frozen=True)
class StateContext:
    p: object
    mass: object
    E: object
    k: object
    a: object
    c: object
    s: object
    z: object

    @property
    def rules(self):
        # This is a triangular polynomial reduction, not a list of answers.
        return ((self.a, self.E+self.mass), (self.c, 1-self.s**2),
                (self.k, self.E**2-self.mass**2))

    @property
    def real(self):
        return (self.mass, self.E, self.k, self.a, self.c, self.s)

    @property
    def spherical_components(self):
        E, k, c, s, z = self.E, self.k, self.c, self.s, self.z
        return (E, k*c*s*(z**2+z**(-2)), k*c*s*(z**2-z**(-2))/I,
                k*(c**2-s**2))

    @property
    def shell_map(self):
        return dict(zip(self.p.values, self.spherical_components)) if self.p.name else {}

    @property
    def display_map(self):
        px, py, pz = self.p.values[1:]
        magnitude = se.sqrt(px**2+py**2+pz**2)
        energy = se.sqrt(self.mass**2+px**2+py**2+pz**2) if self.p.name else self.p[0]
        if magnitude == 0:
            theta, phi = ZERO, ZERO
        else:
            theta = se.acos(pz/magnitude)
            phi = ZERO if px == 0 and py == 0 else se.atan2(py, px)
        return {self.E: energy, self.k: magnitude, self.a: se.sqrt(energy+self.mass),
                self.c: se.cos(theta/2), self.s: se.sin(theta/2), self.z: se.exp(I*phi/2)}


def _context(p, mass):
    label = p.name or f'state{next(_serial)}'
    values = [se.Symbol(f'__{label}_{suffix}') for suffix in ('E','k','a','c','s','z')]
    return StateContext(p, mass, *values)


class Spinor:
    def __init__(self, column, context, spin, kind):
        self.column = se.DenseMatrix(column)
        self.context, self.spin, self.kind = context, spin, kind

    def as_explicit(self):
        return self.column.applyfunc(lambda x: x.subs(self.context.display_map))

    def __repr__(self):
        return str(self.as_explicit())


def U(p, spin=oh, mass=None):
    if mass is None:
        raise TypeError('Use U(p, spin, mass) or U(p, spin, mass=...)')
    if isinstance(spin,(float,se.RealDouble)) and float(spin) in (0.5,-0.5):
        spin=oh if float(spin)>0 else -oh
    p, spin, mass = momentum(p), scalar(spin), scalar(mass)
    if spin not in (oh, -oh):
        raise ValueError('Spin must be +oh or -oh')
    if mass.is_real is False or mass in (se.oo, -se.oo, se.zoo, se.nan):
        raise ValueError('External mass must be finite and real')
    if not mass.free_symbols and mass.is_real is True and float(mass.evalf()) < 0:
        raise ValueError('External mass must be nonnegative')
    if p.name is None:
        energy, px, py, pz = p
        if normalize(energy**2-px**2-py**2-pz**2-mass**2) != 0:
            raise ValueError('Explicit momentum must be on shell')
        if energy.is_real is False:
            raise ValueError('External energy must be real')
        if not energy.free_symbols and energy.is_real is True and float(energy.evalf()) <= 0:
            raise ValueError('External energy must be positive')
    context = _context(p, mass)
    E, k, a, c, s, z = context.E, context.k, context.a, context.c, context.s, context.z
    # Exactly the original half-angle phase convention; no precomputed current.
    chi = (c/z, z*s) if spin == oh else (-s/z, z*c)
    column = [a*chi[0], a*chi[1], 2*spin*k*chi[0]/a, 2*spin*k*chi[1]/a]
    return Spinor(column, context, spin, 'U')


def V(p, spin=oh, mass=None):
    state = U(p, spin, mass)
    context = state.context
    column = state.column.applyfunc(lambda x: Conjugate(x, real=context.real, unit_phases=(context.z,)))
    return Spinor(-I*gamma_matrix(2)*column, context, state.spin, 'V')


def _contexts(left, right):
    contexts = tuple(dict.fromkeys((left.context, right.context)))
    if len(contexts) == 2 and left.context.p.name == right.context.p.name and left.context.p.name:
        if left.context.mass != right.context.mass:
            raise ValueError('Same momentum cannot have different external masses')
        # Independent U calls with equal physical state use identical parameters.
        contexts = contexts[:1]
    return contexts


def _reduce(value, contexts):
    return normalize(value, tuple(rule for context in contexts for rule in context.rules))


def _display(value, contexts):
    mapping = {}
    for context in contexts:
        mapping.update(context.display_map)
    return value.subs(mapping)


class ScalarCurrent:
    def __init__(self, value, contexts):
        self.value, self.contexts = value, contexts

    def simplify(self):
        return normalize(_display(_reduce(self.value, self.contexts), self.contexts))

    def __repr__(self):
        return str(_display(self.value, self.contexts))


class ComponentVector:
    def __init__(self, values, index, contexts):
        self.values, self.index, self.contexts = tuple(values), index, contexts

    def as_explicit(self):
        return se.DenseMatrix([_display(v, self.contexts) for v in self.values])

    def simplify(self):
        values = tuple(_reduce(v, self.contexts) for v in self.values)
        # Discover a common coefficient and PROVE all four component equalities.
        # This works for any actually evaluated current, including a zero one.
        for context in self.contexts:
            if context.p.name is None:
                continue
            expected = context.spherical_components
            coefficient = _reduce(values[0]/expected[0], self.contexts)
            if all(_reduce(actual-coefficient*target, self.contexts) == 0
                   for actual, target in zip(values, expected)):
                return Fv(context.p, self.index)*normalize(_display(coefficient, self.contexts))
        return se.DenseMatrix([normalize(_display(v, self.contexts)) for v in values])

    def __repr__(self):
        return f'Component({self.as_explicit()}, {self.index})'


def Bilinear(left, operator, right):
    if not isinstance(left, Spinor) or not isinstance(right, Spinor):
        raise TypeError('Bilinear expects two U/V spinors')
    if not isinstance(operator, (ExplicitOperator, DiracExpression)):
        operator = ExplicitOperator.coerce(operator)
    contexts = _contexts(left, right)
    reality = tuple(x for context in contexts for x in context.real)
    phases = tuple(context.z for context in contexts)
    bar = left.column.applyfunc(lambda x: Conjugate(x, real=reality, unit_phases=phases)).T*gamma_matrix(0)
    indices = set()
    if isinstance(operator, DiracExpression):
        words = operator.terms
    else:
        words = [tuple(t for t in factors if isinstance(t, Gamma)) for _, factors in operator.terms]
    for word in words:
        indices.update(mu for mu, n in _indices(word).items() if n == 1)
    if len(indices) > 1:
        raise NotImplementedError('Prototype spinor current supports at most one free Lorentz index')
    shell = {}
    for context in contexts:
        shell.update(context.shell_map)

    def calculate(bindings):
        matrix = operator.as_explicit(bindings).applyfunc(lambda x: x.subs(shell))
        return (bar*matrix*right.column)[0,0]

    if indices:
        mu = next(iter(indices))
        return ComponentVector([calculate({mu: se.Integer(i)}) for i in range(4)], mu, contexts)
    return ScalarCurrent(calculate({}), contexts)
