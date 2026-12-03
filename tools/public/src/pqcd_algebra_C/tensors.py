"""Compact scalar tensors with native component semantics; no SymPy bridge.

Internal Clifford calculations use ordinary SymEngine function atoms. Public
results retain those readable atoms while subs/doit know their components.
The native conversion hook exposes evaluated components, never a SymPy object.
"""
from functools import lru_cache
import symengine as se

_NAMES = frozenset(('SP', 'Fv', 'G'))


def raw(value):
    if isinstance(value, TensorScalar):
        return value.formal
    if isinstance(value, (se.Basic, int, float, complex, str)):
        return se.sympify(value)
    raise TypeError('Expected a native scalar, got ' + type(value).__name__)


def _tensors(value):
    return [f for f in value.atoms(se.FunctionSymbol) if f.get_name() in _NAMES]


def wrap(value):
    value = raw(value)
    return TensorScalar(value) if _tensors(value) else value


def _component(name, index):
    if index.is_Integer:
        if int(index) not in range(4):
            raise ValueError('Lorentz component must be 0..3')
        return se.Symbol(f'{name}_{index}')
    return se.Piecewise(*[(se.Symbol(f'{name}_{i}'), se.Eq(index, i)) for i in range(4)],
                        (se.nan, True))


def _metric(mu, nu):
    for index in (mu, nu):
        if index.is_Integer and int(index) not in range(4):
            raise ValueError('Metric indices must be 0..3')
    if mu.is_Integer and nu.is_Integer:
        return se.Integer((1,-1,-1,-1)[int(mu)] if mu == nu else 0)
    return se.Piecewise(*[(se.Integer(sign), se.And(se.Eq(mu,i),se.Eq(nu,i)))
                          for i,sign in enumerate((1,-1,-1,-1))], (0, True))


def _evaluate(atom):
    name, args = atom.get_name(), atom.args
    if name == 'Fv':
        return _component(*args)
    if name == 'G':
        return _metric(*args)
    p, q = args
    return sum((sign*se.Symbol(f'{p}_{i}')*se.Symbol(f'{q}_{i}')
                for i,sign in enumerate((1,-1,-1,-1))), se.Integer(0))


@lru_cache(maxsize=2048)
def components(value):
    return value.subs({atom:_evaluate(atom) for atom in _tensors(value)})


def _substitute(value, mapping):
    # Expand just the tensors whose component dependencies are touched. Keep
    # untouched named invariants compact, including after a momentum rename.
    replacements = {}
    for atom in _tensors(value):
        name, args = atom.get_name(), atom.args
        dependencies = set()
        if name in ('SP','Fv'):
            momenta = args if name == 'SP' else args[:1]
            dependencies = {se.Symbol(f'{p}_{i}') for p in momenta for i in range(4)}
        if dependencies.intersection(mapping):
            replacements[atom] = _evaluate(atom)
    value = value.subs(replacements).subs(mapping)
    evaluated = {}
    for atom in _tensors(value):
        if (atom.get_name() == 'Fv' and atom.args[1].is_Integer
                or atom.get_name() == 'G' and all(i.is_Integer for i in atom.args)):
            evaluated[atom] = _evaluate(atom)
        elif atom.get_name() == 'SP':
            # Restore canonical argument order after substitutions.
            evaluated[atom] = se.Function('SP')(*sorted(atom.args,key=str))
        elif atom.get_name() == 'G':
            evaluated[atom] = se.Function('G')(*sorted(atom.args,key=str))
    return value.subs(evaluated)


class TensorScalar:
    """Arithmetic stays in SymEngine; Python adds tensor substitution rules."""
    __slots__ = ('formal',)

    def __init__(self, value):
        self.formal = raw(value)

    def _symengine_(self):
        return components(self.formal)

    def doit(self):
        # An unbound Lorentz component remains formal; don't replace it with
        # a branch-valued matrix entry merely to evaluate a scalar invariant.
        replacements={atom:_evaluate(atom) for atom in _tensors(self.formal)
                      if atom.get_name()=='SP'
                      or atom.get_name()=='Fv' and atom.args[1].is_Integer
                      or atom.get_name()=='G' and all(i.is_Integer for i in atom.args)}
        return self.formal.subs(replacements)

    def subs(self, *args, simultaneous=False):
        if len(args) == 2:
            substitutions = {args[0]:args[1]}
        elif len(args) == 1:
            substitutions = args[0]
        else:
            raise TypeError('Use subs(mapping), subs(pairs), or subs(old, new)')
        pairs = list(substitutions.items()) if hasattr(substitutions,'items') else list(substitutions)
        if simultaneous:
            mapping = {raw(k):raw(v) for k,v in pairs}
            return TensorScalar(_substitute(self.formal,mapping))
        # Match sequential substitution: later pairs also affect the result
        # produced by earlier pairs, including hidden momentum components.
        value = self.formal
        for key, replacement in pairs:
            value = _substitute(value,{raw(key):raw(replacement)})
        return TensorScalar(value)

    @property
    def free_symbols(self):
        return components(self.formal).free_symbols

    def __getattr__(self, name):
        if name=='_sympy_':
            raise AttributeError('SymPy conversion is not part of native CPQCD')
        if name=='simplify':
            from .scalar import normalize
            return lambda: normalize(self)
        return getattr(self.formal,name)

    def __repr__(self):
        return str(self.formal)

    __str__ = __repr__

    def __hash__(self):
        return hash(components(self.formal))

    def __eq__(self, other):
        try:
            return components(self.formal) == components(raw(other))
        except TypeError:
            return False

    def __neg__(self):
        return wrap(-self.formal)

    def _binary(self, other, operation, reverse=False):
        try:
            other = raw(other)
        except TypeError:
            return NotImplemented
        a,b = (other,self.formal) if reverse else (self.formal,other)
        return wrap(operation(a,b))

    def __add__(self, other): return self._binary(other,lambda a,b:a+b)
    def __radd__(self, other): return self._binary(other,lambda a,b:a+b,True)
    def __sub__(self, other): return self._binary(other,lambda a,b:a-b)
    def __rsub__(self, other): return self._binary(other,lambda a,b:a-b,True)
    def __mul__(self, other): return self._binary(other,lambda a,b:a*b)
    def __rmul__(self, other): return self._binary(other,lambda a,b:a*b,True)
    def __truediv__(self, other): return self._binary(other,lambda a,b:a/b)
    def __rtruediv__(self, other): return self._binary(other,lambda a,b:a/b,True)
    def __pow__(self, other): return self._binary(other,lambda a,b:a**b)
    def __rpow__(self, other): return self._binary(other,lambda a,b:a**b,True)
