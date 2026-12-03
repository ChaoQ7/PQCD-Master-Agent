"""Canonical mathematical names shared by the GUI and workflow interpreters.

Public functions use PascalCase. Lowercase mathematical names are not exported.
Python remains the host language; arithmetic and argument syntax do not change.
"""
import sympy as _sympy


def _capital(name):
    return ''.join(part[:1].upper() + part[1:] for part in name.split('_'))


def _catalog():
    values = {}
    # Existing uppercase constructors retain their meaning, except where the
    # explicit evaluated-operation names below intentionally replace them.
    for name in _sympy.__all__:
        value = getattr(_sympy, name)
        if name[:1].isupper() and callable(value):
            values[name] = value
    for name in _sympy.__all__:
        value = getattr(_sympy, name)
        if name[:1].islower() and callable(value):
            values.setdefault(_capital(name), value)
    # These names calculate now, as in Mathematica, rather than constructing
    # an unevaluated Integral / Sum / Limit / Derivative / matrix expression.
    operations = {
        'Integrate': 'integrate', 'Sum': 'summation', 'Product': 'product',
        'Limit': 'limit', 'D': 'diff', 'Diff': 'diff', 'Transpose': 'transpose',
        'Trace': 'trace', 'Adjoint': 'adjoint', 'KroneckerProduct': 'kronecker_product',
        'HadamardProduct': 'hadamard_product', 'Beta': 'beta', 'Gamma': 'gamma',
        'Log': 'log', 'Exp': 'exp', 'Sqrt': 'sqrt', 'Sin': 'sin', 'Cos': 'cos',
        'Simplify': 'simplify', 'Expand': 'expand', 'Factor': 'factor',
        'Solve': 'solve', 'Symbols': 'symbols', 'Symbol': 'Symbol',
        'Function': 'Function', 'Matrix': 'Matrix', 'ImmutableMatrix': 'ImmutableMatrix',
        'N': 'N', 'Abs': 'Abs',
    }
    values.update({name: getattr(_sympy, source) for name, source in operations.items()})
    values.update(Pi=_sympy.pi, Infinity=_sympy.oo, I=_sympy.I, E=_sympy.E,
                  EulerGamma=_sympy.EulerGamma, Catalan=_sympy.Catalan,
                  GoldenRatio=_sympy.GoldenRatio)
    return values


MATH_NAMES = _catalog()
globals().update(MATH_NAMES)
__all__ = sorted(MATH_NAMES)

# Restricted task arithmetic stays a small declarative language, not eval().
SCALAR_FUNCTIONS = {name: MATH_NAMES[name] for name in
                    ('Sqrt', 'Exp', 'Sin', 'Cos', 'Tan', 'Log', 'Abs', 'Beta', 'Gamma')}
SCALAR_CONSTANTS = {name: MATH_NAMES[name] for name in ('Pi', 'Infinity', 'I', 'E')}
