"""Workflow algebra interface. Native imports never load the SymPy package."""
from .engine import current

NAME = current()
if NAME == 'native':
    from pqcd_algebra_C import workflow as scalar
    from pqcd_algebra_C import workflow as algebra
    from pqcd_algebra_C.dirac import DiracExpression, ExplicitOperator
    OPERATORS = (DiracExpression, ExplicitOperator)
    SCALAR_FUNCTIONS = scalar.SCALAR_FUNCTIONS
    SCALAR_CONSTANTS = scalar.SCALAR_CONSTANTS
else:
    import sympy as scalar
    import pqcd_algebra_PY as algebra
    from pqcd_algebra_PY.general import DiracExpression
    from pqcd_algebra_PY.math_api import SCALAR_FUNCTIONS, SCALAR_CONSTANTS
    OPERATORS = (DiracExpression,)


def substitute(value, mapping):
    if NAME == 'native':
        return scalar.substitute(value, mapping)
    return value.subs(mapping, simultaneous=True)


def positive(value, declarations, symbols=None):
    if NAME == 'native':
        return scalar.positive(value, declarations, symbols)
    return value.is_positive is True


def rational(value):
    return bool(value.is_Rational) if NAME == 'native' else value.is_rational is True


def task_symbol(key, definition, declarations):
    if NAME != 'native':
        return scalar.Symbol(definition['name'], **definition.get('assumptions', {}))
    name = definition['name']
    duplicate = sum(d['name'] == name for d in declarations.values()) > 1
    symbol = scalar.Symbol(name + '__' + key if duplicate else name)
    scalar.SYMBOL_LABELS[symbol] = name
    return symbol


def homogeneous_linear(value, variables):
    if NAME == 'native':
        return scalar.homogeneous_linear(value, variables)
    polynomial = scalar.Poly(value, *variables)
    return polynomial.total_degree() == 1 and polynomial.coeff_monomial(1) == 0
