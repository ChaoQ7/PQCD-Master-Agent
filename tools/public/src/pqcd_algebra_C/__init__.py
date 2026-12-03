"""Independent native-engine CPQCD prototype; deliberately no CPQCD/SymPy imports."""
from .runtime import configure_native_conversion as _configure_native_conversion
_configure_native_conversion()
from .scalar import (Symbol, Symbols, Sqrt, Sin, Cos, Exp, Pi, Rational, Matrix,
                     I, Expand, Cancel, Factor, Conjugate, normalize)
from .vectors import Momentum, Fv, SP, G, dg
from .dirac import (GetBackend, SetBackend, AlgebraBackend, GA, g, GS, Identity,
                    Sigma, DiracTrace, DiracSimplify, HelicitySimplify, Contract)
from .spinors import U, V, Bilinear, oh, ComponentVector, ScalarCurrent


def Simplify(expression):
    if isinstance(expression, (ComponentVector, ScalarCurrent)):
        return expression.simplify()
    return DiracSimplify(expression)


def HelicitySimplify(expression):
    from .dirac import HelicitySimplify as simplify
    return expression.simplify() if isinstance(expression, ScalarCurrent) else simplify(expression)


fv, sp, bilinear = Fv, SP, Bilinear
algebra_backend = AlgebraBackend

__all__ = [
    'Symbol', 'Symbols', 'Sqrt', 'Sin', 'Cos', 'Exp', 'Pi', 'Rational', 'Matrix', 'I',
    'Expand', 'Cancel', 'Factor', 'Conjugate', 'Simplify',
    'Momentum', 'Fv', 'fv', 'SP', 'sp', 'G', 'dg',
    'GetBackend', 'SetBackend', 'AlgebraBackend', 'algebra_backend',
    'GA', 'g', 'GS', 'Identity', 'Sigma', 'DiracTrace', 'DiracSimplify',
    'HelicitySimplify', 'Contract', 'U', 'V', 'Bilinear', 'bilinear', 'oh',
]
