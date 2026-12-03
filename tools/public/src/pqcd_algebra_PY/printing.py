"""Readable result text using the same mathematical names as CPQCD input."""
import sympy as sp
from sympy.printing.str import StrPrinter

from .math_api import MATH_NAMES


class _CanonicalPrinter(StrPrinter):
    def _print_Function(self, expr):
        name = expr.func.__name__
        canonical = ''.join(part[:1].upper()+part[1:] for part in name.split('_'))
        if MATH_NAMES.get(canonical) is expr.func:
            name = canonical
        return name+'('+self.stringify(expr.args, ', ')+')'

    def _print_Pow(self, expr, rational=False):
        if expr.exp == sp.S.Half and not rational:
            return 'Sqrt('+self._print(expr.base)+')'
        if expr.exp == -sp.S.Half and not rational:
            return '1/Sqrt('+self._print(expr.base)+')'
        return super()._print_Pow(expr, rational=rational)

    def _print_Pi(self, expr):
        return 'Pi'

    def _print_Infinity(self, expr):
        return 'Infinity'

    def _print_NegativeInfinity(self, expr):
        return '-Infinity'


# Some SymPy functions have specialized lowercase printers. Use the canonical
# function printer for these too; symbols with the same spelling remain symbols.
for _name, _value in MATH_NAMES.items():
    if isinstance(_value, type) and issubclass(_value, sp.Function):
        if _value.__name__[:1].islower():
            setattr(_CanonicalPrinter, '_print_'+_value.__name__,
                    _CanonicalPrinter._print_Function)


def FormatExpression(value):
    """Format mathematical values; arbitrary Python values retain their repr."""
    if isinstance(value, (sp.Basic, sp.MatrixBase)):
        return _CanonicalPrinter().doprint(value)
    return repr(value)
