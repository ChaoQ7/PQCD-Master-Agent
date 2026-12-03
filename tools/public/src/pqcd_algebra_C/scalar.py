"""Native expressions (SymEngine C++) and exact rational arithmetic (FLINT C).

Never call Basic.simplify(): SymEngine's Python helper can delegate to SymPy.
"""
from functools import lru_cache
import symengine as se
from flint import fmpq, fmpq_mpoly_ctx
from .tensors import TensorScalar, raw, wrap

ZERO, ONE = se.Integer(0), se.Integer(1)
I = se.I
Symbol, Symbols = se.Symbol, se.symbols
Sqrt, Sin, Cos, Exp, Pi = se.sqrt, se.sin, se.cos, se.exp, se.pi
Rational, Matrix = se.Rational, se.DenseMatrix
_EXACT_COMPLEX_TYPES = (type(se.I), type(se.I / 3))


def _gaussian_rational(expr):
    # SymEngine stores e.g. I/3 and (1+I)/2 as atomic Complex numbers,
    # rather than Mul/Add nodes. They belong to Q[I], not to the set of
    # independent opaque atoms used by the polynomial ring.
    if isinstance(expr, _EXACT_COMPLEX_TYPES):
        real, imag = expr.as_real_imag()
        if real.is_Rational and imag.is_Rational:
            return real, imag
    return None


def scalar(value):
    return raw(value)


def _atoms(expr, result):
    if expr.is_Rational or _gaussian_rational(expr) is not None:
        return
    if isinstance(expr, (se.Add, se.Mul)):
        for arg in expr.args:
            _atoms(arg, result)
    elif isinstance(expr, se.Pow) and expr.args[1].is_Integer:
        _atoms(expr.args[0], result)
    else:
        result.add(expr)


def _fraction(expr, ctx, variables):
    """Convert a rational expression in opaque native atoms to two C polynomials."""
    if expr.is_Rational:
        n, d = expr.as_numer_denom()
        return ctx.constant(fmpq(int(n), int(d))), ctx.constant(1)
    gaussian = _gaussian_rational(expr)
    if gaussian is not None:
        real, imag = gaussian
        def coefficient(x):
            n, d = x.as_numer_denom()
            return ctx.constant(fmpq(int(n), int(d)))
        return coefficient(real) + coefficient(imag)*variables[I], ctx.constant(1)
    if isinstance(expr, se.Add):
        num, den = ctx.constant(0), ctx.constant(1)
        for arg in expr.args:
            n, d = _fraction(arg, ctx, variables)
            if den == d:
                num += n
            else:
                # Use a common denominator once. Multiplying repeated
                # propagator denominators for every summand creates very
                # high polynomial powers before the eventual cancellation.
                common = den.gcd(d)
                left, right = d//common, den//common
                num, den = num*left+n*right, den*left
        return num, den
    if isinstance(expr, se.Mul):
        num, den = ctx.constant(1), ctx.constant(1)
        for arg in expr.args:
            n, d = _fraction(arg, ctx, variables)
            num, den = num*n, den*d
        return num, den
    if isinstance(expr, se.Pow) and expr.args[1].is_Integer:
        n, d = _fraction(expr.args[0], ctx, variables)
        power = int(expr.args[1])
        return (n**power, d**power) if power >= 0 else (d**(-power), n**(-power))
    return variables[expr], ctx.constant(1)


def _expression(poly, atoms):
    terms = []
    for powers, coefficient in poly.to_dict().items():
        term = se.Rational(int(coefficient.numerator), int(coefficient.denominator))
        for atom, power in zip(atoms, powers):
            if power:
                term *= atom**int(power)
        terms.append(term)
    return se.Add(*terms) if terms else ZERO


def _ring(expr, square_rules):
    atoms = set()
    _atoms(expr, atoms)
    for base, rhs in square_rules:
        atoms.add(base)
        _atoms(rhs, atoms)
    # Lexicographic order makes the left square the leading term. Rules are
    # triangular: their RHS must not contain earlier leading variables.
    leads = [base for base, _ in square_rules]
    ordered = list(dict.fromkeys([I, *leads]))
    ordered += sorted(atoms-set(ordered), key=str)
    ctx = fmpq_mpoly_ctx.get(tuple(f'x{i}' for i in range(len(ordered))), ordering='lex')
    variables = dict(zip(ordered, ctx.gens()))
    divisors = [variables[I]**2+1]
    for base, rhs in square_rules:
        n, d = _fraction(rhs, ctx, variables)
        if d != ctx.constant(1):
            raise ValueError('Square-rule RHS must be polynomial')
        divisors.append(variables[base]**2-n)
    return ctx, variables, ordered, divisors


def _reduce(poly, divisors):
    for divisor in divisors:
        _, poly = divmod(poly, divisor)
    return poly


def normalize(value, square_rules=(), *, factor=False):
    expr = scalar(value)
    if expr.is_Rational:
        return expr
    ctx, variables, atoms, divisors = _ring(expr, tuple(square_rules))
    numerator, denominator = _fraction(expr, ctx, variables)
    numerator = _reduce(numerator, divisors)
    denominator = _reduce(denominator, divisors)
    if not denominator:
        raise ZeroDivisionError('Denominator vanishes under the local algebraic conditions')
    if not numerator:
        return ZERO
    common = numerator.gcd(denominator)
    numerator, denominator = numerator//common, denominator//common

    def convert(poly):
        if not factor:
            return _expression(poly, atoms)
        content, factors = poly.factor()
        result = se.Rational(int(content.numerator), int(content.denominator))
        for item, exponent in factors:
            result *= _expression(item, atoms)**int(exponent)
        return result

    return wrap(convert(numerator)/convert(denominator))


def Expand(value):
    return wrap(se.expand(scalar(value)))


def Cancel(value):
    return normalize(value)


def Factor(value):
    return normalize(value, factor=True)


def Conjugate(value, *, real=(), unit_phases=()):
    """Conjugate exactly using explicitly local reality/phase information."""
    real = frozenset(map(scalar,real))
    phases = frozenset(map(scalar,unit_phases))

    def nonnegative(expr):
        if expr.is_Rational:
            return bool(expr >= 0)
        if isinstance(expr,se.Add):
            return all(nonnegative(a) for a in expr.args)
        if isinstance(expr,se.Mul):
            return all(nonnegative(a) for a in expr.args)
        if isinstance(expr,se.Pow):
            base,power=expr.args
            return (power.is_Integer and int(power)%2==0 and is_real(base)
                    or power.is_Rational and nonnegative(base))
        return getattr(expr,'is_nonnegative',False) is True

    def is_real(expr):
        if expr in real or expr.is_real is True:
            return True
        if isinstance(expr,(se.Add,se.Mul)):
            return all(is_real(a) for a in expr.args)
        if isinstance(expr,se.Pow):
            base,power=expr.args
            return power.is_Integer and is_real(base) or power.is_Rational and nonnegative(base)
        return False

    def conjugate(expr):
        if expr in phases:
            return 1/expr
        if is_real(expr):
            return expr
        if isinstance(expr,se.Add):
            return se.Add(*(conjugate(a) for a in expr.args))
        if isinstance(expr,se.Mul):
            return se.Mul(*(conjugate(a) for a in expr.args))
        if isinstance(expr,se.Pow) and expr.args[1].is_Integer:
            return conjugate(expr.args[0])**expr.args[1]
        if isinstance(expr,se.Pow) and expr.args[0]==se.E:
            return se.exp(conjugate(expr.args[1]))
        if isinstance(expr,(se.sin,se.cos)):
            return type(expr)(conjugate(expr.args[0]))
        return se.conjugate(expr)

    return wrap(conjugate(scalar(value)))


@lru_cache(maxsize=256)
def function(name):
    return se.Function(name)
