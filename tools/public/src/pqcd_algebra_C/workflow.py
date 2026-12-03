"""Native scalar/matrix operations needed by the graph calculation contract.

Integrals and external evolution/Bessel functions remain symbolic data. Their
numeric integration is outside the workflow, as in the existing SymPy edition.
"""
from fractions import Fraction
from functools import reduce
from operator import mul
from types import SimpleNamespace
import symengine as se
from . import *
from .scalar import scalar, normalize
from .dirac import DiracExpression, ExplicitOperator, Gamma, Slash
from .vectors import momentum
from .vectors import dot_components, dg

__version__ = 'SymEngine ' + se.__version__ + ' / FLINT'
Basic, MatrixBase = se.Basic, se.MatrixBase
Add, Mul, Pow = se.Add, se.Mul, se.Pow
Symbol, Integer = se.Symbol, se.Integer


def Float(value):
    return se.RealDouble(float(value))
S = SimpleNamespace(Zero=se.Integer(0), One=se.Integer(1), Half=se.Rational(1, 2))
I, pi, oo = se.I, se.pi, se.oo
sqrt, exp, sin, cos, tan, log = se.sqrt, se.exp, se.sin, se.cos, se.tan, se.log
conjugate = se.conjugate
Function, Max = se.Function, se.Max
sympify = scalar
zeros, eye = se.zeros, se.eye
PolynomialError = ValueError
SYMBOL_LABELS = {}


def Rational(a, b=None):
    fraction = Fraction(str(a)) if b is None else Fraction(int(a), int(b))
    return se.Rational(fraction.numerator, fraction.denominator)


def ImmutableMatrix(*args):
    if len(args) == 3 and callable(args[2]):
        rows, cols, function = args
        return se.DenseMatrix([[function(i, j) for j in range(cols)] for i in range(rows)])
    return se.DenseMatrix(*args)


Matrix = ImmutableMatrix


def simplify(value):
    return value.applyfunc(normalize) if isinstance(value, MatrixBase) else normalize(value)


def factor(value):
    return value.applyfunc(Factor) if isinstance(value, MatrixBase) else Factor(value)


factor_terms = factor


def expand(value):
    return value.applyfunc(se.expand) if isinstance(value, MatrixBase) else se.expand(scalar(value))


def prod(values):
    return reduce(mul, values, S.One)


def substitute(value, mapping):
    # SymEngine mapping substitutions are simultaneous. It has no such keyword.
    if isinstance(value, ExplicitOperator):
        return ExplicitOperator(value.as_explicit().subs(mapping))
    if isinstance(value, DiracExpression):
        return DiracExpression((coefficient.subs(mapping), tuple(
            Slash(momentum(tuple(x.subs(mapping) for x in token.p))) if isinstance(token, Slash)
            else Gamma(token.index.subs(mapping), token.ik) for token in word))
            for word, coefficient in value.terms.items())
    return value.subs(mapping)


def positive(value, declarations, symbols=None):
    """Conservative positivity proof from this task's declared assumptions."""
    value = normalize(value)
    assumptions = {(symbols[k] if symbols else se.Symbol(d['name'])): d.get('assumptions', {})
                   for k, d in declarations.items()}
    def sign(x):
        if x.is_number:
            try:
                number = float(x)
                return 1 if number > 0 else -1 if number < 0 else 0
            except (TypeError, ValueError, RuntimeError):
                return None
        if isinstance(x, se.Symbol):
            return 1 if assumptions.get(x, {}).get('positive') is True else None
        if isinstance(x, se.Mul):
            signs = [sign(a) for a in x.args]
            return prod(signs) if all(s is not None for s in signs) else None
        if isinstance(x, se.Add):
            signs = [sign(a) for a in x.args]
            if all(s in (0, 1) for s in signs) and 1 in signs: return 1
            if all(s in (0, -1) for s in signs) and -1 in signs: return -1
        if isinstance(x, se.Pow):
            base, power = x.args
            if sign(base) == 1 and power.is_number: return 1
        return None
    return sign(value) == 1


def homogeneous_linear(value, variables):
    variables = tuple(variables)
    if not variables or normalize(substitute(value, dict.fromkeys(variables, S.Zero))) != 0:
        return False
    derivatives = [value.diff(v) for v in variables]
    return (any(d != 0 for d in derivatives)
            and all(not (d.free_symbols & set(variables)) for d in derivatives)
            and normalize(value-sum((v*d for v, d in zip(variables, derivatives)), S.Zero)) == 0)


def Integral(value, *limits):
    return Function('Integral')(value, *(Function('IntegrationLimit')(*lim) for lim in limits))


besselk, besseli, Heaviside = (Function(n) for n in ('BesselK', 'BesselI', 'Heaviside'))


def _function_symbols(value):
    """Visit shared native subexpressions once when collecting display names."""
    pending, seen, functions = [value], set(), set()
    while pending:
        node = pending.pop()
        if node in seen:
            continue
        seen.add(node)
        if isinstance(node, se.FunctionSymbol):
            functions.add(node)
        pending.extend(node.args)
    return functions


def latex(value, **kwargs):
    if isinstance(value, MatrixBase):
        return (r'\begin{pmatrix}' + r'\\'.join(' & '.join(latex(value[i, j])
                for j in range(value.cols)) for i in range(value.rows)) + r'\end{pmatrix}')
    if hasattr(value, 'as_explicit'):
        return latex(value.as_explicit())
    value = scalar(value)
    # Replace formal integrals with display placeholders, keeping native scalar
    # printing for arithmetic. This never converts an object to another engine.
    functions = _function_symbols(value)
    integrals = [f for f in functions if f.get_name() == 'Integral']
    replacements, displays = {}, {}
    for index, node in enumerate(sorted(integrals, key=str)):
        placeholder = se.Symbol('CPQCDINTEGRAL' + str(index))
        body, *limits = node.args
        tex = ''.join(r'\int_{' + latex(l.args[1]) + '}^{' + latex(l.args[2]) + '}' for l in limits)
        tex += r'\left(' + latex(body) + r'\right)' + ''.join(r'\,d' + latex(l.args[0]) for l in limits)
        replacements[node], displays[se.latex(placeholder)] = placeholder, tex
    result = se.latex(value.subs(replacements)) if replacements else se.latex(value)
    for placeholder, display in displays.items(): result = result.replace(placeholder, display)
    for symbol, name in SYMBOL_LABELS.items():
        result = result.replace(se.latex(symbol), se.latex(se.Symbol(name)))
    for node in sorted(functions,key=lambda f:-len(str(f))):
        if node.get_name() in ('BesselK','BesselI') and len(node.args)==2:
            kind='K' if node.get_name()=='BesselK' else 'I'
            result=result.replace(se.latex(node),kind+'_{'+latex(node.args[0])+r'}\left('+latex(node.args[1])+r'\right)')
    # SymEngine's printer leaves multiple underscores in function identifiers
    # unescaped. Such names are valid computation data but invalid TeX.
    for node in sorted(functions,key=lambda f:-len(f.get_name())):
        name=node.get_name()
        if '_' in name:
            safe=r'\operatorname{'+name.replace('_',r'\_')+'}'
            result=result.replace(name+r'\left',safe+r'\left')
    for symbol in sorted(value.free_symbols,key=lambda s:-len(str(s))):
        if str(symbol).count('_')>1:
            result=result.replace(se.latex(symbol),r'\mathrm{'+str(symbol).replace('_',r'\_')+'}')
    return result


def srepr(value):
    """Portable constructor data for the restricted stage interchange reader."""
    if isinstance(value, MatrixBase):
        rows = ['[' + ', '.join(srepr(value[i, j]) for j in range(value.cols)) + ']'
                for i in range(value.rows)]
        return 'ImmutableDenseMatrix([' + ', '.join(rows) + '])'
    if value == I: return 'I'
    if value == pi: return 'pi'
    if value == oo: return 'oo'
    if value == -oo: return '-oo'
    if value == se.E: return 'E'
    # SymEngine represents expressions containing I as Complex, including
    # objects such as 2*I and 1+I. Its wrapper exposes no constructor args;
    # the printed arithmetic is valid for the restricted interchange reader.
    if type(value).__name__ == 'Complex':
        return str(value)
    if isinstance(value, se.Symbol): return 'Symbol(' + repr(str(value)) + ')'
    if isinstance(value, se.Integer): return 'Integer(' + str(value) + ')'
    if isinstance(value, se.Rational):
        return 'Rational(' + str(value.p) + ', ' + str(value.q) + ')'
    if isinstance(value, se.RealDouble): return 'Float(' + repr(str(value)) + ')'
    if isinstance(value, se.FunctionSymbol):
        return 'Function(' + repr(value.get_name()) + ')(' + ', '.join(srepr(a) for a in value.args) + ')'
    if isinstance(value, (se.Add, se.Mul, se.Pow, se.Max, se.Min)):
        return type(value).__name__ + '(' + ', '.join(srepr(a) for a in value.args) + ')'
    if type(value).__name__ in ('conjugate','sin','cos','tan','log','exp','Abs'):
        return type(value).__name__ + '(' + ', '.join(srepr(a) for a in value.args) + ')'
    raise ValueError('Unsupported native interchange object: ' + type(value).__name__)


def trace(value):
    if isinstance(value, (DiracExpression, ExplicitOperator)): return DiracTrace(value, form='raw')
    return sum((value[i, i] for i in range(value.rows)), S.Zero)


def FromLightCone(vector):
    plus, minus, x, y = vector
    return Matrix([(plus+minus)/sqrt(2), x, y, (plus-minus)/sqrt(2)])


MinkowskiDot = dot_components


def UU():
    return Identity()


def DiracTranspose(value):
    if isinstance(value, MatrixBase): return value.T
    if isinstance(value, ExplicitOperator): return ExplicitOperator(value.as_explicit().T)
    if not isinstance(value, DiracExpression): return value
    charge = I*GA(2)*GA(0)
    reversed_value = DiracExpression((c*(-1)**sum(not isinstance(t, Gamma) or t.index != 5 for t in word),
                                    tuple(reversed(word))) for word, c in value.terms.items())
    return DiracSimplify(-charge*reversed_value*charge, contract=False)


def QuarkNumerator(momentum, mass):
    return GS(momentum) + mass*Identity()


def PropagatorDenominator(momentum, mass=0):
    return dot_components(momentum, momentum)-mass**2


def Contract(left, right=None):
    if right is None:
        from .dirac import Contract as contract
        return contract(left)
    return sum((dg[rho]*left(rho)*right(rho) for rho in range(4)), 0)


def ProjectVector(current, basis):
    gram = Matrix([[dot_components(a, b) for b in basis] for a in basis])
    contractions = Matrix([dot_components(a, current) for a in basis])
    coefficients = tuple(factor(c) for c in gram.inv()*contractions)
    reconstructed = sum((c*p for c, p in zip(coefficients, basis)), zeros(4, 1))
    return coefficients, simplify(current-reconstructed)


def ProjectTensor(current, basis):
    def contraction(a, b):
        return sum(dg[i]*dg[j]*a[i, j]*b[i, j] for i in range(4) for j in range(4))
    denominator = normalize(contraction(basis, basis))
    if denominator == 0: raise ValueError('Degenerate tensor projection basis')
    coefficient = factor(contraction(basis, current)/denominator)
    return coefficient, simplify(current-coefficient*basis)


def OrderedWickSign(pairs, barred_fields):
    pairs = [tuple(p) for p in pairs]
    positions = [i for pair in pairs for i in pair]
    if sorted(positions) != list(range(2*len(pairs))) or any(a >= b for a, b in pairs):
        raise ValueError('Pairs must cover an ordered fermion word exactly once')
    barred = set(barred_fields)
    if not barred <= set(positions) or any((a in barred) == (b in barred) for a, b in pairs):
        raise ValueError('Each pair must contain one barred and one unbarred field')
    remaining, permutation = list(range(len(positions))), 1
    for a, b in pairs:
        permutation *= (-1)**(remaining.index(b)-remaining.index(a)-1)
        remaining.remove(a); remaining.remove(b)
    reversed_pairs = sum(a in barred for a, _ in pairs)
    return {'pairs': pairs, 'permutation_sign': permutation, 'bar_first_pairs': reversed_pairs,
            'sign': Integer(permutation*(-1)**reversed_pairs)}


def ColorContraction():
    matrices = []
    for a in range(3):
        for b in range(a+1, 3):
            symmetric, antisymmetric = zeros(3), zeros(3)
            symmetric[a, b] = symmetric[b, a] = S.Half
            antisymmetric[a, b], antisymmetric[b, a] = -I/2, I/2
            matrices.extend((symmetric, antisymmetric))
    matrices += [se.diag(1, -1, 0)/2, se.diag(1, 1, -2)/(2*sqrt(3))]
    return normalize(sum(trace(t*t) for t in matrices)), tuple(matrices)


def KroneckerDelta(a, b):
    return Integer(a == b)


def FormatExpression(value):
    text = str(value)
    for symbol, name in SYMBOL_LABELS.items(): text = text.replace(str(symbol), name)
    return text


SCALAR_FUNCTIONS = dict(Sqrt=sqrt, Exp=exp, Sin=sin, Cos=cos, Tan=tan,
                        Log=log, Abs=se.Abs, Beta=se.beta, Gamma=se.gamma)
SCALAR_CONSTANTS = dict(Pi=pi, Infinity=oo, I=I, E=se.E)


def dimension(value, definitions):
    symbols = {definitions.symbols[k]: Integer(v['dimension']) for k, v in definitions.data['symbols'].items()}
    functions = definitions.data['functions']
    def dim(x):
        if x.is_number: return S.Zero
        if isinstance(x, Symbol):
            if x not in symbols: raise ValueError('Undeclared symbol dimension: ' + str(x))
            return symbols[x]
        if isinstance(x, (Add, se.Max)):
            values = {dim(a) for a in x.args if a != 0}
            if len(values) != 1: raise ValueError('Inhomogeneous sum: ' + str(x))
            return values.pop()
        if isinstance(x, Mul): return sum(map(dim, x.args), S.Zero)
        if isinstance(x, Pow):
            base, power = x.args
            if dim(power) != 0: raise ValueError('Dimensionful exponent')
            if dim(base) != 0 and not power.is_number: raise ValueError('Symbolic power of dimensionful base')
            return dim(base)*power
        if isinstance(x, se.FunctionSymbol):
            name = x.get_name()
            if name == 'Integral':
                body, *limits = x.args
                for limit in limits:
                    var, lo, hi = limit.args
                    for bound in (lo, hi):
                        if bound not in (0, oo, -oo) and dim(bound) != dim(var):
                            raise ValueError('Wrong integration bound units')
                return dim(body)+sum((dim(l.args[0]) for l in limits), S.Zero)
            if name == 'Heaviside':
                dim(x.args[0]); return S.Zero
            if name in ('BesselK', 'BesselI'):
                if any(dim(a) != 0 for a in x.args): raise ValueError('Dimensionful special-function argument')
                return S.Zero
            if name in functions:
                for arg in x.args: dim(arg)
                return Integer(functions[name])
        if x == se.E: return S.Zero
        raise ValueError('No dimension rule for ' + str(type(x)))
    return dim(value)
