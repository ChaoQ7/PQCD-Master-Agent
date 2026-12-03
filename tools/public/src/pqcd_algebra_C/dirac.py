"""CPQCD-owned Clifford words and explicit 4x4 matrices; no SymPy classes."""
from collections import Counter
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import symengine as se
from .scalar import scalar, normalize, function, ZERO, ONE, I
from .vectors import Momentum, momentum, Fv, SP, G, dg, vector_form, dot_components

_backend = ContextVar('native_backend', default='helicity')


def GetBackend():
    return _backend.get()


def SetBackend(name):
    if name not in ('helicity', 'general'):
        raise ValueError('Backend must be helicity or general')
    _backend.set(name)


@contextmanager
def AlgebraBackend(name):
    if name not in ('helicity', 'general'):
        raise ValueError('Backend must be helicity or general')
    token = _backend.set(name)
    try:
        yield
    finally:
        _backend.reset(token)


@dataclass(frozen=True)
class Gamma:
    index: object
    ik: object = I

    def __repr__(self):
        return f'GA({self.index})'


@dataclass(frozen=True)
class Slash:
    p: Momentum

    def __repr__(self):
        return f'GS({self.p})'


def _key(token):
    return (0 if isinstance(token, Gamma) else 1, repr(token))


@lru_cache(maxsize=12)
def gamma_matrix(mu, ik=I):
    if mu not in (0, 1, 2, 3, 5) or ik not in (I, -I):
        raise ValueError('Gamma index must be 0..3 or 5; ik must be I or -I')
    if mu == 0:
        return se.DenseMatrix([[1,0,0,0],[0,1,0,0],[0,0,-1,0],[0,0,0,-1]])
    if mu == 5:
        return se.DenseMatrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
    pauli = (
        None, ((0,1),(1,0)), ((0,-ik),(ik,0)), ((1,0),(0,-1))
    )[mu]
    return se.DenseMatrix([[0,0,*pauli[0]], [0,0,*pauli[1]],
                           [-pauli[0][0],-pauli[0][1],0,0],
                           [-pauli[1][0],-pauli[1][1],0,0]])


def slash_matrix(p):
    result = se.zeros(4, 4)
    for mu, value in enumerate(momentum(p)):
        if value != 0:
            result += dg[mu]*value*gamma_matrix(mu)
    return result


def _gamma5(word):
    normal, count, sign = [], 0, 1
    for token in word:
        if isinstance(token, Gamma) and token.index == 5:
            count += 1
        else:
            sign *= (-1)**count
            normal.append(token)
    return tuple(normal), count % 2, sign


def _dot(a, b):
    if isinstance(a, Slash) and isinstance(b, Slash):
        return scalar(SP(a.p, b.p))
    if isinstance(a, Gamma) and isinstance(b, Gamma):
        return scalar(G(a.index, b.index))
    a, b = (a, b) if isinstance(a, Slash) else (b, a)
    return scalar(Fv(a.p, b.index))


@lru_cache(maxsize=4096)
def _even_trace(word):
    if not word:
        return se.Integer(4)
    if len(word) % 2:
        return ZERO
    return sum(((-1)**(j-1)*_dot(word[0], word[j])*
                _even_trace(word[1:j]+word[j+1:]) for j in range(1, len(word))), ZERO)


def _epsilon(blade):
    columns = []
    for token in blade:
        if isinstance(token, Slash):
            columns.append(tuple(token.p))
        elif token.index.is_Integer:
            index = int(token.index)
            columns.append(tuple(se.Integer(dg[index] if i == index else 0) for i in range(4)))
        else:
            args = [se.Symbol(t.p.name) if isinstance(t, Slash) and t.p.name
                    else function('index')(t.index) if isinstance(t, Gamma)
                    else function('vector')(*t.p.values) for t in blade]
            return function('Eps')(*args)
    return se.DenseMatrix([[columns[j][i] for j in range(4)] for i in range(4)]).det()


@lru_cache(maxsize=4096)
def _axial_trace(word):
    if len(word) < 4 or len(word) % 2:
        return ZERO
    blades = {(): ONE}
    for token in word:
        following = {}
        for blade, coefficient in blades.items():
            if token not in blade and len(blade) < 4:
                larger = blade+(token,)
                ordered = tuple(sorted(larger, key=_key))
                sign = (-1)**sum(_key(larger[i]) > _key(larger[j])
                                for i in range(len(larger)) for j in range(i+1, len(larger)))
                following[ordered] = following.get(ordered, ZERO)+sign*coefficient
            for i, member in enumerate(blade):
                smaller = blade[:i]+blade[i+1:]
                following[smaller] = following.get(smaller, ZERO)+coefficient*(-1)**(len(blade)-1-i)*_dot(member, token)
        blades = {b: c for b, c in following.items() if c != 0}
    return 4*I*sum((c*_epsilon(b) for b, c in blades.items() if len(b) == 4), ZERO)


def _trace_word(word):
    normal, axial, sign = _gamma5(word)
    return sign*(_axial_trace(normal) if axial else _even_trace(normal))


def _indices(word):
    return Counter(t.index for t in word if isinstance(t, Gamma)
                   and not t.index.is_Integer)


def _bound_words(word, contract=True, bindings=None):
    bindings = bindings or {}
    word = tuple(Gamma(scalar(bindings.get(t.index, t.index)), t.ik)
                 if isinstance(t, Gamma) else t for t in word)
    counts = _indices(word)
    if any(n > 2 for n in counts.values()):
        raise ValueError('A Lorentz dummy index may occur only twice in a monomial')
    summed = sorted((mu for mu, n in counts.items() if n == 2), key=str) if contract else []
    for values in product(range(4), repeat=len(summed)):
        replacement = dict(zip(summed, values))
        factor = se.Integer(1)
        for i in values:
            factor *= dg[i]
        yield factor, tuple(Gamma(scalar(replacement.get(t.index, t.index)), t.ik)
                            if isinstance(t, Gamma) else t for t in word)


class DiracExpression:
    """Sparse map: ordered noncommuting word -> native scalar coefficient."""
    def __init__(self, terms=()):
        combined = {}
        for coefficient, word in terms:
            word, coefficient = tuple(word), scalar(coefficient)
            combined[word] = combined.get(word, ZERO)+coefficient
        self.terms = {w: c for w, c in combined.items() if c != 0}

    @classmethod
    def coerce(cls, value):
        if isinstance(value, cls):
            return value
        if isinstance(value, ExplicitOperator):
            raise TypeError('Rebuild operators after switching backend')
        return cls(((scalar(value), ()),))

    def __add__(self, other):
        other = self.coerce(other)
        return type(self)([(c, w) for expr in (self, other) for w, c in expr.terms.items()])

    __radd__ = __add__

    def __neg__(self):
        return type(self)((-c, w) for w, c in self.terms.items())

    def __sub__(self, other):
        return self+(-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other)+(-self)

    def __mul__(self, other):
        other = self.coerce(other)
        return type(self)((a*b, wa+wb) for wa, a in self.terms.items() for wb, b in other.terms.items())

    def __rmul__(self, other):
        return self.coerce(other)*self

    def __truediv__(self, other):
        return self*(1/scalar(other))

    def __pow__(self, exponent):
        if not isinstance(exponent, int) or exponent < 0:
            raise ValueError('Dirac exponent must be a nonnegative integer')
        result = self.coerce(1)
        for _ in range(exponent):
            result *= self
        return result

    def as_explicit(self, bindings=None, *, contract=True):
        output = se.zeros(4, 4)
        for word, coefficient in self.terms.items():
            for sign, bound in _bound_words(word, contract, bindings):
                matrix = se.eye(4)
                for token in bound:
                    if isinstance(token, Gamma):
                        if not token.index.is_Integer:
                            raise ValueError('Bind the free Lorentz index before requesting a matrix')
                        matrix *= gamma_matrix(int(token.index), token.ik)
                    else:
                        matrix *= slash_matrix(token.p)
                output += sign*scalar(coefficient)*matrix
        return output

    def __repr__(self):
        if not self.terms:
            return '0'
        return ' + '.join(f'({c})'+''.join('*'+repr(t) for t in w)
                          for w, c in sorted(self.terms.items(), key=lambda x: repr(x[0])))


class ExplicitOperator:
    """Native matrix, or a short indexed matrix family awaiting contraction."""
    def __init__(self, matrix=None, terms=None):
        self.matrix = se.DenseMatrix(matrix) if matrix is not None else None
        if self.matrix is not None and (self.matrix.rows, self.matrix.cols) != (4,4):
            raise ValueError('Dirac operator must be a 4x4 matrix')
        self.terms = list(terms) if terms is not None else [(ONE, (self.matrix,))]

    @classmethod
    def coerce(cls, value):
        if isinstance(value, cls):
            return value
        if isinstance(value, DiracExpression):
            raise TypeError('Rebuild operators after switching backend')
        if isinstance(value, se.MatrixBase):
            return cls(value)
        return cls(scalar(value)*se.eye(4))

    def __add__(self, other):
        other = self.coerce(other)
        if self.matrix is not None and other.matrix is not None:
            return type(self)(self.matrix+other.matrix)
        return type(self)(terms=self.terms+other.terms)

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other)+(-self)

    def __mul__(self, other):
        other = self.coerce(other)
        if self.matrix is not None and other.matrix is not None:
            return type(self)(self.matrix*other.matrix)
        return type(self)(terms=[(a*b, wa+wb) for a, wa in self.terms for b, wb in other.terms])

    def __rmul__(self, other):
        return self.coerce(other)*self

    def __truediv__(self, other):
        return self*(1/scalar(other))

    def __pow__(self, exponent):
        if not isinstance(exponent, int) or exponent < 0:
            raise ValueError('Dirac exponent must be a nonnegative integer')
        result = self.coerce(1)
        for _ in range(exponent):
            result *= self
        return result

    def as_explicit(self, bindings=None, *, contract=True):
        if self.matrix is not None:
            return se.DenseMatrix(self.matrix)
        output = se.zeros(4, 4)
        for coefficient, factors in self.terms:
            tokens = tuple(t for t in factors if isinstance(t, Gamma))
            for sign, bound in _bound_words(tokens, contract, bindings):
                bound_iter = iter(bound)
                matrix = se.eye(4)
                for factor in factors:
                    if isinstance(factor, Gamma):
                        token = next(bound_iter)
                        if not token.index.is_Integer:
                            raise ValueError('Bind the free Lorentz index before requesting a matrix')
                        factor = gamma_matrix(int(token.index), token.ik)
                    matrix *= factor
                output += coefficient*sign*matrix
        return output

    def __repr__(self):
        return str(self.matrix) if self.matrix is not None else 'IndexedMatrix('+str(self.terms)+')'


def GA(mu, ik=I):
    mu, ik = scalar(mu), scalar(ik)
    if not (isinstance(mu,se.Symbol) or mu.is_Integer and int(mu) in (0,1,2,3,5)):
        raise ValueError('Gamma index must be 0..3 or 5')
    if ik not in (I, -I):
        raise ValueError('ik must be I or -I')
    if GetBackend() == 'general':
        if ik != I:
            raise NotImplementedError('General prototype supports the standard I convention')
        return DiracExpression(((ONE, (Gamma(mu, ik),)),))
    if mu.is_Integer:
        return ExplicitOperator(gamma_matrix(int(mu), ik))
    return ExplicitOperator(terms=[(ONE, (Gamma(mu, ik),))])


g = GA


def GS(p):
    p = momentum(p)
    if GetBackend() == 'general':
        return DiracExpression(((ONE, (Slash(p),)),))
    return ExplicitOperator(slash_matrix(p))


def Identity():
    return DiracExpression.coerce(1) if GetBackend() == 'general' else ExplicitOperator(se.eye(4))


def Sigma(mu, nu):
    mu,nu=scalar(mu),scalar(nu)
    for index in (mu,nu):
        if not (isinstance(index,se.Symbol) or index.is_Integer and int(index) in range(4)):
            raise ValueError('Sigma indices must be 0..3 or symbolic Lorentz indices')
    return (GA(mu)*GA(nu)-GA(nu)*GA(mu))*(I/2)


def DiracTrace(*operators, form=None, contract=True):
    if form not in (None, 'components', 'raw', 'vector'):
        raise ValueError('Trace form must be components, raw or vector')
    abstract = any(isinstance(op, DiracExpression) for op in operators)
    if not operators:
        return se.Integer(4)
    expr = operators[0]
    for op in operators[1:]:
        expr *= op
    if abstract:
        result = ZERO
        for word, coefficient in expr.terms.items():
            for sign, bound in _bound_words(word, contract):
                result += coefficient*sign*_trace_word(bound)
        if form in ('components', 'raw'):
            substitutions = {f: dot_components(*f.args)
                             for f in result.atoms(se.FunctionSymbol) if f.get_name() == 'SP'}
            result = result.subs(substitutions)
        return normalize(result)
    expr = ExplicitOperator.coerce(expr)
    matrix = expr.as_explicit(contract=contract)
    result = normalize(sum((matrix[i,i] for i in range(4)), ZERO))
    if form == 'vector':
        return vector_form(result)
    if form not in (None, 'components', 'raw'):
        raise ValueError('Trace form must be components, raw or vector')
    return result


@lru_cache(maxsize=4096)
def _ordered(word):
    normal, axial, sign = _gamma5(word)
    suffix = (Gamma(se.Integer(5)),) if axial else ()
    for i in range(len(normal)-1):
        a, b = normal[i:i+2]
        tail = normal[:i]+normal[i+2:]+suffix
        if a == b:
            return tuple((sign*_dot(a,b)*c, w) for c,w in _ordered(tail))
        if _key(a) > _key(b):
            swapped = normal[:i]+(b,a)+normal[i+2:]+suffix
            return (tuple((2*sign*_dot(a,b)*c,w) for c,w in _ordered(tail))+
                    tuple((-sign*c,w) for c,w in _ordered(swapped)))
    return ((se.Integer(sign), normal+suffix),)


def DiracSimplify(expression, *, contract=True):
    if isinstance(expression, DiracExpression):
        output = []
        for word, coefficient in expression.terms.items():
            for sign, bound in _bound_words(word, contract):
                output.extend((sign*coefficient*c,w) for c,w in _ordered(bound))
        combined = DiracExpression(output)
        return DiracExpression((normalize(c),w) for w,c in combined.terms.items())
    if isinstance(expression, ExplicitOperator):
        return ExplicitOperator(expression.as_explicit(contract=contract).applyfunc(normalize))
    if isinstance(expression, se.MatrixBase):
        return expression.applyfunc(normalize)
    return normalize(expression)


def Contract(expression):
    """Metric-weighted summation of paired gamma indices in this prototype."""
    if isinstance(expression, (DiracExpression, ExplicitOperator)):
        return DiracSimplify(expression)
    raise NotImplementedError('Prototype Contract currently supports paired gamma indices only')


@lru_cache(maxsize=1)
def _clifford_basis():
    words = [()]+[(i,) for i in range(4)]+[(i,j) for i in range(4) for j in range(i+1,4)]
    words += [(i,5) for i in range(4)]+[(5,)]
    matrices = []
    for word in words:
        matrix = se.eye(4)
        for i in word:
            matrix *= gamma_matrix(i)
        matrices.append(matrix)
    basis = se.DenseMatrix([[matrix[i,j] for matrix in matrices] for i in range(4) for j in range(4)])
    return tuple(words), tuple(matrices), basis.inv()


def HelicitySimplify(expression):
    from .spinors import ComponentVector
    if isinstance(expression, ComponentVector):
        return expression.simplify()
    if isinstance(expression, DiracExpression):
        return DiracSimplify(expression)
    if isinstance(expression, ExplicitOperator):
        matrix = expression.as_explicit().applyfunc(normalize)
        words, matrices, inverse = _clifford_basis()
        coefficients = inverse*se.DenseMatrix([matrix[i,j] for i in range(4) for j in range(4)])
        result, reconstructed = [], se.zeros(4,4)
        by_word = {}
        for index, word in enumerate(words):
            coefficient = normalize(coefficients[index])
            by_word[word] = coefficient
            if coefficient != 0:
                reconstructed += coefficient*matrices[index]
        if any(normalize(matrix[i,j]-reconstructed[i,j]) != 0 for i in range(4) for j in range(4)):
            raise ValueError('Exact matrix reconstruction failed')
        for word, coefficient in by_word.items():
            if coefficient != 0 and word not in [(i,) for i in range(4)]+[(i,5) for i in range(4)]:
                result.append((coefficient, tuple(Gamma(se.Integer(i)) for i in word)))

        def recover(vector, axial=False):
            names = set()
            for value in vector:
                for symbol in value.free_symbols:
                    text = str(symbol)
                    if len(text) > 2 and text[-2] == '_' and text[-1] in '0123':
                        names.add(text[:-2])
            suffix = (Gamma(se.Integer(5)),) if axial else ()
            for name in sorted(names):
                p = momentum(name)
                coefficient = normalize(vector[0]/p[0])
                if all(normalize(v-coefficient*c) == 0 for v,c in zip(vector,p)):
                    if coefficient != 0:
                        result.append((coefficient, (Slash(p),)+suffix))
                    return
            for i, value in enumerate(vector):
                if value != 0:
                    result.append((dg[i]*value, (Gamma(se.Integer(i)),)+suffix))

        recover(tuple(dg[i]*by_word[(i,)] for i in range(4)))
        recover(tuple(dg[i]*by_word[(i,5)] for i in range(4)), axial=True)
        return DiracSimplify(DiracExpression(result), contract=False)
    try:
        return vector_form(expression)
    except ValueError:
        return normalize(expression)
