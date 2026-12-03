"""Four-dimensional Clifford algebra without evaluating Dirac matrices.

Words contain slash vectors or gamma indices. Products retain order; traces
use metric pairings and the grade-four exterior component for gamma5.
Explicit matrices are used only by the user-requested as_explicit() converter.
"""
from functools import lru_cache
import sympy as sp

from .lorentz import LorentzProduct, _column, _name


def _vector_terms(vector):
    """Preserve linear combinations of fv-named momenta without gamma expansion."""
    vector=_column(vector)
    candidates={symbol.name[:-2] for symbol in vector.free_symbols
                if len(symbol.name)>2 and symbol.name[-2:] in ('_0','_1','_2','_3')}
    result=[]
    remaining=vector
    for name in sorted(candidates):
        base=sp.ImmutableMatrix([sp.Symbol(f'{name}_{i}',real=True) for i in range(4)])
        if not set(base)<=remaining.free_symbols:
            continue
        coefficient=sp.diff(remaining[0],base[0])
        if coefficient.has(*base) or any(sp.diff(remaining[i],base[i])!=coefficient for i in range(4)):
            continue
        residual=(remaining-coefficient*base).applyfunc(sp.expand)
        if any(entry.has(*base) for entry in residual):
            continue
        result.append((coefficient,base))
        remaining=residual
    if remaining != sp.zeros(4,1):
        result.append((sp.S.One,remaining))
    return result


def scalar_product(left,right):
    return sum((a*b*LorentzProduct(p,q) for a,p in _vector_terms(left)
                for b,q in _vector_terms(right)),sp.S.Zero)


class Slash(sp.Basic):
    def __new__(cls, vector):
        return sp.Basic.__new__(cls, _column(vector))

    def _sympystr(self, printer):
        vector = self.args[0]
        name = _name(vector)
        return 'GS(' + printer.doprint(name if name is not None else vector) + ')'

    def _latex(self, printer):
        vector = self.args[0]
        name = _name(vector)
        label = name if name is not None else sp.Tuple(*vector)
        return r'\slashed{' + printer.doprint(label) + '}'


class Gamma(sp.Basic):
    def __new__(cls, index):
        index = sp.sympify(index)
        if not isinstance(index, sp.Symbol) and index not in range(4):
            # Simultaneous SymPy substitutions temporarily replace a label
            # with a product of Dummy placeholders. These never enter through
            # the public gamma() constructor, which validates actual indices.
            temporary = (index.is_Mul and all(isinstance(a, sp.Dummy)
                                             for a in index.args))
            if not temporary:
                raise ValueError('Gamma index must be 0..3 or a symbolic Lorentz index')
        return sp.Basic.__new__(cls, index)

    def _sympystr(self, printer):
        return 'GA(' + printer.doprint(self.args[0]) + ')'

    def _latex(self, printer):
        return r'\gamma^{' + printer.doprint(self.args[0]) + '}'


class Gamma5(sp.Basic):
    def _sympystr(self, printer):
        return 'GA(5)'

    def _latex(self, printer):
        return r'\gamma^{5}'


class MetricTensor(sp.Function):
    nargs = 2

    @classmethod
    def eval(cls, mu, nu):
        if mu in range(4) and nu in range(4):
            return sp.Integer((1,-1,-1,-1)[int(mu)] if mu == nu else 0)
        if sp.default_sort_key(nu) < sp.default_sort_key(mu):
            return cls(nu, mu)

    def _sympystr(self, printer):
        return 'G(' + ', '.join(printer.doprint(a) for a in self.args) + ')'

    def _latex(self, printer):
        return 'g^{' + ' '.join(printer.doprint(a) for a in self.args) + '}'


class VectorComponent(sp.Function):
    """A scalar p^mu retaining its four-vector's component dependencies.

    The immutable column is data, not a Dirac operator. A momentum's name is
    used only for display so substitutions and derivatives can see p_0..p_3.
    """
    nargs = 2
    is_commutative = True

    @classmethod
    def eval(cls, vector, index):
        if isinstance(vector, sp.Symbol):
            # Accept the former named constructor, but retain its components.
            vector = sp.ImmutableMatrix([sp.Symbol(f'{vector.name}_{i}', real=True)
                                         for i in range(4)])
            return cls(vector, index)
        column = _column(vector)
        if column != vector:
            return cls(column, index)
        if index in range(4):
            return column[int(index)]
        if column.is_zero_matrix:
            return sp.S.Zero
        terms = _vector_terms(column)
        if terms != [(sp.S.One, column)]:
            return sum((coefficient * cls(base, index)
                        for coefficient, base in terms), sp.S.Zero)

    def _eval_derivative(self, symbol):
        vector, index = self.args
        if index.has(symbol):
            # Lorentz labels are discrete; do not invent a continuous rule.
            return sp.Derivative(self, symbol, evaluate=False)
        return type(self)(vector.diff(symbol), index)

    def _sympystr(self, printer):
        vector, index = self.args
        name = _name(vector)
        label = name if name is not None else sp.Tuple(*vector)
        function = 'Fv' if name is not None else 'VectorComponent'
        return function + '(' + printer.doprint(label) + ', ' + printer.doprint(index) + ')'

    def _latex(self, printer):
        vector, index = self.args
        name = _name(vector)
        label = printer.doprint(name if name is not None else sp.Tuple(*vector))
        return '{' + label + '}^{' + printer.doprint(index) + '}'


def dot(left, right):
    if isinstance(left, Slash) and isinstance(right, Slash):
        return LorentzProduct(left.args[0], right.args[0])
    if isinstance(left, Gamma) and isinstance(right, Gamma):
        return MetricTensor(left.args[0], right.args[0])
    if isinstance(left, Gamma):
        left, right = right, left
    return VectorComponent(left.args[0], right.args[0])


def _vector(token):
    if isinstance(token, Slash):
        return token.args[0]
    index = token.args[0]
    if index not in range(4):
        raise ValueError('Bind free Lorentz indices before requesting components')
    return sp.ImmutableMatrix([(1,-1,-1,-1)[i] if i == index else 0 for i in range(4)])


class EpsilonProduct(sp.Function):
    nargs = 4
    is_commutative = True

    @classmethod
    def eval(cls, *tokens):
        if len(set(tokens)) < 4 or any(
                isinstance(token, Slash) and token.args[0].is_zero_matrix for token in tokens):
            return sp.S.Zero
        for position, token in enumerate(tokens):
            if isinstance(token, Slash):
                terms = _vector_terms(token.args[0])
                if terms != [(sp.S.One, token.args[0])]:
                    return sum((coefficient * cls(*tokens[:position], Slash(base),
                                                  *tokens[position+1:])
                                for coefficient, base in terms), sp.S.Zero)
        ordered = tuple(sorted(tokens, key=sp.default_sort_key))
        if tokens != ordered:
            inversions = sum(ordered.index(tokens[i]) > ordered.index(tokens[j])
                             for i in range(4) for j in range(i+1,4))
            return (-1)**inversions * cls(*ordered)

    def doit(self, **hints):
        try:
            return sp.Matrix.hstack(*[_vector(a) for a in self.args]).det()
        except (ValueError, TypeError):
            return self

    def _eval_derivative(self, symbol):
        result = sp.S.Zero
        for i, token in enumerate(self.args):
            if isinstance(token, Slash):
                derivative = token.args[0].diff(symbol)
                if derivative.is_zero_matrix:
                    continue
                result += type(self)(*self.args[:i], Slash(derivative), *self.args[i+1:])
            elif token.has(symbol):
                return sp.Derivative(self, symbol, evaluate=False)
        return result

    def _sympystr(self, printer):
        labels = []
        for token in self.args:
            if isinstance(token, Slash):
                vector = token.args[0]
                name = _name(vector)
                labels.append(printer.doprint(name if name is not None else vector))
            else:
                labels.append('index:' + printer.doprint(token.args[0]))
        return 'Eps(' + ', '.join(labels) + ')'


def _normal_gamma5(word):
    ordinary, count, sign = [], 0, 1
    for token in word:
        if isinstance(token, Gamma5):
            count += 1
        else:
            sign *= (-1)**count
            ordinary.append(token)
    return tuple(ordinary), count % 2, sign


@lru_cache(maxsize=4096)
def _even_trace(word):
    if not word:
        return sp.Integer(4)
    if len(word) % 2:
        return sp.S.Zero
    return sum(((-1)**(j-1)*dot(word[0],word[j])*
                _even_trace(word[1:j]+word[j+1:]) for j in range(1,len(word))), sp.S.Zero)


def _wedge(blade):
    if len(blade)>4 or len(set(blade)) != len(blade):
        return (), 0
    ordered = tuple(sorted(blade,key=sp.default_sort_key))
    sign = (-1)**sum(ordered.index(blade[i])>ordered.index(blade[j])
                       for i in range(len(blade)) for j in range(i+1,len(blade)))
    return ordered, sign


@lru_cache(maxsize=4096)
def _axial_trace(word):
    if len(word)<4 or len(word)%2:
        return sp.S.Zero
    blades = {():sp.S.One}
    for token in word:
        following = {}
        for blade, coefficient in blades.items():
            wedge, sign = _wedge(blade+(token,))
            if sign:
                following[wedge] = following.get(wedge,0) + sign*coefficient
            for i, member in enumerate(blade):
                smaller = blade[:i]+blade[i+1:]
                following[smaller] = following.get(smaller,0) + coefficient*(-1)**(len(blade)-1-i)*dot(member,token)
        blades = following
    # gamma5=i gamma0 gamma1 gamma2 gamma3; epsilon^{0123}=+1.
    # Slash vectors carry lower components, giving +4i det(p,q,r,s).
    return 4*sp.I*sum((c*EpsilonProduct(*b) for b,c in blades.items() if len(b)==4),sp.S.Zero)


def trace_word(word):
    word, axial, sign = _normal_gamma5(word)
    return sign*(_axial_trace(word) if axial else _even_trace(word))


class DiracExpression(sp.Expr):
    """Immutable polynomial of ordered Clifford words with scalar coefficients."""
    is_commutative = False
    _op_priority = 10000

    def __new__(cls, *terms):
        combined = {}
        for coefficient, word in terms:
            coefficient = sp.sympify(coefficient)
            word = tuple(word)
            if coefficient.is_commutative is not True:
                raise TypeError('Dirac coefficients must be commutative scalars')
            if any(not isinstance(t,(Slash,Gamma,Gamma5)) for t in word):
                raise TypeError('Unknown Clifford generator')
            combined[word] = combined.get(word,0)+coefficient
        args = [sp.Tuple(c,sp.Tuple(*word)) for word,c in combined.items() if c != 0]
        args.sort(key=lambda pair: sp.default_sort_key(pair[1]))
        return sp.Expr.__new__(cls,*args)

    @property
    def terms(self):
        return {tuple(word):c for c,word in self.args}

    @classmethod
    def scalar(cls, value):
        return cls((value,()))

    @classmethod
    def generator(cls, token):
        return cls((sp.S.One,(token,)))

    @classmethod
    def coerce(cls, value):
        if isinstance(value,cls):
            return value
        if isinstance(value,sp.MatrixBase):
            if value.shape==(4,4) and value == value[0,0]*sp.eye(4):
                return cls.scalar(value[0,0])
            raise TypeError('Cannot mix explicit Dirac matrices with general operators; rebuild in one backend')
        value = sp.sympify(value)
        if value.is_commutative is not True:
            raise TypeError('Expected a scalar or a general Dirac operator')
        return cls.scalar(value)

    def __add__(self, other):
        other=self.coerce(other)
        return type(self)(*self.args,*other.args)

    __radd__=__add__

    def __neg__(self):
        return type(self)(*((-c,w) for c,w in self.args))

    def __sub__(self,other):
        return self + (-self.coerce(other))

    def __rsub__(self,other):
        return self.coerce(other) + (-self)

    def __mul__(self, other):
        other=self.coerce(other)
        return type(self)(*((a*b,tuple(wa)+tuple(wb)) for a,wa in self.args for b,wb in other.args))

    def __rmul__(self,other):
        return self.coerce(other)*self

    def __truediv__(self,other):
        other=sp.sympify(other)
        if other.is_commutative is not True:
            raise TypeError('Only scalar division is supported for Clifford words')
        return self*(1/other)

    def __pow__(self,power):
        power=sp.sympify(power)
        if power.is_Integer is not True or power<0:
            raise ValueError('Dirac powers must be nonnegative integers')
        result=self.scalar(1)
        for _ in range(int(power)):
            result=result*self
        return result

    def _sympystr(self,printer):
        terms=[]
        for c,word in self.args:
            chain='*'.join(printer.doprint(token) for token in word) or 'Identity4'
            terms.append(chain if c==1 else '('+printer.doprint(c)+')*'+chain)
        return ' + '.join(terms) or '0'

    def _latex(self, printer):
        terms = []
        for coefficient, word in self.args:
            negative = coefficient.could_extract_minus_sign()
            magnitude = -coefficient if negative else coefficient
            if word:
                chain = r'\,'.join(printer.doprint(token) for token in word)
                if magnitude == 1:
                    body = chain
                else:
                    scalar = printer.doprint(magnitude)
                    if isinstance(magnitude, sp.Add):
                        scalar = r'\left(' + scalar + r'\right)'
                    body = scalar + r'\,' + chain
            else:
                body = printer.doprint(magnitude) + r'\,\mathbf{1}_{4}'
            if not terms:
                terms.append(('-' if negative else '') + body)
            else:
                terms.append((' - ' if negative else ' + ') + body)
        return ''.join(terms) or '0'

    def as_explicit(self):
        """Opt-in conversion for cross checks; never called by the rule engine."""
        from .helicity import _gamma, _slash
        result=sp.zeros(4)
        for c,word in self.args:
            chain=sp.eye(4)
            for token in word:
                chain=chain*(_slash(token.args[0]) if isinstance(token,Slash) else
                             _gamma(5 if isinstance(token,Gamma5) else token.args[0]))
            result += c.doit()*chain
        return sp.ImmutableMatrix(result)

    @property
    def T(self):
        """Ordinary Dirac-index transpose, without complex conjugation."""
        return transpose(self)

    def transpose(self):
        return transpose(self)

    def _eval_transpose(self):
        return transpose(self)


def charge_conjugation():
    """C=i gamma^2 gamma^0, matching note/reduction_20261012.

    C is an abstract Clifford word, not an explicit matrix. C^-1=-C.
    """
    return sp.I * gamma(2) * gamma(0)


def charge_conjugate_transpose(expression):
    """Return C expression.T C^-1 algebraically (NOT complex conjugation).

    Reverse every ordered word. Vector generators change sign; gamma5 and
    scalar coefficients do not. In particular masses and i are unchanged.
    """
    expression = normalize(DiracExpression.coerce(expression))
    terms = []
    for coefficient, word in expression.args:
        sign = (-1)**sum(not isinstance(token, Gamma5) for token in word)
        terms.append((sign * coefficient, tuple(reversed(word))))
    return simplify(DiracExpression(*terms), contract=False)


def transpose(expression):
    """M.T=C^-1 (C M.T C^-1) C in the fixed C convention.

    Reduction stays in the general backend and leaves Lorentz sums untouched.
    No as_explicit() conversion is performed.
    """
    C = charge_conjugation()
    return simplify(-C * charge_conjugate_transpose(expression) * C, contract=False)


def normalize(expression):
    """Restore momentum linearity after substitutions without Dirac matrices.

    SymPy rebuilds a Slash token during substitution, bypassing slash().
    Rebuilding each ordered word here removes zero momenta and redistributes
    named linear combinations before Clifford operations or a trace.
    """
    def scalar(value):
        return sp.sympify(value).replace(
            lambda item: isinstance(item, LorentzProduct),
            lambda item: scalar_product(*item.args))

    if not isinstance(expression, DiracExpression):
        expression = sp.sympify(expression)
        if expression.is_commutative is not True:
            raise TypeError('Expected a commutative scalar or a general Dirac operator')
        return scalar(expression)
    result = DiracExpression()
    for coefficient, word in expression.args:
        coefficient = scalar(coefficient)
        term = DiracExpression.scalar(coefficient)
        for token in word:
            term *= (_slash(token.args[0]) if isinstance(token, Slash)
                     else DiracExpression.generator(token))
        result += term
    return result


def gamma(index):
    index = sp.sympify(index)
    if not isinstance(index, sp.Symbol) and index not in (0, 1, 2, 3, 5):
        raise ValueError('Gamma index must be 0..3, 5, or a symbolic Lorentz index')
    return DiracExpression.generator(Gamma5() if index == 5 else Gamma(index))


def _slash(vector):
    terms = []
    for coefficient, base in _vector_terms(vector):
        nonzero = [i for i, entry in enumerate(base) if entry != 0]
        if len(nonzero) == 1:
            # A Cartesian basis momentum is already a single gamma; retaining
            # generic vectors as Slash tokens avoids exponential expansion.
            index = nonzero[0]
            terms.append((coefficient * base[index] * (1, -1, -1, -1)[index],
                          (Gamma(index),)))
        else:
            terms.append((coefficient, (Slash(base),)))
    return DiracExpression(*terms)


def trace(expression, *, components=False, contract=True, factor=True):
    expression=normalize(DiracExpression.coerce(expression))
    if contract:
        from .contraction import contract as contract_tensors
        expression=contract_tensors(expression)
    result=sum((c*trace_word(tuple(w)) for c,w in expression.args),sp.S.Zero)
    if components:
        result=result.doit()
    return sp.factor(result) if factor else result


@lru_cache(maxsize=4096)
def _ordered_word(word):
    word,axial,phase=_normal_gamma5(word)
    suffix=(Gamma5(),) if axial else ()
    for i in range(len(word)-1):
        a,b=word[i:i+2]
        if a==b:
            return phase*dot(a,b)*_ordered_word(word[:i]+word[i+2:]+suffix)
        if sp.default_sort_key(a)>sp.default_sort_key(b):
            return phase*(2*dot(a,b)*_ordered_word(word[:i]+word[i+2:]+suffix)
                          -_ordered_word(word[:i]+(b,a)+word[i+2:]+suffix))
    return DiracExpression((phase,word+suffix))


def simplify(expression, *, contract=True):
    expression=normalize(DiracExpression.coerce(expression))
    if contract:
        from .contraction import contract as contract_tensors
        expression=contract_tensors(expression)
    result=DiracExpression()
    for c,word in expression.args:
        result += c*_ordered_word(tuple(word))
    return DiracExpression(*((sp.factor(c),word) for c,word in result.args))


def contract_index(expression, index):
    """Compatibility entry for termwise mixed Lorentz/Dirac contraction."""
    from .contraction import contract
    return contract(expression, index=index)
