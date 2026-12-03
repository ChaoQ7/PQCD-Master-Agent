"""Symbolic fundamental SU(N) color algebra, Tr(Ta Tb)=delta_ab/2.

Symbols are Einstein indices (exactly two occurrences mean a sum); integers
are fixed zero-based components. Fundamental and adjoint index spaces are
checked separately. Generator order is represented by endpoint connections
and ColorChain words, even though their indexed components commute.
"""
from collections import Counter
from functools import lru_cache

import sympy as sp

nc = sp.Symbol('nc', integer=True, positive=True)


def _index(index):
    index = sp.sympify(index)
    temporary = index.is_Mul and all(isinstance(x, sp.Dummy) for x in index.args)
    if not temporary and not isinstance(index, sp.Symbol) and not (index.is_Integer and index >= 0):
        raise ValueError('Color indices must be Symbols or nonnegative integer components')
    return index


class ColorDeltaF(sp.Function):
    nargs = 2
    is_real = True

    @classmethod
    def eval(cls, i, j):
        i, j = _index(i), _index(j)
        if i.is_Integer and j.is_Integer:
            return sp.Integer(i == j)
        if sp.default_sort_key(j) < sp.default_sort_key(i):
            return cls(j, i)


class ColorDeltaA(ColorDeltaF):
    """Adjoint Kronecker delta, with dimension Nc**2-1."""


class ColorT(sp.Function):
    nargs = 3
    is_commutative = True

    @classmethod
    def eval(cls, a, i, j):
        for index in (a, i, j):
            _index(index)

    def _eval_conjugate(self):
        a, i, j = self.args
        return type(self)(a, j, i)


class ColorF(sp.Function):
    nargs = 3
    is_real = True

    @classmethod
    def eval(cls, *indices):
        indices = tuple(_index(i) for i in indices)
        if len(set(indices)) != 3:
            return sp.S.Zero
        ordered = tuple(sorted(indices, key=sp.default_sort_key))
        if indices != ordered:
            sign = (-1)**sum(ordered.index(indices[i]) > ordered.index(indices[j])
                             for i in range(3) for j in range(i+1, 3))
            return sign*cls(*ordered)


class ColorD(sp.Function):
    nargs = 3
    is_real = True

    @classmethod
    def eval(cls, *indices):
        indices = tuple(_index(i) for i in indices)
        ordered = tuple(sorted(indices, key=sp.default_sort_key))
        if indices != ordered:
            return cls(*ordered)


class ColorTrace(sp.Function):
    """Ordered fundamental trace; ColorSimplify evaluates it and its sums."""
    is_commutative = True

    @classmethod
    def eval(cls, *indices):
        indices = tuple(_index(i) for i in indices)
        if len(indices) == 1:
            return sp.S.Zero
        if indices:
            rotations = [indices[i:]+indices[:i] for i in range(len(indices))]
            canonical = min(rotations, key=lambda x: tuple(sp.default_sort_key(i) for i in x))
            if indices != canonical:
                return cls(*canonical)

    def _eval_conjugate(self):
        return type(self)(*reversed(self.args))


class _ColorChain(sp.Function):
    nargs = 3
    is_commutative = True

    @classmethod
    def eval(cls, word, i, j):
        if not isinstance(word, sp.Tuple):
            raise TypeError('ColorChain word must be a tuple of adjoint indices')
        for index in (*word, i, j):
            _index(index)
        if not word:
            return ColorDeltaF(i, j)
        if len(word) == 1:
            return ColorT(word[0], i, j)

    def _eval_conjugate(self):
        word, i, j = self.args
        return _ColorChain(sp.Tuple(*reversed(word)), j, i)

    def _sympystr(self, printer):
        word, i, j = self.args
        return 'ColorChain('+', '.join(printer.doprint(a) for a in word)+', left='+\
            printer.doprint(i)+', right='+printer.doprint(j)+')'


def ColorChain(*word, left, right):
    """Ordered product of generators with open fundamental endpoints."""
    return _ColorChain(sp.Tuple(*word), sp.sympify(left), sp.sympify(right))


_TENSORS = (ColorDeltaF, ColorDeltaA, ColorT, ColorF, ColorD, ColorTrace, _ColorChain)


def _slots(tensor):
    if isinstance(tensor, ColorDeltaA):
        return (), tensor.args
    if isinstance(tensor, ColorDeltaF):
        return tensor.args, ()
    if isinstance(tensor, ColorT):
        return tensor.args[1:], tensor.args[:1]
    if isinstance(tensor, _ColorChain):
        return tensor.args[1:], tuple(tensor.args[0])
    return (), tensor.args


def _split(term, dimension):
    coefficient, tensors = sp.S.One, []
    for factor in sp.Mul.make_args(term):
        if isinstance(factor, _TENSORS):
            tensors.append(factor)
        elif factor.is_Pow and isinstance(factor.base, _TENSORS) and factor.exp.is_Integer and factor.exp >= 0:
            tensors.extend([factor.base]*int(factor.exp))
        elif factor.has(*_TENSORS):
            raise ValueError('Color reduction requires polynomial tensor factors, not functions or inverse tensors')
        else:
            coefficient *= factor
    fundamental, adjoint = Counter(), Counter()
    for tensor in tensors:
        slots = _slots(tensor)
        for counts, indices, limit in zip((fundamental, adjoint), slots, (dimension, dimension**2-1)):
            for index in indices:
                if isinstance(index, sp.Symbol):
                    counts[index] += 1
                elif limit.is_Integer and index >= limit:
                    raise ValueError('Fixed color index is outside the chosen SU(N) range')
    if fundamental.keys() & adjoint.keys():
        raise ValueError('A color label cannot be both fundamental and adjoint')
    counts = fundamental + adjoint
    if any(n > 2 for n in counts.values()):
        raise ValueError('A color index occurs more than twice in one term')
    if any(coefficient.has(index) or dimension.has(index) for index in counts):
        raise ValueError('A color index also occurs in scalar data or the group dimension')
    return coefficient, tensors, fundamental, adjoint


def _word(tensor):
    if isinstance(tensor, ColorT):
        return (tensor.args[0],), tensor.args[1:]
    if isinstance(tensor, _ColorChain):
        return tuple(tensor.args[0]), tensor.args[1:]
    if isinstance(tensor, ColorTrace):
        return tensor.args, None
    return None


def _build(word, ends):
    return ColorTrace(*word) if ends is None else ColorChain(*word, left=ends[0], right=ends[1])


def _adjoint_pair(first, second, index, dimension):
    """Fundamental Fierz identity on two occurrences, in open or closed words."""
    w1, e1 = _word(first)
    if second is None:
        p, q = [i for i, a in enumerate(w1) if a == index]
        before, middle, after = w1[:p], w1[p+1:q], w1[q+1:]
        return (ColorTrace(*middle)*_build(before+after, e1)
                - _build(before+middle+after, e1)/dimension)/2
    w2, e2 = _word(second)
    p, q = w1.index(index), w2.index(index)
    a, b, c, d = w1[:p], w1[p+1:], w2[:q], w2[q+1:]
    if e1 is None and e2 is None:
        leading = ColorTrace(*(b+a+d+c))
    elif e1 is None:
        leading = _build(c+b+a+d, e2)
    elif e2 is None:
        leading = _build(a+d+c+b, e1)
    else:
        leading = _build(a+d, (e1[0], e2[1]))*_build(c+b, (e2[0], e1[1]))
    return (leading-_build(a+b, e1)*_build(c+d, e2)/dimension)/2


def _step(coefficient, tensors, fundamental, adjoint, dimension):
    for pos, tensor in enumerate(tensors):
        if isinstance(tensor, (ColorDeltaF, ColorDeltaA)):
            counts = adjoint if isinstance(tensor, ColorDeltaA) else fundamental
            size = dimension**2-1 if isinstance(tensor, ColorDeltaA) else dimension
            i, j = tensor.args
            rest = tensors[:pos]+tensors[pos+1:]
            if i == j and isinstance(i, sp.Symbol):
                return coefficient*size*sp.prod(rest)
            for source, target in ((i, j), (j, i)):
                if isinstance(source, sp.Symbol) and counts[source] == 2:
                    return coefficient*sp.prod(t.xreplace({source: target}) for t in rest)
        if isinstance(tensor, ColorT) and tensor.args[1] == tensor.args[2] and isinstance(tensor.args[1], sp.Symbol):
            return sp.S.Zero
        if isinstance(tensor, _ColorChain) and tensor.args[1] == tensor.args[2] and isinstance(tensor.args[1], sp.Symbol):
            return coefficient*ColorTrace(*tensor.args[0])*sp.prod(t for i, t in enumerate(tensors) if i != pos)
        if isinstance(tensor, ColorD) and any(n == 2 for n in Counter(tensor.args).values()):
            repeated = next(a for a, n in Counter(tensor.args).items() if n == 2)
            if isinstance(repeated, sp.Symbol):
                return sp.S.Zero

    # Join fundamental endpoints before eliminating any adjoint sum.
    for index, count in fundamental.items():
        if count != 2:
            continue
        occurrences = [(pos, _word(t)) for pos, t in enumerate(tensors)
                       if _word(t) is not None and _word(t)[1] is not None and index in _word(t)[1]]
        if len(occurrences) == 2:
            (p, (wp, ep)), (q, (wq, eq)) = occurrences
            if ep[1] == index == eq[0]:
                joined = _build(wp+wq, (ep[0], eq[1]))
            elif eq[1] == index == ep[0]:
                joined = _build(wq+wp, (eq[0], ep[1]))
            else:
                raise ValueError('Fundamental index pairs must connect a row to a column')
            return coefficient*joined*sp.prod(t for i, t in enumerate(tensors) if i not in (p, q))

    for index, count in adjoint.items():
        if count != 2:
            continue
        positions = [i for i, t in enumerate(tensors) if index in _slots(t)[1]]
        if all(_word(tensors[i]) is not None for i in positions):
            p = positions[0]
            q = positions[1] if len(positions) == 2 else None
            replacement = _adjoint_pair(tensors[p], tensors[q] if q is not None else None, index, dimension)
            return coefficient*replacement*sp.prod(t for i, t in enumerate(tensors) if i not in positions)
        # Express structure constants through traces only when a contraction
        # needs them. Free f/d tensors remain compact. Subsequent Fierz steps
        # strictly remove summed adjoint slots, preventing rewrite cycles.
        for pos in positions:
            tensor = tensors[pos]
            if isinstance(tensor, (ColorF, ColorD)):
                a, b, c = tensor.args
                replacement = (-2*sp.I*(ColorTrace(a, b, c)-ColorTrace(b, a, c))
                               if isinstance(tensor, ColorF) else
                               2*(ColorTrace(a, b, c)+ColorTrace(b, a, c)))
                return coefficient*replacement*sp.prod(t for i, t in enumerate(tensors) if i != pos)
    return None


def _trace_value(word, dimension, expand_traces):
    if not word:
        return dimension
    if len(word) == 1:
        return sp.S.Zero
    if len(word) == 2:
        return ColorDeltaA(*word)/2
    if len(word) == 3:
        return (ColorD(*word)+sp.I*ColorF(*word))/4
    if not expand_traces:
        return ColorTrace(*word)
    a, b, *tail = word
    dummy = sp.Dummy('c')
    return (ColorDeltaA(a, b)*_trace_value(tuple(tail), dimension, True)/(2*dimension)
            + (ColorD(a, b, dummy)+sp.I*ColorF(a, b, dummy))
            *_trace_value((dummy, *tail), dimension, True)/2)


def ColorSimplify(expression, *, nc=nc, expand_traces=False):
    """Contract symbolic color indices in SU(N), preserving free indices.

    Nc is an integer >=2 or a symbolic parameter assumed to denote one.
    Integers used as indices are fixed components and are never summed.
    Free traces longer than three generators are retained by default;
    expand_traces=True decomposes them into delta, d and f tensors.
    """
    dimension = sp.sympify(nc)
    if (not isinstance(dimension, sp.Expr) or dimension.is_commutative is not True
            or dimension.is_integer is False or dimension.is_finite is False
            or (dimension-2).is_negative is True):
        raise ValueError('SU(N) requires an integer dimension of at least two')
    expression = sp.sympify(expression)
    if isinstance(expression, sp.MatrixBase):
        return expression.applyfunc(lambda x: ColorSimplify(x, nc=dimension, expand_traces=expand_traces))
    from .spinors import SpinorChain, map_chain_coefficients
    if expression.has(SpinorChain):
        return map_chain_coefficients(expression,
            lambda x: ColorSimplify(x, nc=dimension, expand_traces=expand_traces))
    from .general import DiracExpression
    if isinstance(expression, DiracExpression):
        return DiracExpression(*((ColorSimplify(c, nc=dimension, expand_traces=expand_traces), w)
                                 for c, w in expression.args))
    if expression.is_commutative is not True:
        raise TypeError('Color components require a scalar or a general Dirac expression')
    pending = list(sp.Add.make_args(sp.expand(expression)))
    finished = []
    while pending:
        term = pending.pop()
        coefficient, tensors, fundamental, adjoint = _split(term, dimension)
        replacement = _step(coefficient, tensors, fundamental, adjoint, dimension)
        if replacement is None:
            # Close the last two-generator trace *before* finishing: its
            # delta can still link to a free trace or a generator word.
            short = {t: _trace_value(t.args, dimension, False) for t in tensors
                     if isinstance(t, ColorTrace) and len(t.args) <= 2}
            if short:
                pending.extend(sp.Add.make_args(sp.expand(term.xreplace(short))))
            else:
                finished.append(term)
        else:
            pending.extend(sp.Add.make_args(sp.expand(replacement)))
    result = sp.Add(*finished)
    result = result.replace(lambda x: isinstance(x, ColorTrace),
                            lambda x: _trace_value(x.args, dimension, expand_traces))
    if dimension == 2:
        result = result.replace(lambda x: isinstance(x, ColorD), lambda x: sp.S.Zero)
    return sp.factor(result)


@lru_cache(maxsize=None)
def _explicit_structure(kind, a, b, c):
    from .color import Su3Generators
    matrices = Su3Generators()
    x, y, z = (matrices[i] for i in (a, b, c))
    return sp.simplify((-2*sp.I if kind == 'f' else 2)*sp.trace((x*y-y*x if kind == 'f' else x*y+y*x)*z))


def ColorToExplicit(expression):
    """Evaluate fixed-index SU(3) tensors with the existing exact generators.

    This is an independent numerical-component check, not the symbolic SU(N)
    algorithm. Bind every free index first; no sums are inferred here.
    """
    from .color import Su3Generators
    matrices = Su3Generators()
    expression = sp.sympify(expression)
    def evaluate(tensor):
        fundamental, adjoint = _slots(tensor)
        if any(not i.is_Integer for i in (*fundamental, *adjoint)):
            raise ValueError('Bind every color index before explicit SU(3) evaluation')
        if any(i >= 3 for i in fundamental) or any(i >= 8 for i in adjoint):
            raise ValueError('Fixed index outside SU(3) range')
        if isinstance(tensor, (ColorDeltaF, ColorDeltaA)):
            return sp.Integer(tensor.args[0] == tensor.args[1])
        if isinstance(tensor, (ColorF, ColorD)):
            return _explicit_structure('f' if isinstance(tensor, ColorF) else 'd', *map(int, tensor.args))
        word, ends = _word(tensor)
        matrix = sp.eye(3)
        for index in word:
            matrix *= matrices[int(index)]
        return sp.trace(matrix) if ends is None else matrix[int(ends[0]), int(ends[1])]
    return sp.simplify(expression.replace(lambda x: isinstance(x, _TENSORS), evaluate))
