"""Termwise four-dimensional Einstein contraction of scalar and Dirac tensors.

Symbolic indices are upper slots; each repeated pair includes one Minkowski
metric. Integer indices are fixed components. No explicit Dirac matrices or
component summation are used by these contraction rules.
"""
from collections import Counter
from itertools import permutations

import sympy as sp

from .general import (DiracExpression, Gamma, Gamma5, Slash, MetricTensor,
                      VectorComponent, EpsilonProduct, dot, normalize,
                      _normal_gamma5)

TENSORS = (MetricTensor, VectorComponent, EpsilonProduct)


def _slots(tensor):
    if isinstance(tensor, MetricTensor):
        return tensor.args
    if isinstance(tensor, VectorComponent):
        return (tensor.args[1],)
    if isinstance(tensor, EpsilonProduct):
        return tuple(t.args[0] for t in tensor.args if isinstance(t, Gamma))
    if isinstance(tensor, Gamma):
        return tensor.args
    return ()


def _split(coefficient, word):
    """Expand additive scalar coefficients; keep multiplicities of tensor powers."""
    for term in sp.Add.make_args(sp.expand(coefficient)):
        scalar, tensors = sp.S.One, []
        for factor in sp.Mul.make_args(term):
            base, exponent = factor.as_base_exp()
            if isinstance(base, TENSORS):
                indexed = bool(_counts([base], ()))
                if exponent.is_Integer is not True or exponent < 0:
                    if indexed:
                        raise ValueError('Indexed tensors require nonnegative integer powers')
                    scalar *= factor
                else:
                    tensors.extend([base] * int(exponent))
            elif factor.has(*TENSORS):
                if any(_counts([t], ()) for t in factor.atoms(*TENSORS)):
                    raise ValueError('Indexed tensor coefficients must be polynomial tensor expressions')
                # Fully contracted epsilon objects are ordinary scalars,
                # including inside functions and denominator expressions.
                scalar *= factor
            else:
                scalar *= factor
        if scalar != 0:
            yield scalar, tensors, tuple(word)


def _counts(tensors, word):
    counts = Counter()
    for obj in (*tensors, *word):
        for index in _slots(obj):
            if isinstance(index, sp.Symbol):
                counts[index] += 1
            elif index not in range(4):
                raise ValueError('Lorentz indices must be symbols or components 0..3')
    return counts


def _gamma_pair(scalar, tensors, word, index):
    word, axial, sign = _normal_gamma5(word)
    a, b = [i for i, token in enumerate(word) if token == Gamma(index)]
    before, inner, after = word[:a], word[a+1:b], word[b+1:]
    tail = after + ((Gamma5(),) if axial else ())
    yield scalar*sign*4*(-1)**len(inner), tensors, before+inner+tail
    for j, token in enumerate(inner):
        reordered = inner[:j]+inner[j+1:]+(token,)
        yield scalar*sign*2*(-1)**j, tensors, before+reordered+tail


def _epsilon_pair(scalar, tensors, word, first, second, index):
    left, right = tensors[first], tensors[second]
    a, b = left.args.index(Gamma(index)), right.args.index(Gamma(index))
    x, y = left.args[:a]+left.args[a+1:], right.args[:b]+right.args[b+1:]
    remaining = [t for i, t in enumerate(tensors) if i not in (first, second)]
    for order in permutations(range(3)):
        inversions = sum(order[i] > order[j] for i in range(3) for j in range(i+1, 3))
        coefficient = -scalar*(-1)**(a+b+inversions)
        coefficient *= sp.prod(dot(x[i], y[order[i]]) for i in range(3))
        yield from _split(coefficient*sp.prod(remaining), word)


def _epsilon_gamma(scalar, tensors, word, epsilon_pos, gamma_pos, index):
    Epsilon = tensors[epsilon_pos]
    pos = Epsilon.args.index(Gamma(index))
    a, b, c = Epsilon.args[:pos]+Epsilon.args[pos+1:]
    remaining = tensors[:epsilon_pos]+tensors[epsilon_pos+1:]
    before, after = word[:gamma_pos], word[gamma_pos+1:]
    phase = scalar*sp.I*(-1)**(3-pos)
    # Dual of the antisymmetrized triple Clifford product in (+---).
    for coefficient, middle in ((1, (a,b,c)), (-dot(a,b), (c,)),
                                (dot(a,c), (b,)), (-dot(b,c), (a,))):
        yield from _split(phase*coefficient*sp.prod(remaining),
                          before+middle+(Gamma5(),)+after)


def _step(scalar, tensors, word, index):
    # A metric raises/lowers the paired slot, preserving all other indices.
    for pos, tensor in enumerate(tensors):
        if isinstance(tensor, MetricTensor) and index in tensor.args:
            other = tensor.args[1] if tensor.args[0] == index else tensor.args[0]
            remaining = tensors[:pos]+tensors[pos+1:]
            if other == index:
                yield scalar*4, remaining, word
            else:
                replacement = {index: other}
                yield from _split(scalar*sp.prod(t.xreplace(replacement) for t in remaining),
                                  tuple(t.xreplace(replacement) for t in word))
            return

    tensor_positions = [i for i, t in enumerate(tensors) if index in _slots(t)]
    gamma_positions = [i for i, t in enumerate(word) if t == Gamma(index)]
    if len(gamma_positions) == 2:
        yield from _gamma_pair(scalar, tensors, word, index)
        return

    for pos in tensor_positions:
        tensor = tensors[pos]
        if isinstance(tensor, VectorComponent):
            vector = tensor.args[0]
            remaining = tensors[:pos]+tensors[pos+1:]
            if gamma_positions:
                at = gamma_positions[0]
                yield scalar, remaining, word[:at]+(Slash(vector),)+word[at+1:]
            else:
                other_pos = next(i for i in tensor_positions if i != pos)
                other = tensors[other_pos]
                remaining = [t for i, t in enumerate(tensors) if i not in (pos, other_pos)]
                if isinstance(other, VectorComponent):
                    value = dot(Slash(vector), Slash(other.args[0]))
                else:
                    value = other.xreplace({Gamma(index): Slash(vector)})
                yield from _split(scalar*value*sp.prod(remaining), word)
            return

    if len(tensor_positions) == 2:
        yield from _epsilon_pair(scalar, tensors, word, *tensor_positions, index)
        return
    if len(tensor_positions) == 1 and len(gamma_positions) == 1:
        yield from _epsilon_gamma(scalar, tensors, word, tensor_positions[0], gamma_positions[0], index)
        return
    raise ValueError('Unsupported pair of Lorentz index slots')


def contract(expression, index=None):
    """Contract each monomial separately, preserving terms independent of index.

    With no index, contract every symbolic pair and retain single free slots.
    With an index, a single occurrence is an error; zero occurrences are kept.
    More than two occurrences per monomial are ambiguous Einstein notation.
    """
    if index is not None and not isinstance(index, sp.Symbol):
        raise ValueError('A contraction index must be a SymPy Symbol')
    if isinstance(expression, sp.MatrixBase):
        return expression.applyfunc(lambda entry: contract(entry, index))
    expression = normalize(expression)
    is_dirac = isinstance(expression, DiracExpression)
    polynomial = expression if is_dirac else DiracExpression.scalar(expression)
    pending = [term for c, word in polynomial.args for term in _split(c, word)]
    result = DiracExpression()
    while pending:
        scalar, tensors, word = pending.pop()
        counts = _counts(tensors, word)
        invalid = [i for i, n in counts.items() if n > 2]
        if invalid:
            raise ValueError('More than two occurrences of Lorentz index: '+', '.join(map(str, invalid)))
        # Reusing a Lorentz label inside ordinary scalar/momentum data is not
        # an index contraction, and must never be silently substituted.
        for label in counts:
            if scalar.has(label) or any(isinstance(t, Slash) and t.has(label) for t in word):
                raise ValueError('Lorentz index also occurs in scalar or momentum data: '+str(label))
            for tensor in tensors:
                vectors = ((tensor.args[0],) if isinstance(tensor, VectorComponent) else
                           tuple(t.args[0] for t in tensor.args if isinstance(t, Slash))
                           if isinstance(tensor, EpsilonProduct) else ())
                if any(v.has(label) for v in vectors):
                    raise ValueError('Lorentz index also occurs in momentum data: '+str(label))
        if index is not None:
            if counts[index] == 1:
                raise ValueError('Selected Lorentz index must occur twice in each dependent term')
            selected = index if counts[index] == 2 else None
        else:
            candidates = [i for i, n in counts.items() if n == 2]
            selected = min(candidates, key=sp.default_sort_key) if candidates else None
        if selected is None:
            result += DiracExpression((scalar*sp.prod(tensors), word))
        else:
            pending.extend(_step(scalar, tensors, word, selected))
    result = normalize(result)
    if not is_dirac:
        return sp.factor(sum(c for c, _ in result.args))
    return result
