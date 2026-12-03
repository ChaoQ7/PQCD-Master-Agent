"""Exact fundamental SU(3) generators and ordered fermion pairing signs."""
from functools import lru_cache
import sympy as sp


@lru_cache(maxsize=1)
def Su3Generators():
    """Eight generators, Tr(Ta Tb)=delta_ab/2 (ordering is documented by return)."""
    matrices = []
    for a in range(3):
        for b in range(a+1, 3):
            symmetric, antisymmetric = sp.zeros(3), sp.zeros(3)
            symmetric[a, b] = symmetric[b, a] = sp.S.Half
            antisymmetric[a, b], antisymmetric[b, a] = -sp.I/2, sp.I/2
            matrices.extend((symmetric, antisymmetric))
    matrices.extend((sp.diag(1, -1, 0)/2, sp.diag(1, 1, -2)/(2*sp.sqrt(3))))
    return tuple(sp.ImmutableMatrix(matrix) for matrix in matrices)


def ColorContraction():
    """Return sum_a Tr(Ta Ta), and the generators used to evaluate it."""
    matrices = Su3Generators()
    return sp.simplify(sum(sp.trace(t*t) for t in matrices)), matrices


def OrderedWickSign(pairs, barred_fields):
    """Sign of specified complete pairings in a given ordered fermion word.

    Field positions must be 0..2N-1, each appearing once; pairs are (left,right)
    with left<right. The caller supplies allowed contractions and flavors.
    This routine evaluates permutation signs and <bar(psi) psi>=-S only.
    """
    pairs = [tuple(pair) for pair in pairs]
    positions = [position for pair in pairs for position in pair]
    if sorted(positions) != list(range(2*len(pairs))) or any(l >= r for l, r in pairs):
        raise ValueError('Pairs must cover an ordered fermion word exactly once')
    barred = set(barred_fields)
    if not barred <= set(positions) or any((l in barred) == (r in barred) for l, r in pairs):
        raise ValueError('Each pair must contain one barred and one unbarred field')
    remaining = list(range(len(positions)))
    permutation = 1
    for left, right in pairs:
        i, j = remaining.index(left), remaining.index(right)
        permutation *= (-1)**(j-i-1)
        remaining.remove(left)
        remaining.remove(right)
    reversed_pairs = sum(left in barred for left, _ in pairs)
    return {'pairs': pairs, 'permutation_sign': permutation,
            'bar_first_pairs': reversed_pairs,
            'sign': sp.Integer(permutation*(-1)**reversed_pairs)}
