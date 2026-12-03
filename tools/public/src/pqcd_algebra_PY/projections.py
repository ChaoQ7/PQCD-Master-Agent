"""Covariant coefficient extraction with reconstruction residuals."""
import sympy as sp
from .helicity import dg, MinkowskiDot


def ProjectVector(current, basis):
    """Solve A=sum_i c_i p_i by Gram inversion; return (coefficients,residual)."""
    current = sp.ImmutableMatrix(current)
    basis = tuple(sp.ImmutableMatrix(vector) for vector in basis)
    if not basis:
        raise ValueError('At least one basis vector is required')
    gram = sp.Matrix([[MinkowskiDot(a, b) for b in basis] for a in basis])
    contractions = sp.Matrix([MinkowskiDot(a, current) for a in basis])
    coefficients = tuple(sp.factor(c) for c in gram.inv()*contractions)
    reconstructed = sum((c*p for c,p in zip(coefficients,basis)), sp.zeros(4,1))
    return coefficients, (current-reconstructed).applyfunc(lambda value: sp.factor(sp.simplify(value)))


def TensorContraction(left, right):
    """A^{mu nu} B_{mu nu}, Bilinear (no complex conjugation)."""
    left, right = sp.ImmutableMatrix(left), sp.ImmutableMatrix(right)
    if left.shape != (4,4) or right.shape != (4,4):
        raise ValueError('Rank-two Lorentz tensors require shape (4,4)')
    return sum(dg[mu]*dg[nu]*left[mu,nu]*right[mu,nu]
               for mu in range(4) for nu in range(4))


def ProjectTensor(current, basis):
    """Project on one rank-two basis; return (coefficient,residual)."""
    current, basis = sp.ImmutableMatrix(current), sp.ImmutableMatrix(basis)
    denominator = sp.factor(TensorContraction(basis,basis))
    if denominator == 0:
        raise ValueError('Degenerate tensor projection basis')
    coefficient = sp.factor(TensorContraction(basis,current)/denominator)
    return coefficient, (current-coefficient*basis).applyfunc(lambda value: sp.factor(sp.simplify(value)))
