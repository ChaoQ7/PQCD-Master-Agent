"""Pseudoscalar LCDA projectors with explicit conventions and normalization.

These return stripped Dirac matrices. Factors i/sqrt(2Nc) are not included.
The caller chooses the wave functions, phases, momentum routing and precision.
"""
import sympy as sp
from .helicity import UU
from .dirac import GA as _gamma, GS as _slash
from .backend import GetBackend


def HeavyPseudoscalarProjector(momentum, mass, phi=1):
    """(slash(p)+M) gamma5 phi, the single leading B-LCDA convention."""
    result=(_slash(momentum)+sp.sympify(mass)*UU)*_gamma(5)*phi
    return result if GetBackend()=='general' else sp.ImmutableMatrix(result)


def LightPseudoscalarProjector(momentum, chiral_mass, phi_a, phi_p, phi_t,
                                v, n, *, tensor_sign=-1):
    """gamma5 [slash(p) phiA + m0 phiP + sign*m0 (slash(v)slash(n)-1) phiT].

    Supply v,n explicitly with v^2=n^2=0 and v.n=1. These constraints and
    the LCDA sign convention are physical input, not inferred by this function.
    """
    if tensor_sign not in (-1, 1):
        raise ValueError('tensor_sign must be -1 or +1')
    result=_gamma(5)*(_slash(momentum)*phi_a + chiral_mass*phi_p*UU
        + tensor_sign*chiral_mass*(_slash(v)*_slash(n)-UU)*phi_t)
    return result if GetBackend()=='general' else sp.ImmutableMatrix(result)
