"""Verify ubar gamma_mu u = 2 p_mu, separately for each lower index mu.

Run: python -B -X utf8 -m pqcd_algebra_PY.examples.spinor_current
GA(mu) is gamma^mu; dg[mu]*GA(mu) is gamma_mu. No Lorentz sum is taken
when forming the four current components. U/V return 4x1 spinors.
"""

from pqcd_algebra_PY import ExpandComplex, Radsimp
from pqcd_algebra_PY import *

from pqcd_algebra_PY import (
    GA, P, U, AlgebraBackend, Bilinear, dg, Fv, LowerIndex, oh,
)


def _simplify(value):
    # Resolve exp(+-i*phi) before checking the two-helicity sum.
    return Simplify(Radsimp(Trigsimp(ExpandComplex(value))))


def calculate():
    m = Symbol('m', positive=True)
    k = Symbol('k', nonnegative=True)
    theta, phi = Symbols('theta phi', real=True)
    energy = Sqrt(m**2 + k**2)
    momentum = P(energy, theta, phi, k)
    with AlgebraBackend('helicity'):
        u = U(oh, energy, m, theta, phi, k)
        current = Matrix([
            Bilinear(u, dg[mu] * GA(mu), u) for mu in range(4)
        ]).applyfunc(_simplify)
        residual = (current - 2 * LowerIndex(momentum)).applyfunc(Simplify)
        other = U(-oh, energy, m, theta, phi, k)
        summed = (current + Matrix([
            Bilinear(other, dg[mu] * GA(mu), other) for mu in range(4)
        ])).applyfunc(_simplify)
        sum_residual = (summed - 4 * LowerIndex(momentum)).applyfunc(Simplify)

        # Fv does not impose a mass shell. Bind on-shell kinematics for U/V.
        named = Fv('p', mass=m)
        along_z = named.subs(dict(zip(named, (energy, 0, 0, k))))
        compact = U(along_z, oh, mass=m)
        compact_current = Matrix([
            Bilinear(compact, dg[mu] * GA(mu), compact) for mu in range(4)
        ]).applyfunc(Simplify)
        compact_residual = (compact_current - 2 * LowerIndex(along_z)).applyfunc(Simplify)
    return current, residual, summed, sum_residual, compact_residual


def main():
    current, residual, summed, sum_residual, compact_residual = calculate()
    print('J_lower (+oh) =', current)
    print('J_lower - 2*p_lower =', residual)
    print('J_lower (+oh and -oh summed) =', summed)
    print('spin sum - 4*p_lower =', sum_residual)
    print('U(p, oh, mass=m) current residual =', compact_residual)
    if any(value != Zeros(4, 1) for value in (residual, sum_residual, compact_residual)):
        raise AssertionError('Spinor current identity failed')


if __name__ == '__main__':
    main()
