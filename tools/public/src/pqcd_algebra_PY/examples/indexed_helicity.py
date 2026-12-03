"""Helicity gamma families with symbolic Lorentz slots and finite sums."""
import sympy as sp
from pqcd_algebra_PY import *
from pqcd_algebra_PY import (AlgebraBackend, Fv, GA, GS, DiracTrace, Contract,
                          U, oh, Bilinear)


def main():
    mu = Symbol('mu')
    with AlgebraBackend('helicity'):
        p = Fv('p')
        gamma = GA(mu)
        assert all(gamma.subs(mu, i) == GA(i) for i in range(4))
        print('Gamma family shape:', gamma.as_array().shape)
        print('Tr[gamma^mu slash(p)]:', DiracTrace(gamma*GS(p)))
        print('Tr[gamma^mu gamma_mu]:', DiracTrace(gamma*gamma))
        residual = (Contract(gamma*GS(p)*gamma) + 2*GS(p)).applyfunc(Simplify)
        assert residual == Zeros(4)
        print('Contraction residual:', residual)
        momentum = ImmutableMatrix([5, 0, 0, 4])
        u = U(momentum, oh, mass=3)
        current = Bilinear(u, gamma, u)
        assert all(current.subs(mu, i) == 2*momentum[i] for i in range(4))
        print('ubar gamma^mu u:', current)


if __name__ == '__main__':
    main()
