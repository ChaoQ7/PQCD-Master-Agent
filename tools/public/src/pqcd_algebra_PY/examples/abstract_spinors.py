"""General external states, endpoint equations and an explicit spin-sum check."""

from pqcd_algebra_PY import Conjugate
import itertools
from pqcd_algebra_PY import *
from pqcd_algebra_PY import (
    Fv, GA, GS, SpinorU, SpinorSimplify, SpinSum, SpinorToExplicit,
    Bilinear, AlgebraBackend, oh,
)


def main():
    p, q = Fv('p'), Fv('q')
    m = Symbol('m', positive=True)
    s, t = Symbols('s t')
    with AlgebraBackend('general'):
        incoming = SpinorU(p, s, mass=m)
        outgoing = SpinorU(q, t, mass=m)
        current = Bilinear(outgoing, GA(0), incoming)
        residual = SpinorSimplify(Bilinear(outgoing, GA(0)*GS(p), incoming)-m*current)
        print('Endpoint Dirac-equation residual:', residual)
        assert residual == 0

        summed = SpinSum(current*Conjugate(current), incoming, outgoing)
        averaged = SpinSum(current*Conjugate(current), incoming, outgoing, average=(incoming,))
        print('Spin sum:', summed)
        print('Initial spin average:', averaged)

        binding = dict(zip(p, (5,0,0,4))) | dict(zip(q, (5,4,0,0))) | {m:3}
        explicit = sum(abs(SpinorToExplicit(current.subs(binding | {s:h,t:k})))**2
                       for h,k in itertools.product((oh,-oh),repeat=2))
        residual = Simplify(summed.subs(binding).doit()-explicit)
        print('Explicit helicity comparison residual:', residual)
        assert residual == 0


if __name__ == '__main__':
    main()
