"""Configure once, apply explicitly; run with python -m pqcd_algebra_PY.examples.kinematic_simplifiers."""
import sympy as sp
from pqcd_algebra_PY import *
from pqcd_algebra_PY import (
    Fv, SP, GS, DiracTrace, AlgebraBackend,
    MassSimplify, OnShellSimplify, ScalarProductSimplify, MomentumSimplify, KinematicsCheck,
)


def main():
    p, q, total = (Fv(name) for name in ('p', 'q', 'total'))
    m = Symbol('m', positive=True)
    invariant = Symbol('s', real=True)

    # Each object captures its own configuration; nothing changes globally.
    mass = MassSimplify({p: m, q: 0}, values={m: 2})
    on_shell = OnShellSimplify({p: m, q: 0})
    inner = ScalarProductSimplify({(p, q): invariant})
    momentum = MomentumSimplify({total: p+q})
    check = KinematicsCheck(mass, on_shell, inner, momentum)
    print('Configuration:', check()['status'])

    for backend in ('helicity', 'general'):
        with AlgebraBackend(backend):
            original = DiracTrace(GS(total)*GS(total))
            result = mass(inner(on_shell(momentum(original))))
            print(backend, ':', result)
            assert Expand(result - (16+8*invariant)) == 0
            # Registration alone does not impose a shell on any momentum.
            assert mass(SP(p, p)) != 4
    print('Registered mass of p:', mass.mass(p))


if __name__ == '__main__':
    main()
