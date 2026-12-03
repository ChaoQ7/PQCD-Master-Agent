"""Run with python -m pqcd_algebra_PY.examples.backend_switch."""
import sympy as sp
from pqcd_algebra_PY import *
from pqcd_algebra_PY import GS, DiracTrace, AlgebraBackend


def main():
    p, q = Symbols('p q')
    for mode in ('helicity','general'):
        with AlgebraBackend(mode):
            # Rebuild operators after switching: matrix or abstract word.
            result=DiracTrace(GS(p)*GS(q))
            print(f'{mode}: {result}')


if __name__=='__main__':
    main()
