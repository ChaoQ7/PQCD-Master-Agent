"""Symbolic SU(N) color contractions and exact SU(3) component verification."""
import sympy as sp
from pqcd_algebra_PY import *
from pqcd_algebra_PY import (ColorT, ColorF, ColorTrace, ColorDeltaF, ColorDeltaA,
                          ColorSimplify, ColorToExplicit)


def main():
    a,b,c,d=Symbols('a b c d')
    i,j,k,l=Symbols('i j k l')
    n=Symbol('N',integer=True,positive=True)
    cf=ColorSimplify(ColorT(a,i,j)*ColorT(a,j,k),nc=n)
    ca=ColorSimplify(ColorF(a,c,d)*ColorF(b,c,d),nc=n)
    print('Fundamental Casimir:',cf)
    print('Adjoint Casimir:',ca)
    assert Factor(cf-(n*n-1)/(2*n)*ColorDeltaF(i,k)) == 0
    assert Factor(ca-n*ColorDeltaA(a,b)) == 0
    print('SU(3) total generator trace:',ColorSimplify(ColorTrace(a,a),nc=3))

    expression=ColorT(a,i,j)*ColorT(a,k,l)
    result=ColorSimplify(expression,nc=3)
    binding={i:0,j:1,k:1,l:0}
    explicit=sum(ColorToExplicit(expression.subs(binding | {a:index})) for index in range(8))
    residual=Simplify(result.subs(binding)-explicit)
    print('Explicit SU(3) Fierz comparison residual:',residual)
    assert residual == 0


if __name__ == '__main__':
    main()
