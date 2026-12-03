"""Export already-derived Fourier kernels and distances; never transform twice."""
import sympy as sp


def separate(body, kernel, evolution, variables, radial_names):
    measure=sp.Mul(*(v for v in variables if v.name in radial_names and body!=0))
    numerator=sp.cancel(body/(kernel*evolution*measure)) if body!=0 else sp.Integer(0)
    if numerator.has(sp.besseli,sp.besselk,sp.besselj,sp.bessely,sp.hankel1,sp.hankel2,sp.Heaviside):
        raise ValueError('Fourier kernel remains in numerator')
    if any(str(f.func) in ('AlphaS','Threshold','SudakovS','QuarkRG','CappedExp')
           for f in numerator.atoms(sp.core.function.AppliedUndef)):
        raise ValueError('Evolution factor remains in numerator')
    if sp.cancel(body-numerator*kernel*evolution*measure)!=0:
        raise ValueError('Numerator/kernel/measure decomposition mismatch')
    return numerator,measure


def distance(name, radius, arguments):
    return 'static double '+name+'('+arguments+') {\n    return '+radius.name+';\n}'
