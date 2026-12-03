"""Extract dimensionful longitudinal omega and keep it distinct from hard scale t."""
import sympy as sp


def virtuality(argument, radius, variables, radial_names):
    """Optional longitudinal factor; None leaves the full argument unchanged."""
    omega=sp.simplify((argument/radius)**2)
    if any(omega.has(v) for v in variables if v.name in radial_names):
        return None
    return omega


def render(name, expression, arguments, printer):
    return ('// omega [GeV^2]; not Minkowski q^2 and not the hard scale t.\n'
            +'static double '+name+'('+arguments+') {\n    return '+printer(expression)+';\n}')


def hard_scales(evolution):
    return sorted({call.args[0] for call in evolution.atoms(sp.core.function.AppliedUndef)
                   if str(call.func)=='AlphaS'},key=str)
