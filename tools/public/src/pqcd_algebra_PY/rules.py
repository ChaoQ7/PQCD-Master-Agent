"""Four-dimensional quark/gluon building blocks in Feynman gauge.

Color generators are separate. Full propagator helpers include their i phases;
numerator/denominator helpers do not, so graph normalization ledgers can count
phases exactly once. Positive epsilon must be supplied for full propagators.
"""
import sympy as sp
from .helicity import DG, UU
from .dirac import GA as _gamma, GS as _slash, SP


def QuarkNumerator(momentum, mass):
    """slash(p)+m, with momentum along the selected quark-line convention."""
    return _slash(momentum)+sp.sympify(mass)*UU


def PropagatorDenominator(momentum, mass=0, *, epsilon=0):
    """p^2-m^2+i epsilon; epsilon=0 supplies the real polynomial virtuality."""
    return SP(momentum, momentum)-sp.sympify(mass)**2+sp.I*epsilon


def QuarkPropagator(momentum, mass, *, epsilon):
    return sp.I*QuarkNumerator(momentum, mass)/PropagatorDenominator(momentum, mass, epsilon=epsilon)


def GluonPropagator(momentum, *, epsilon, mu=None, nu=None):
    """-i g^{mu nu}/(p^2+i epsilon), with color delta_ab stripped off."""
    if (mu is None) != (nu is None):
        raise ValueError('Supply both gluon Lorentz indices or neither')
    if mu is not None:
        from .general import MetricTensor
        metric=MetricTensor(sp.sympify(mu),sp.sympify(nu))
    else:
        metric=DG
    return -sp.I*metric/PropagatorDenominator(momentum, epsilon=epsilon)


def QuarkGluonVertex(mu, coupling):
    """i gs gamma^mu; multiply the color generator separately."""
    return sp.I*coupling*_gamma(mu)
