"""Shared four-dimensional algebra for manual and graph-driven PQCD work.

Importing this package does not load graphs, files, model clients or a channel.
See README.md for conventions and the runnable handwritten B->K example.
"""
import sympy as sp

from .helicity import (DG, UU, oh, th, dg, Sk, MinkowskiDot,
    LowerIndex, DiracBar, DiracAdjoint, Bilinear, ExplicitSpinSum, ContractLorentz,
    FromLightCone, ToLightCone, P, P1, Epsilon, U3, V3)
from .dirac import (GA, GS, SP, Sigma, Identity4, Metric, DiracTrace, Contract,
                    GluonContractedTrace, DiracSimplify, HelicitySimplify,
                    ChargeConjugation, DiracTranspose, ChargeConjugateTranspose)
from .color import Su3Generators, ColorContraction, OrderedWickSign
from .projectors import HeavyPseudoscalarProjector, LightPseudoscalarProjector
from .rules import (QuarkNumerator, PropagatorDenominator, QuarkPropagator,
                    GluonPropagator, QuarkGluonVertex)
from .projections import ProjectVector, TensorContraction, ProjectTensor
from .fourvectors import Fv
from .backend import GetBackend, SetBackend, AlgebraBackend
from .printing import FormatExpression
from .kinematics import (MassSimplify, OnShellSimplify, ScalarProductSimplify,
                         MomentumSimplify, KinematicsCheck)
from .spinors import (SpinorU, SpinorV, SpinorChain, SpinorSimplify,
                      SpinorCompleteness, SpinSum, SpinorToExplicit,
                      U, V, Ubar, Vbar)
from .sun import (nc, ColorT, ColorF, ColorD, ColorDeltaF, ColorDeltaA,
                  ColorTrace, ColorChain, ColorSimplify, ColorToExplicit)
# G(mu, nu) is the compact, copyable spelling of a symbolic metric tensor.
def G(mu, nu):
    from .general import MetricTensor
    return MetricTensor(sp.sympify(mu), sp.sympify(nu))


__all__ = [
    'DG', 'UU', 'oh', 'th', 'dg', 'Sk', 'MinkowskiDot',
    'LowerIndex', 'DiracBar', 'DiracAdjoint', 'Bilinear', 'ExplicitSpinSum',
    'ContractLorentz', 'FromLightCone', 'ToLightCone', 'P', 'P1', 'U', 'V', 'Ubar', 'Vbar',
    'Epsilon', 'U3', 'V3', 'GA', 'GS', 'SP', 'Sigma', 'G', 'Identity4', 'Metric',
    'DiracTrace', 'Contract', 'GluonContractedTrace', 'DiracSimplify',
    'HelicitySimplify',
    'ChargeConjugation', 'DiracTranspose', 'ChargeConjugateTranspose',
    'Su3Generators', 'ColorContraction', 'OrderedWickSign',
    'HeavyPseudoscalarProjector', 'LightPseudoscalarProjector',
    'QuarkNumerator', 'PropagatorDenominator', 'QuarkPropagator',
    'GluonPropagator', 'QuarkGluonVertex', 'ProjectVector',
    'TensorContraction', 'ProjectTensor', 'Fv',
    'GetBackend', 'SetBackend', 'AlgebraBackend',
    'FormatExpression',
    'MassSimplify', 'OnShellSimplify', 'ScalarProductSimplify',
    'MomentumSimplify', 'KinematicsCheck',
    'SpinorU', 'SpinorV', 'SpinorChain', 'SpinorSimplify',
    'SpinorCompleteness', 'SpinSum', 'SpinorToExplicit',
    'nc', 'ColorT', 'ColorF', 'ColorD', 'ColorDeltaF', 'ColorDeltaA',
    'ColorTrace', 'ColorChain', 'ColorSimplify', 'ColorToExplicit',
]

# Mathematical functions use the same canonical names as task expressions.
from .math_api import MATH_NAMES as _math_names
for _name, _value in _math_names.items():
    if _name not in globals():
        globals()[_name] = _value
        __all__.append(_name)
