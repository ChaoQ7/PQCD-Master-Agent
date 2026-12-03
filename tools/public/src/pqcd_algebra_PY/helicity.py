"""Four-dimensional conventions ported from 工作流/helicity.m.

The metric is (+---), gamma matrices carry upper Lorentz indices, and vectors
use (E, px, py, pz). U and V are 4x1 columns. With real on-shell parameters,
V(s) = -I*gamma(2)*conjugate(U(s)); its matrix helicity is -s.

This is a spin-algebra library, not a B-to-K amplitude/factorization backend.
"""

from __future__ import annotations

import argparse
import json
import keyword
from functools import lru_cache
from pathlib import Path

import sympy as sp

dg = (1, -1, -1, -1)
DG = sp.ImmutableMatrix(sp.diag(*dg))
UU = sp.ImmutableMatrix(sp.eye(4))
# Short, exact helicity labels; negative states use -oh and -th.
oh = sp.Rational(1, 2)
th = sp.Rational(3, 2)


def _index(value, allowed, name):
    value = sp.sympify(value)
    if value.is_Integer is not True or int(value) not in allowed:
        raise ValueError(f'{name} must be one of {tuple(allowed)}')
    return int(value)


def _spin(value, allowed):
    # Python's 1/2 and 3/2 are exact binary floats; accept those familiar inputs.
    value = sp.sympify(value)
    if value.is_Float:
        value = sp.Rational(value)
    if value not in allowed:
        raise ValueError(f'spin must be one of {allowed}')
    return value


def _imaginary_unit(ik):
    ik = sp.sympify(ik)
    if ik not in (sp.I, -sp.I):
        raise ValueError('ik must be sympy.I or -sympy.I')
    return ik


def _column(value, name='vector'):
    if isinstance(value, str):
        label = value
    elif isinstance(value, sp.Symbol) and not isinstance(value, sp.Dummy):
        label = value.name
    else:
        label = None
    if label is not None:
        if not label.isidentifier() or label.startswith('_') or keyword.iskeyword(label):
            raise ValueError(f'{name} name must be a public identifier')
        value = [sp.Symbol(f'{label}_{i}', real=True) for i in range(4)]
    column = sp.ImmutableMatrix(value)
    if column.shape != (4, 1):
        raise ValueError(f'{name} must have shape (4, 1), got {column.shape}')
    return column


def _matrix(value):
    matrix = sp.ImmutableMatrix(value)
    if matrix.shape != (4, 4):
        raise ValueError('Dirac operator must have shape (4, 4)')
    return matrix


@lru_cache(maxsize=None)
def Sk(index, ik=sp.I):
    """Original two-dimensional matrices sk[0] through sk[5]."""
    index = _index(index, range(6), 'Pauli/auxiliary index')
    ik = _imaginary_unit(ik)
    return sp.ImmutableMatrix((
        ((1, 0), (0, 1)), ((0, 1), (1, 0)), ((0, -ik), (ik, 0)),
        ((1, 0), (0, -1)), ((0, 0), (0, 0)), ((0, 1), (-1, 0)),
    )[index])


@lru_cache(maxsize=None)
def _gamma(index, ik=sp.I):
    """gamma^mu for mu=0,1,2,3; index 5 denotes gamma5."""
    index = _index(index, (0, 1, 2, 3, 5), 'Gamma index')
    ik = _imaginary_unit(ik)
    if index == 0:
        return sp.ImmutableMatrix(sp.kronecker_product(Sk(3, ik), Sk(0, ik)))
    if index == 5:
        return sp.ImmutableMatrix(sp.kronecker_product(Sk(1, ik), Sk(0, ik)))
    return sp.ImmutableMatrix(sp.kronecker_product(Sk(5, ik), Sk(index, ik)))


def _sigma(mu, nu, ik=sp.I):
    """sigma^{mu nu} = i [gamma^mu, gamma^nu]/2."""
    mu = _index(mu, range(4), 'mu')
    nu = _index(nu, range(4), 'nu')
    ik = _imaginary_unit(ik)
    return ik * (_gamma(mu, ik) * _gamma(nu, ik) - _gamma(nu, ik) * _gamma(mu, ik)) / 2


def _slash(momentum):
    """p_mu gamma^mu; valid for off-shell as well as on-shell momenta."""
    momentum = _column(momentum, 'four-momentum')
    return sp.ImmutableMatrix(sum(
        (dg[mu] * momentum[mu] * _gamma(mu) for mu in range(4)), sp.zeros(4)))


def MinkowskiDot(left, right):
    """Bilinear Minkowski contraction; no automatic complex conjugation."""
    return (_column(left).T * DG * _column(right))[0]


def LowerIndex(vector):
    return DG * _column(vector)


def DiracBar(spinor):
    """Return the 1x4 row psi^dagger gamma^0, using true conjugation."""
    from .spinors import ExternalSpinor, BarSpinor
    if isinstance(spinor, ExternalSpinor):
        return BarSpinor(spinor)
    if isinstance(spinor, BarSpinor):
        return spinor.state
    spherical = getattr(spinor, '_cpqcd_spherical', None)
    if spherical is not None:
        return _ExplicitSpinorBar(spinor, sp.Tuple(*spherical))
    return _column(spinor, 'spinor').H * _gamma(0)


class _ExplicitSpinorBar(sp.MatrixExpr):
    """A 1x4 explicit row retaining its source until requested simplification.

    Matrix entries remain the usual conjugated helicity entries. Keeping them
    lazy preserves the local mass-shell declaration through matrix products;
    as_explicit() is available whenever fully expanded entries are needed.
    """

    @property
    def shape(self):
        return (1, 4)

    def _entry(self, i, j, **kwargs):
        return (self.args[0].H * _gamma(0))[i, j]

    def _eval_adjoint(self):
        return _gamma(0) * self.args[0]

    def __mul__(self, other):
        if isinstance(other, (sp.MatrixBase, sp.MatrixExpr)):
            return _ExplicitSpinorProduct(self, other)
        return super().__mul__(other)

    def _sympystr(self, printer):
        return 'DiracBar(' + printer.doprint(self.args[0]) + ')'


class _ExplicitSpinorProduct(sp.MatrixExpr):
    """Unevaluated explicit matrix product preserving its spinor endpoints."""

    def __new__(cls, *matrices):
        # Validate shapes without multiplying adjacent explicit matrices.
        sp.MatMul(*matrices, evaluate=False)
        return sp.MatrixExpr.__new__(cls, *matrices)

    @property
    def shape(self):
        return (self.args[0].rows, self.args[-1].cols)

    def __mul__(self, other):
        if isinstance(other, (sp.MatrixBase, sp.MatrixExpr)):
            return type(self)(*self.args, other)
        return super().__mul__(other)

    def _entry(self, i, j, **kwargs):
        return sp.MatMul(*self.args).as_explicit()[i, j]

    def _sympystr(self, printer):
        return '*'.join('(' + printer.doprint(arg) + ')' for arg in self.args)


def _simplify_explicit_current(expression):
    """Evaluate an identical named external-state vector current by matrices.

    Return None for other operators/endpoints, which must use the ordinary
    explicit calculation. This never treats a transition current as 2*p.
    """
    from .indexed import ExplicitGamma

    if not isinstance(expression, _ExplicitSpinorProduct):
        return None
    coefficient, matrices = sp.MatMul(*expression.args, evaluate=False).as_coeff_matrices()
    if len(matrices) != 3 or not isinstance(matrices[0], _ExplicitSpinorBar):
        return None
    bar, operator, ket = matrices
    if ket != bar.args[0]:
        return None
    if isinstance(operator, ExplicitGamma) and operator.args[1] == sp.I:
        return coefficient * _spherical_current(bar.args[1], operator)
    for mu in range(4):
        sign = 1 if operator == _gamma(mu) else -1 if operator == -_gamma(mu) else 0
        if sign:
            slot = sp.Dummy('mu')
            current = _spherical_current(bar.args[1], ExplicitGamma(slot))
            return sign * coefficient * current.subs(slot, mu)
    return None


def DiracAdjoint(operator):
    from .general import DiracExpression
    if isinstance(operator, DiracExpression):
        from .spinors import operator_adjoint
        return operator_adjoint(operator)
    return _gamma(0) * _matrix(operator).H * _gamma(0)


def Bilinear(left_spinor, operator, right_spinor):
    from .spinors import ExternalSpinor, BarSpinor, SpinorChain
    if isinstance(left_spinor, (ExternalSpinor, BarSpinor)) or isinstance(right_spinor, ExternalSpinor):
        return SpinorChain(left_spinor, operator, right_spinor)
    from .indexed import ExplicitGamma
    spherical = getattr(left_spinor, '_cpqcd_spherical', None)
    if (left_spinor is right_spinor and spherical is not None
            and isinstance(operator, ExplicitGamma) and operator.args[1] == sp.I):
        return _spherical_current(spherical, operator)
    result = (DiracBar(left_spinor) * _matrix(operator) * _column(right_spinor))[0]
    from .indexed import has_explicit_indices, contract_explicit
    return contract_explicit(result, contract=False) if has_explicit_indices(result) else result


def _spherical_current(spherical, operator):
    """Evaluate the helicity matrices before converting the result to Cartesian components."""
    from .indexed import ExplicitComponent

    spin, mass, magnitude, theta, phi, px, py, pz = spherical
    k = sp.Dummy('k', positive=True)
    angle, azimuth = sp.Dummy('theta', real=True), sp.Dummy('phi', real=True)
    # Mass is a real nonnegative parameter of this external state even when
    # the user's symbol has no global assumptions. Do not mutate that symbol.
    physical_mass = sp.Dummy('mass', nonnegative=True)
    energy = sp.sqrt(physical_mass**2 + k**2)
    state = U(spin, energy, physical_mass, angle, azimuth, k)
    current = Bilinear(state, operator, state)
    coordinates = {
        k * sp.sin(angle) * sp.cos(azimuth): px,
        k * sp.sin(angle) * sp.sin(azimuth): py,
        k * sp.cos(angle): pz,
    }
    components = []
    for value in current.args[0]:
        value = sp.simplify(sp.radsimp(sp.trigsimp(sp.expand_complex(value))))
        value = value.subs(coordinates, simultaneous=True)
        value = sp.simplify(value.subs({physical_mass: mass, k: magnitude, angle: theta, azimuth: phi},
                                       simultaneous=True))
        components.append(value)
    return ExplicitComponent(sp.Tuple(*components), operator.args[0])


def ExplicitSpinSum(spinors):
    """Sum psi_s bar(psi_s), without averaging over external states."""
    return sp.ImmutableMatrix(sum(
        (_column(psi) * DiracBar(psi) for psi in spinors), sp.zeros(4)))


def ContractLorentz(left, right):
    """Sum g_mu_mu A^mu B^mu, preserving the matrix product order."""
    if len(left) != 4 or len(right) != 4:
        raise ValueError('Lorentz matrix families must each have four entries')
    return sp.ImmutableMatrix(sum(
        (dg[mu] * _matrix(left[mu]) * _matrix(right[mu]) for mu in range(4)),
        sp.zeros(4)))


def FromLightCone(momentum):
    """(p+, p-, px, py) -> (E, px, py, pz), with p+-=(E+-pz)/sqrt(2)."""
    plus, minus, px, py = _column(momentum)
    return sp.ImmutableMatrix([(plus + minus) / sp.sqrt(2), px, py,
                               (plus - minus) / sp.sqrt(2)])


def ToLightCone(momentum):
    energy, px, py, pz = _column(momentum)
    return sp.ImmutableMatrix([(energy + pz) / sp.sqrt(2),
                               (energy - pz) / sp.sqrt(2), px, py])


def P(p0, theta, phi, p):
    """Original Cartesian momentum constructor; angles are in radians."""
    p0, theta, phi, p = map(sp.sympify, (p0, theta, phi, p))
    return sp.ImmutableMatrix([p0, p * sp.sin(theta) * sp.cos(phi),
                               p * sp.sin(theta) * sp.sin(phi), p * sp.cos(theta)])


def P1(p0, theta, phi, p):
    """Original auxiliary (0, 2*px, 2*py, 2*pz), not a physical momentum."""
    result = P(p0, theta, phi, p)
    return sp.ImmutableMatrix([0, *(2 * entry for entry in result[1:])])


def _kinematics(p0, mass, theta, phi, p):
    values = tuple(map(sp.sympify, (p0, mass, theta, phi, p)))
    p0, mass, theta, phi, p = values
    if any(value.is_real is False for value in values):
        raise ValueError('Free spinors/polarizations require real kinematics')
    if p0.is_nonpositive is True or mass.is_negative is True or p.is_negative is True:
        raise ValueError('Require E>0, mass>=0 and |p|>=0')
    if sp.simplify(p0**2 - mass**2 - p**2).is_zero is False:
        raise ValueError('Free external state is not on shell: E^2 != M^2 + p^2')
    return values


def _momentum_spinor_args(momentum, spin, mass, theta, phi, p):
    """Resolve a Cartesian column, putting named momenta on the positive-energy shell."""
    if mass is None:
        raise TypeError('U/V(momentum, spin, mass=...) requires an explicit mass')
    if spin is None or any(value is not None for value in (theta, phi, p)):
        raise TypeError('Use U/V(momentum, spin, mass=..., ik=...) without spherical arguments')
    from .fourvectors import _validate_mass
    mass = _validate_mass(mass)
    energy, px, py, pz = _column(momentum, 'four-momentum')
    if isinstance(momentum, (str, sp.Symbol)):
        energy = sp.sqrt(mass**2 + px**2 + py**2 + pz**2)
    if any(component.is_real is False for component in (energy, px, py, pz)):
        raise ValueError('Free spinors require real four-momentum components')
    transverse2 = sp.simplify(px**2 + py**2)
    magnitude = sp.sqrt(sp.simplify(transverse2 + pz**2))
    # At rest choose the z spin axis. At either pole choose azimuth zero.
    # Piecewise also keeps later substitutions to these points well defined.
    theta = (sp.S.Zero if magnitude.is_zero is True else
             sp.Piecewise((0, sp.Eq(magnitude, 0)),
                          (sp.acos(pz / magnitude), True)))
    phi = (sp.S.Zero if transverse2.is_zero is True else
           sp.Piecewise((0, sp.Eq(transverse2, 0)),
                        (sp.atan2(py, px), True)))
    return spin, energy, mass, theta, phi, magnitude


def U(s, p0=None, mass=None, theta=None, phi=None, p=None, ik=sp.I):
    """Original u_s with its half-angle phases, as a 4x1 column.

    Symbolic E,M,p are allowed; callers must impose E^2=M^2+p^2 and real
    positive-energy kinematics. Provably invalid inputs are rejected.

    Both U(spin, E, mass, theta, phi, p_abs) and
    U(momentum, spin, mass=mass) are supported. The latter accepts a Cartesian
    four-column or a named momentum symbol (expanded to four real components).
    Named momenta use the positive-energy mass shell; explicit columns preserve
    their energy. Both use the principal atan2 azimuth.
    Its overall phase may differ from angles outside that branch by a sign.
    Unresolved symbolic mass-shell conditions remain caller assumptions.
    At rest the spin axis is z. The result is a spinor, not a four-momentum.
    """
    named_momentum = (isinstance(s, (str, sp.Symbol)) and p0 is not None
                      and theta is None and phi is None and p is None)
    named_components = _column(s, 'four-momentum') if named_momentum else None
    if isinstance(s, (sp.MatrixBase, list, tuple)) or named_momentum:
        s, p0, mass, theta, phi, p = _momentum_spinor_args(s, p0, mass, theta, phi, p)
    elif any(value is None for value in (p0, mass, theta, phi, p)):
        raise TypeError('Use U(spin, E, mass, theta, phi, p_abs) or U(momentum, spin, mass=...)')
    s = _spin(s, (oh, -oh))
    ik = _imaginary_unit(ik)
    p0, mass, theta, phi, p = _kinematics(p0, mass, theta, phi, p)
    if (p0 + mass).is_zero is True:
        raise ValueError('Spinor is singular at E+M=0')
    if s == oh:
        chi = sp.ImmutableMatrix([sp.cos(theta / 2),
                                  sp.exp(ik * phi) * sp.sin(theta / 2)])
    else:
        chi = sp.ImmutableMatrix([-sp.exp(-ik * phi) * sp.sin(theta / 2),
                                  sp.cos(theta / 2)])
    result = sp.sqrt(p0 + mass) * sp.exp(-ik * s * phi) * chi.col_join(
        (2 * s * p / (p0 + mass)) * chi)
    if named_momentum and ik == sp.I:
        result._cpqcd_spherical = (s, mass, p, theta, phi, *named_components[1:])
    return result


def V(s, p0=None, mass=None, theta=None, phi=None, p=None, ik=sp.I):
    """Original v_s; the helicity matrix acting on this column gives -s.

    Accepts the same spherical and Cartesian call forms and assumptions as U.
    """
    ik = _imaginary_unit(ik)
    state = U(s, p0, mass, theta, phi, p, -ik)
    result = -ik * _gamma(2, ik) * state
    if (ik == sp.I and isinstance(s, (str, sp.Symbol)) and p0 is not None
            and theta is None and phi is None and p is None):
        spin, energy, m, angle, azimuth, magnitude = _momentum_spinor_args(
            s, p0, mass, theta, phi, p)
        result._cpqcd_spherical = (spin, m, magnitude, angle, azimuth,
                                  *_column(s, 'four-momentum')[1:])
    return result


def Epsilon(s, p0, mass, theta, phi, p, ik=sp.I):
    """Vector polarization: s=+-1 transverse, 0 longitudinal, 3 timelike.

    For massless states only the transverse entries are defined. These
    external polarizations do not replace an internal gluon propagator.
    """
    s = _index(s, (-1, 0, 1, 3), 'polarization')
    ik = _imaginary_unit(ik)
    p0, mass, theta, phi, p = _kinematics(p0, mass, theta, phi, p)
    if s in (0, 3) and mass.is_zero is True:
        raise ValueError('Longitudinal/timelike polarization requires nonzero mass')
    if s == 3:
        return P(p0, theta, phi, p) / mass
    if s == 0:
        return sp.ImmutableMatrix([p / mass,
            p0 * sp.sin(theta) * sp.cos(phi) / mass,
            p0 * sp.sin(theta) * sp.sin(phi) / mass, p0 * sp.cos(theta) / mass])
    return sp.ImmutableMatrix([0,
        -s * sp.cos(theta) * sp.cos(phi) + ik * sp.sin(phi),
        -s * sp.cos(theta) * sp.sin(phi) - ik * sp.cos(phi),
        s * sp.sin(theta)]) / sp.sqrt(2)


def U3(s, p0, mass, theta, phi, p, ik=sp.I, i=None):
    """Original spin-3/2 vector-spinor.

    i=1..4 preserves Mathematica's component convention (1 is time).
    With i=None, return a 4x4 matrix whose rows are Lorentz components
    and whose columns are spinor components. This is not a Dirac operator.
    """
    s = _spin(s, (oh, -oh, th, -th))
    ik = _imaginary_unit(ik)
    if sp.sympify(mass).is_zero is True:
        raise ValueError('This spin-3/2 construction requires nonzero mass')
    terms = {
        oh: ((1 / sp.sqrt(3), -oh, 1), (sp.sqrt(sp.Rational(2, 3)), oh, 0)),
        -oh: ((sp.sqrt(sp.Rational(2, 3)), -oh, 0), (1 / sp.sqrt(3), oh, -1)),
        th: ((sp.S.One, oh, 1),),
        -th: ((sp.S.One, -oh, -1),),
    }[s]
    result = sp.ImmutableMatrix(sum((
        coefficient * Epsilon(vector_s, p0, mass, theta, phi, p, ik)
        * U(spinor_s, p0, mass, theta, phi, p, ik).T
        for coefficient, spinor_s, vector_s in terms), sp.zeros(4)))
    if i is None:
        return result
    i = _index(i, (1, 2, 3, 4), 'Mathematica component i')
    return result.row(i - 1).T


def V3(s, p0, mass, theta, phi, p, ik=sp.I, i=None):
    """Charge-conjugate spin-3/2 state, with the same layout as U3."""
    ik = _imaginary_unit(ik)
    state = U3(s, p0, mass, theta, phi, p, -ik, i)
    charge_action = -ik * _gamma(2, ik)
    return charge_action * state if i is not None else state * charge_action.T


def demo():
    """A symbolic spin-summed vector current, without B-to-K assumptions."""
    energy, px, py, pz, mass = sp.symbols('E p_x p_y p_z m', real=True)
    momentum = sp.ImmutableMatrix([energy, px, py, pz])
    current = [sp.simplify(sp.trace((_slash(momentum) + mass * UU) * _gamma(mu)))
               for mu in range(4)]
    return {
        'scope': 'four-dimensional helicity algebra; not B-to-K factorization',
        'sympy_version': sp.__version__,
        'metric': list(dg),
        'gamma5': sp.latex(_gamma(5)),
        'spin_summed_vector_current': [str(value) for value in current],
        'current_latex': sp.latex(sp.ImmutableMatrix(current)),
        'expected_current': '4 * (E, p_x, p_y, p_z)',
        'on_shell_interpretation': 'Tr[(slash(p)+m) gamma^mu] = sum_s bar(u_s) gamma^mu u_s',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Optional JSON file for the symbolic example')
    args = parser.parse_args()
    content = json.dumps(demo(), ensure_ascii=True, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(content + '\n', encoding='utf-8')
    print(content)


if __name__ == '__main__':
    main()
