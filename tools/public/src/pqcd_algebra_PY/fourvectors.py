"""Named, real Cartesian four-vectors for handwritten symbolic calculations."""
import keyword

import sympy as sp


_INDEX_NAMES = frozenset({'mu', 'nu', 'rho', 'sig', 'alpha', 'beta', 'lam', 'tau'})


def _validate_mass(mass):
    """Validate a candidate external-state mass without constraining momentum."""
    mass = sp.sympify(mass)
    if (not isinstance(mass, sp.Expr) or mass.is_commutative is not True
            or mass.is_real is False or mass.is_negative is True
            or mass.is_finite is False):
        raise ValueError('Mass must be a finite, real, nonnegative scalar')
    return mass


def _is_lorentz_index(value):
    value = sp.sympify(value)
    if value.is_Integer:
        return int(value) in range(4)
    return isinstance(value, sp.Symbol)


def _coerce_index(value):
    if isinstance(value, str):
        value = sp.Symbol(value)
    value = sp.sympify(value)
    if value.is_Integer and int(value) in range(4):
        return int(value)
    if _is_lorentz_index(value):
        return value
    raise ValueError('Lorentz component index must be 0..3 or a symbolic index')


def _coerce_vector(value):
    if isinstance(value, sp.MatrixBase):
        column = sp.ImmutableMatrix(value)
        if column.shape != (4, 1):
            raise ValueError('Four-vector must have shape (4, 1)')
        return column
    return Fv(value)


def Fv(name, other=None, *, mass=None):
    """Create a named four-vector or select one of its Lorentz components.

    Use p = Fv('p'), or declare a symbol p first and then call Fv(p).
    With a Lorentz index, ``Fv(p, mu)`` selects the component of momentum
    ``p``. Scalar products use ``SP(p, q)``; the second argument to Fv
    must be a Lorentz index.
    Components are named p_0, p_1, p_2, p_3, ordered as energy, px, py, pz.
    No mass shell, positive energy, or conservation constraint is imposed.
    Optional mass is validated only: the result remains a plain immutable
    column, with no stored mass or on-shell substitutions. Pass mass explicitly
    to U(momentum, spin, mass=mass) or V when constructing an external state.
    mass is not accepted for the two-argument scalar-product form.
    The argument supplies a name only; its scalar assumptions are not copied
    to components. Repeated names denote the same immutable column. Use subs
    to bind kinematics. Dummy symbols are rejected to avoid losing identity.
    """
    if other is not None:
        if mass is not None:
            raise TypeError('mass is only valid when creating a named four-vector')
        if isinstance(other, str) and other in _INDEX_NAMES:
            other = sp.Symbol(other)
        from .general import VectorComponent
        return VectorComponent(_coerce_vector(name), _coerce_index(other))
    if isinstance(name, sp.Symbol) and not isinstance(name, sp.Dummy):
        name = name.name
    if not isinstance(name, str) or not name.isidentifier() or name.startswith('_') or keyword.iskeyword(name):
        raise ValueError('Four-vector name must be a public identifier string or a named SymPy Symbol')
    if mass is not None:
        _validate_mass(mass)
    return sp.ImmutableMatrix([sp.Symbol(f'{name}_{i}', real=True) for i in range(4)])
