"""Four-dimensional Dirac operations for explicit and abstract calculations.

GA takes component indices 0..3 (5 means gamma5), or symbolic Lorentz indices
in either backend. Four-vectors are contravariant Cartesian
columns. Products use *, and abstract simplification contracts Einstein pairs.
"""
from functools import lru_cache
from itertools import combinations

import sympy as sp

from .helicity import (DG, UU, dg, _gamma, _slash, MinkowskiDot, _sigma,
                      ContractLorentz)

from .backend import GetBackend


def GA(index, ik=sp.I):
    if GetBackend() == 'general':
        if ik != sp.I:
            raise ValueError('general uses the fixed gamma5=i gamma0 gamma1 gamma2 gamma3 convention')
        from .general import gamma
        return gamma(index)
    if isinstance(sp.sympify(index), sp.Symbol):
        from .indexed import ExplicitGamma
        return ExplicitGamma(index, ik)
    return _gamma(index, ik)


def GS(momentum):
    if GetBackend() == 'general':
        from .general import _slash as general_slash
        return general_slash(momentum)
    return _slash(momentum)


def SP(left, right):
    if GetBackend() == 'general':
        from .general import scalar_product
        return scalar_product(left,right)
    return MinkowskiDot(left, right)


def Sigma(mu, nu, ik=sp.I):
    if GetBackend() == 'general':
        from .general import Gamma
        Gamma(mu); Gamma(nu)
        return ik*(GA(mu,ik)*GA(nu,ik)-GA(nu,ik)*GA(mu,ik))/2
    if any(isinstance(sp.sympify(i), sp.Symbol) for i in (mu, nu)):
        from .indexed import ExplicitGamma
        left, right = ExplicitGamma(mu, ik), ExplicitGamma(nu, ik)
        return ik*(left*right-right*left)/2
    return _sigma(mu,nu,ik)
Identity4 = UU
Metric = DG


def ChargeConjugation():
    """C=i gamma2 gamma0; C.T=C^-1=-C in the fixed convention."""
    return sp.I * GA(2) * GA(0)


def DiracTranspose(expression):
    """Ordinary transpose; scalars are not complex-conjugated."""
    from .general import DiracExpression, transpose
    if isinstance(expression, DiracExpression):
        return transpose(expression)
    return sp.transpose(expression)


def ChargeConjugateTranspose(expression):
    """C M.T C^-1, preserving scalar coefficients including i."""
    from .general import DiracExpression, charge_conjugate_transpose
    if isinstance(expression, DiracExpression):
        return charge_conjugate_transpose(expression)
    C = ChargeConjugation()
    return -C * DiracTranspose(expression) * C


def DiracTrace(*operators, form=None, momenta=None, contract=True):
    """Trace and simplify an ordered matrix chain (empty trace = 4).

    form='vector' requests checked scalar-product notation SP(p, q).
    form='raw' is an internal/performance option for callers doing their own
    expansion; the default always combines and factors component expressions.
    In either mode symbolic repeated indices are contracted by default;
    contract=False requests an unsummed trace of component slots.
    """
    from .general import DiracExpression, trace
    from .indexed import has_explicit_indices, contract_explicit
    abstract = any(isinstance(op, DiracExpression) for op in operators)
    indexed = any(has_explicit_indices(op) for op in operators)
    if abstract or (GetBackend()=='general' and not indexed):
        if form not in (None, 'components', 'vector', 'raw'):
            raise ValueError('Trace form must be components, vector or raw')
        product=DiracExpression.scalar(1)
        for operator in operators:
            product=product*operator
        return trace(product,components=form in ('components','raw'),contract=contract,
                     factor=form != 'raw')
    form = form or 'components'
    if form not in ('components', 'vector', 'raw'):
        raise ValueError('Trace form must be components, vector or raw')
    product = UU
    for operator in operators:
        matrix = sp.ImmutableMatrix(operator)
        if matrix.shape != (4, 4):
            raise ValueError('DiracTrace requires 4x4 operators')
        product = product * matrix
    result = sp.trace(product)
    if indexed:
        result = contract_explicit(result, contract=contract)
    if form == 'raw':
        return result
    result = sp.factor(result)
    if form == 'vector':
        from .lorentz import vector_form
        return vector_form(result, momenta=momenta)
    return result


def Contract(left, right=None, *, index=None):
    """Contract repeated symbolic Lorentz indices, or two operator families.

    Contract(expr) contracts each repeated pair in each additive monomial.
    index=mu selects only that index, preserving terms independent of mu.
    Two callable/length-four families retain their metric-weighted sum API.
    """
    from .indexed import has_explicit_indices, contract_explicit
    if any(has_explicit_indices(value) for value in (left, right)):
        if index is not None and right is not None:
            raise ValueError('Use Contract(expression, index=symbol) for a repeated Lorentz index')
        return contract_explicit(left if right is None else left*right, index)
    from .spinors import SpinorChain, contract_chains
    if any(isinstance(value, sp.Basic) and value.has(SpinorChain) for value in (left, right)):
        if index is not None and (right is not None or not isinstance(index, sp.Symbol)):
            raise ValueError('Use Contract(expression, index=symbol) for a repeated Lorentz index')
        return contract_chains(left if right is None else left*right, index)
    from .general import DiracExpression, simplify as general_simplify
    from .contraction import contract as contract_tensors
    def finish(expression, selected=None):
        result=contract_tensors(expression, selected)
        # A selected contraction must leave other repeated labels unsummed.
        return general_simplify(result, contract=False) if isinstance(result, DiracExpression) else result
    if index is not None:
        if right is not None or not isinstance(index,sp.Symbol):
            raise ValueError('Use Contract(expression, index=symbol) for a repeated Lorentz index')
        return finish(left,index)
    if right is None:
        return finish(left)
    families = (callable(left) or isinstance(left, (list, tuple, sp.MatrixBase)),
                callable(right) or isinstance(right, (list, tuple, sp.MatrixBase)))
    if not any(families):
        return finish(left*right)
    if not all(families):
        raise ValueError('Provide two operator families or two tensor expressions')
    left = [left(mu) for mu in range(4)] if callable(left) else left
    right = [right(mu) for mu in range(4)] if callable(right) else right
    if len(left)!=4 or len(right)!=4:
        raise ValueError('Lorentz matrix families must each have four entries')
    if any(isinstance(x,DiracExpression) for x in (*left,*right)):
        return sum((dg[mu]*DiracExpression.coerce(left[mu])*right[mu] for mu in range(4)),DiracExpression())
    return ContractLorentz(left, right)


def GluonContractedTrace(left, right):
    """Tr[gamma^rho left gamma_rho right]; scalar propagator not included."""
    return DiracTrace(Contract(lambda rho: GA(rho)*left,
                              lambda rho: GA(rho)*right))


def DiracSimplify(expression, *, contract=True):
    """Normalize momenta, contract symbolic index pairs, and simplify Clifford words.

    contract=False keeps repeated labels as unsummed component slots.
    """
    from .helicity import _ExplicitSpinorBar, _simplify_explicit_current
    from .indexed import ExplicitComponent, has_explicit_indices, contract_explicit
    current = _simplify_explicit_current(expression)
    if current is not None:
        # The matrix calculation used the external state's positive-energy
        # shell. Restore compact vector notation only for that local result.
        mass = expression.args[0].args[1][1]
        def restore_component(values, slot):
            component = ExplicitComponent(values, slot)
            formal = _component_form(component, on_shell_mass=mass)
            return component if formal is None else formal
        current = current.replace(ExplicitComponent, restore_component)
        return DiracSimplify(current, contract=contract)
    if isinstance(expression, sp.MatrixExpr) and expression.has(_ExplicitSpinorBar):
        expression = expression.as_explicit()
    if has_explicit_indices(expression):
        return contract_explicit(expression, contract=contract)
    from .spinors import SpinorChain, SpinorSimplify
    if isinstance(expression, sp.Basic) and expression.has(SpinorChain):
        return SpinorSimplify(expression, contract=contract)
    from .general import DiracExpression, normalize, simplify as general_simplify
    if isinstance(expression,DiracExpression):
        return general_simplify(expression,contract=contract)
    from .contraction import contract as contract_tensors
    def simplify(value):
        value=contract_tensors(value) if contract else normalize(value)
        return sp.factor(sp.simplify(value))
    return expression.applyfunc(simplify) if isinstance(expression, sp.MatrixBase) else simplify(expression)


@lru_cache(maxsize=1)
def _explicit_clifford_basis():
    """Return the inverse map for the fixed 16-element Dirac matrix basis."""
    matrices = [UU]
    descriptors = [('scalar',)]
    for mu in range(4):
        matrices.append(_gamma(mu))
        descriptors.append(('vector', mu))
    for mu, nu in combinations(range(4), 2):
        matrices.append(_gamma(mu) * _gamma(nu))
        descriptors.append(('tensor', mu, nu))
    for mu in range(4):
        matrices.append(_gamma(mu) * _gamma(5))
        descriptors.append(('axial', mu))
    matrices.append(_gamma(5))
    descriptors.append(('pseudoscalar',))
    columns = sp.Matrix.hstack(*(sp.Matrix(16, 1, list(matrix)) for matrix in matrices))
    return tuple(descriptors), sp.ImmutableMatrix(columns.inv())


def HelicitySimplify(expression, *, contract=True):
    """Convert explicit helicity matrices and vector components to formal notation.

    Recognizable on-shell vector components return a formal named momentum;
    its positive-energy mass shell remains a condition of the external state.
    Other inputs are passed through :func:`DiracSimplify`, including the
    usual contraction of repeated symbolic Lorentz indices.  A resulting 4x4
    matrix is then decomposed exactly in the complete four-dimensional Dirac
    basis.  Vector and axial-vector coefficients are recombined into named
    slashed momenta where possible, so an explicit matrix such as
    ``gamma^mu slash(p) gamma_mu`` is returned as ``(-2)*GS(p)``.

    The returned ``DiracExpression`` remains algebraic: it can be traced,
    simplified, substituted, or converted back with ``.as_explicit()``.
    Free index slots on Dirac matrices must be bound or contracted first.
    """
    from .general import (DiracExpression, Gamma, Gamma5,
                          simplify as general_simplify,
                          _slash as general_slash)
    from .indexed import ExplicitComponent, has_explicit_indices

    if isinstance(expression, ExplicitComponent):
        formal = _component_form(expression)
        if formal is not None:
            return formal

    reduced = DiracSimplify(expression, contract=contract)
    if isinstance(reduced, DiracExpression):
        return general_simplify(reduced, contract=contract)
    if not isinstance(reduced, sp.MatrixBase):
        scalar = sp.factor(sp.simplify(reduced))
        # A trace is already a scalar, but helicity may have expanded named
        # momentum components. Reuse the exact invariant rewrite used by the
        # explicit trace form, while leaving non-reducible scalars untouched.
        from .lorentz import vector_form
        try:
            return vector_form(scalar)
        except (TypeError, ValueError):
            return scalar
    if reduced.shape != (4, 4):
        raise ValueError('HelicitySimplify requires a 4x4 Dirac operator')
    if has_explicit_indices(reduced):
        raise ValueError('Contract or bind free Lorentz indices before HelicitySimplify')

    matrix = sp.ImmutableMatrix(reduced).applyfunc(
        lambda value: sp.factor(sp.simplify(value)))
    descriptors, inverse = _explicit_clifford_basis()
    coefficients = [sp.factor(sp.simplify(value))
                    for value in inverse * sp.Matrix(16, 1, list(matrix))]
    by_descriptor = dict(zip(descriptors, coefficients))

    result = DiracExpression.scalar(by_descriptor[('scalar',)])
    vector = sp.ImmutableMatrix([
        dg[mu] * by_descriptor[('vector', mu)] for mu in range(4)
    ])
    result += general_slash(vector)

    for mu, nu in combinations(range(4), 2):
        coefficient = by_descriptor[('tensor', mu, nu)]
        if coefficient:
            result += (coefficient * DiracExpression.generator(Gamma(mu))
                       * DiracExpression.generator(Gamma(nu)))

    gamma5 = DiracExpression.generator(Gamma5())
    axial_vector = sp.ImmutableMatrix([
        dg[mu] * by_descriptor[('axial', mu)] for mu in range(4)
    ])
    result += general_slash(axial_vector) * gamma5
    result += by_descriptor[('pseudoscalar',)] * gamma5
    result = general_simplify(result, contract=False)

    residual = (result.as_explicit() - matrix).applyfunc(
        lambda value: sp.factor(sp.simplify(value)))
    if residual != sp.zeros(4):
        raise ValueError('Matrix could not be reconstructed in the four-dimensional Dirac basis')
    return result


def _component_form(component, *, on_shell_mass=None):
    """Restore a named vector component, including its positive-energy shell form."""
    import re

    from .fourvectors import Fv

    values, index = component.args
    for position in range(1, 4):
        for symbol in values[position].free_symbols:
            if not isinstance(symbol, sp.Symbol):
                continue
            match = re.fullmatch(r'(.+)_' + str(position), symbol.name)
            if not match or symbol != sp.Symbol(symbol.name, real=True):
                continue
            vector = Fv(match[1])
            coefficient = sp.cancel(values[position] / vector[position])
            if coefficient == 0 or any(
                    sp.simplify(values[i] - coefficient * vector[i]) != 0
                    for i in range(1, 4)):
                continue
            if sp.simplify(values[0] - coefficient * vector[0]) == 0:
                return coefficient * Fv(match[1], index)
            energy = sp.cancel(values[0] / coefficient)
            spatial_square = sum(vector[i]**2 for i in range(1, 4))
            if (on_shell_mass is not None and
                    sp.simplify(energy - sp.sqrt(on_shell_mass**2 + spatial_square)) == 0):
                return coefficient * Fv(match[1], index)
            mass_square = sp.simplify(energy**2 - spatial_square)
            if (mass_square.is_nonnegative is True
                    and not mass_square.free_symbols.intersection(vector)
                    and sp.simplify(energy - sp.sqrt(mass_square + spatial_square)) == 0):
                return coefficient * Fv(match[1], index)
    return None
