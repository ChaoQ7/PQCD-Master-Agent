"""Abstract four-dimensional Dirac external states and scalar spinor chains.

SpinorU/V explicitly construct abstract external states in either backend.
An on-shell state is a local assumption, not a global momentum substitution.
Only SpinorToExplicit uses helicity matrices; reduction and spin sums use
Clifford words. SpinSum sums specified independent spin labels, with optional
explicit averaging. Majorana flow, Fierz transformations and polarized
density matrices are outside this module's contract.
"""
from functools import lru_cache

import sympy as sp

from .fourvectors import _validate_mass
from .lorentz import _column, _name, LorentzProduct
from .general import (DiracExpression, Slash, Gamma, Gamma5, MetricTensor,
                      VectorComponent, EpsilonProduct, dot, normalize,
                      simplify, _slash, trace)


def _abstract_state(kind, args, kwargs):
    """Build the general-backend counterpart of the public U/V call forms."""
    values = dict(kwargs)
    on_shell = values.pop('on_shell', True)
    ik = values.pop('ik', sp.I)
    if ik != sp.I:
        raise ValueError('general abstract spinors use the fixed phase convention')
    if len(args) >= 2 and not any(key in values for key in ('mass',)):
        values['mass'] = args[2] if len(args) >= 3 else None
    if len(args) >= 2 and (isinstance(args[0], (str, sp.Symbol, sp.MatrixBase, list, tuple))):
        momentum, spin = args[0], args[1]
        if len(args) > 3:
            raise TypeError('Use U/V(momentum, spin, mass=...) in the general backend')
        mass = values.pop('mass', None)
        if mass is None:
            raise TypeError('U/V(momentum, spin, mass=...) requires an explicit mass')
        if values:
            raise TypeError('Unexpected spinor keyword: '+next(iter(values)))
        return ExternalSpinor(momentum, mass, spin, kind, on_shell)
    if len(args) < 6:
        raise TypeError('Use U/V(spin, E, mass, theta, phi, p_abs) or U/V(momentum, spin, mass=...)')
    if values:
        allowed = {'mass', 'theta', 'phi', 'p', 'on_shell', 'ik'}
        unknown = set(values)-allowed
        if unknown:
            raise TypeError('Unexpected spinor keyword: '+next(iter(unknown)))
    spin, energy, mass, theta, phi, magnitude = args[:6]
    if len(args) > 6:
        if ik != args[6]:
            raise TypeError('Duplicate spinor phase argument')
    from .helicity import P
    momentum = P(energy, theta, phi, magnitude)
    return ExternalSpinor(momentum, mass, spin, kind, on_shell)


def U(*args, **kwargs):
    """Backend-independent positive-energy spinor constructor."""
    from .backend import GetBackend
    if GetBackend() == 'general':
        return _abstract_state(1, args, kwargs)
    from .helicity import U as explicit
    return explicit(*args, **kwargs)


def V(*args, **kwargs):
    """Backend-independent antiparticle spinor constructor."""
    from .backend import GetBackend
    if GetBackend() == 'general':
        return _abstract_state(-1, args, kwargs)
    from .helicity import V as explicit
    return explicit(*args, **kwargs)


def Ubar(spinor):
    """Backend-independent Dirac bar of a positive-energy spinor."""
    from .helicity import DiracBar
    return DiracBar(spinor)


def Vbar(spinor):
    """Backend-independent Dirac bar of an antiparticle spinor."""
    from .helicity import DiracBar
    return DiracBar(spinor)

_BINDERS = (sp.Integral, sp.Sum, sp.Product, sp.Derivative, sp.Lambda)


class ExternalSpinor(sp.Basic):
    """Immutable unbarred state; reconstruction keeps all physical metadata."""

    def __new__(cls, momentum, mass, spin, kind, on_shell):
        momentum, mass = _column(momentum), _validate_mass(mass)
        spin, kind, on_shell = map(sp.sympify, (spin, kind, on_shell))
        if spin.is_Float:
            spin = sp.Rational(spin)
        # SymPy temporarily substitutes a product of Dummy placeholders when
        # simultaneous=True. Accept that internal form until reconstruction
        # resolves it to the final label; ordinary composite labels stay invalid.
        temporary = spin.is_Mul and all(isinstance(x, sp.Dummy) for x in spin.args)
        if not temporary and not isinstance(spin, sp.Symbol) and spin not in (sp.S.Half, -sp.S.Half):
            raise ValueError('Spin must be a symbolic label or +/-oh')
        if kind not in (sp.S.One, -sp.S.One) or on_shell not in (sp.true, sp.false):
            raise ValueError('Invalid external-state kind or on-shell flag')
        if any(x.is_real is False or x.is_finite is False for x in momentum):
            raise ValueError('External momentum must have real, finite components')
        if isinstance(spin, sp.Symbol) and spin in (momentum.free_symbols | mass.free_symbols):
            raise ValueError('Spin labels must be independent of momentum and mass')
        if on_shell == sp.true:
            if momentum[0].is_nonpositive is True:
                raise ValueError('On-shell external states require positive energy')
            square = momentum[0]**2 - sum(x*x for x in momentum[1:]) - mass**2
            if sp.simplify(square).is_zero is False:
                raise ValueError('External-state momentum contradicts its declared mass shell')
        return sp.Basic.__new__(cls, momentum, mass, spin, kind, on_shell)

    momentum = property(lambda self: self.args[0])
    mass = property(lambda self: self.args[1])
    spin = property(lambda self: self.args[2])
    kind = property(lambda self: self.args[3])
    on_shell = property(lambda self: self.args[4] == sp.true)

    def _sympystr(self, printer):
        name = _name(self.momentum)
        return ('SpinorU' if self.kind == 1 else 'SpinorV') + '(' + ', '.join((
            printer.doprint(self.momentum if name is None else name),
            printer.doprint(self.spin), 'mass='+printer.doprint(self.mass),
            'on_shell='+str(self.on_shell))) + ')'

    def _latex(self, printer):
        name = _name(self.momentum)
        return (r'u' if self.kind == 1 else r'v') + '_{' + printer.doprint(self.spin) +\
            r'}\left(' + printer.doprint(self.momentum if name is None else name) + r'\right)'

    def as_explicit(self):
        if not self.on_shell:
            raise ValueError('An off-shell formal endpoint has no free explicit spinor')
        if self.spin not in (sp.S.Half, -sp.S.Half):
            raise ValueError('Bind the spin label to +/-oh before explicit evaluation')
        from .helicity import U, V
        constructor = U if self.kind == 1 else V
        return constructor(self.momentum, self.spin, mass=self.mass)


def SpinorU(momentum, spin, *, mass, on_shell=True):
    """Abstract positive-energy particle state; on_shell is a local declaration."""
    return ExternalSpinor(momentum, mass, spin, 1, on_shell)


def SpinorV(momentum, spin, *, mass, on_shell=True):
    """Abstract antiparticle state, with the existing helicity V label convention."""
    return ExternalSpinor(momentum, mass, spin, -1, on_shell)


class BarSpinor(sp.Basic):
    def __new__(cls, state):
        if not isinstance(state, ExternalSpinor):
            raise TypeError('Dirac bar requires an abstract external spinor')
        return sp.Basic.__new__(cls, state)

    state = property(lambda self: self.args[0])

    def __mul__(self, operator):
        return BarOperator(self, operator)

    def __rmul__(self, operator):
        return BarOperator(self, operator)

    def _sympystr(self, printer):
        return 'bar('+printer.doprint(self.state)+')'

    def _latex(self, printer):
        return r'\overline{' + printer.doprint(self.state) + '}'

    def as_explicit(self):
        from .helicity import DiracBar
        return DiracBar(self.state.as_explicit())


class BarOperator(sp.Expr):
    """Temporary noncommutative row object for ``Ubar(u)*GA(mu)*u``."""

    is_commutative = False

    def __new__(cls, bar, operator):
        if isinstance(bar, BarSpinor):
            state = bar.state
        elif isinstance(bar, ExternalSpinor):
            state = bar
        else:
            raise TypeError('A bar operator requires an abstract spinor')
        operator = DiracExpression.coerce(operator)
        return sp.Expr.__new__(cls, state, operator)

    state = property(lambda self: self.args[0])
    operator = property(lambda self: self.args[1])

    def __mul__(self, other):
        if isinstance(other, ExternalSpinor):
            return SpinorChain(self.state, self.operator, other)
        return BarOperator(self.state, self.operator * DiracExpression.coerce(other))

    def __rmul__(self, other):
        return BarOperator(self.state, DiracExpression.coerce(other) * self.operator)

    def _sympystr(self, printer):
        return 'Ubar('+printer.doprint(self.state)+')*'+printer.doprint(self.operator)


def _conjugate_scalar(expression):
    """Conjugate momentum data but never conjugate discrete Lorentz labels."""
    tensors = expression.atoms(LorentzProduct, MetricTensor, VectorComponent, EpsilonProduct)
    placeholders = {t: sp.Dummy() for t in tensors}
    reverse = {v: k for k, v in placeholders.items()}
    for tensor, placeholder in placeholders.items():
        if isinstance(tensor, MetricTensor):
            value = tensor
        elif isinstance(tensor, LorentzProduct):
            value = LorentzProduct(*(v.conjugate() for v in tensor.args))
        elif isinstance(tensor, VectorComponent):
            value = VectorComponent(tensor.args[0].conjugate(), tensor.args[1])
        else:
            value = EpsilonProduct(*(Slash(t.args[0].conjugate()) if isinstance(t, Slash)
                                     else t for t in tensor.args))
        reverse[sp.conjugate(placeholder)] = value
    return sp.conjugate(expression.xreplace(placeholders)).xreplace(reverse)


def operator_adjoint(operator):
    """Dirac adjoint: reverse words, conjugate scalars, negate each gamma5."""
    operator = DiracExpression.coerce(operator)
    terms = []
    for coefficient, word in operator.args:
        phase = (-1)**sum(isinstance(t, Gamma5) for t in word)
        reversed_word = tuple(Slash(t.args[0].conjugate()) if isinstance(t, Slash) else t
                              for t in reversed(word))
        terms.append((phase*_conjugate_scalar(coefficient), reversed_word))
    return DiracExpression(*terms)


class SpinorChain(sp.Expr):
    """Scalar bar(left) * operator * right, with a general Clifford operator.

    The left argument is an unbarred ExternalSpinor or its explicit BarSpinor.
    The result is a commutative amplitude, not a Dirac operator.
    """
    is_commutative = True

    def __new__(cls, left, operator, right):
        if isinstance(left, BarSpinor):
            left = left.state
        if not isinstance(left, ExternalSpinor) or not isinstance(right, ExternalSpinor):
            raise TypeError('SpinorChain requires two abstract external states')
        if (left.on_shell and right.on_shell and left.momentum == right.momentum
                and sp.simplify(left.mass**2-right.mass**2).is_zero is False):
            raise ValueError('Same external momentum has incompatible on-shell masses')
        operator = DiracExpression.coerce(operator)
        if not operator.args:
            return sp.S.Zero
        return sp.Expr.__new__(cls, left, operator, right)

    left = property(lambda self: self.args[0])
    operator = property(lambda self: self.args[1])
    right = property(lambda self: self.args[2])

    def _sympystr(self, printer):
        return 'SpinorChain('+', '.join(printer.doprint(a) for a in self.args)+')'

    def _eval_conjugate(self):
        return SpinorChain(self.right, operator_adjoint(self.operator), self.left)

    def as_explicit(self):
        from .helicity import Bilinear
        return Bilinear(self.left.as_explicit(), self.operator.as_explicit(), self.right.as_explicit())


def _endpoint_factor(token, state):
    if not state.on_shell:
        return None
    if isinstance(token, Slash) and token.args[0] == state.momentum:
        return state.kind*state.mass
    # normalize() represents a Cartesian-axis slash by one Gamma token.
    if isinstance(token, Gamma):
        nonzero = [i for i, x in enumerate(state.momentum) if x != 0]
        if (len(nonzero) == 1 and token.args[0] == nonzero[0]
                and state.momentum[nonzero[0]].is_zero is False):
            i = nonzero[0]
            return state.kind*state.mass/((1, -1, -1, -1)[i]*state.momentum[i])
    return None


def _reduce_chain(chain, *, contract):
    operator = normalize(chain.operator)
    if contract:
        from .contraction import contract as contract_tensors
        operator = contract_tensors(operator)

    # The normalized external states obey the standard current convention
    # ubar_s(p) gamma^mu u_s(p) = vbar_s(p) gamma^mu v_s(p) = 2 p^mu.
    # This is a normalization identity for one identical external state, not
    # a consequence of moving a slash to an endpoint, so handle it explicitly.
    if (chain.left == chain.right and chain.left.on_shell
            and chain.left.spin in (sp.S.Half, -sp.S.Half)
            and len(operator.args) == 1):
        coefficient, word = operator.args[0]
        if len(word) == 1 and isinstance(word[0], Gamma):
            from .general import VectorComponent
            return 2 * coefficient * VectorComponent(chain.left.momentum, word[0].args[0])

    @lru_cache(maxsize=None)
    def word_reduce(word):
        # Move the rightmost matching slash right; only when none remains,
        # move the leftmost matching slash left. Every swap lowers its distance
        # to the chosen endpoint; anticommutator terms shorten the word.
        for pos in range(len(word)-1, -1, -1):
            mass = _endpoint_factor(word[pos], chain.right)
            if mass is None:
                continue
            if pos == len(word)-1:
                return mass*word_reduce(word[:-1])
            a, b = word[pos:pos+2]
            result = -word_reduce(word[:pos]+(b, a)+word[pos+2:])
            if not isinstance(b, Gamma5):
                result += 2*dot(a, b)*word_reduce(word[:pos]+word[pos+2:])
            return result
        for pos, token in enumerate(word):
            mass = _endpoint_factor(token, chain.left)
            if mass is None:
                continue
            if pos == 0:
                return mass*word_reduce(word[1:])
            a, b = word[pos-1:pos+1]
            result = -word_reduce(word[:pos-1]+(b, a)+word[pos+1:])
            if not isinstance(a, Gamma5):
                result += 2*dot(a, b)*word_reduce(word[:pos-1]+word[pos+1:])
            return result
        return DiracExpression((1, word))

    reduced = DiracExpression()
    for coefficient, word in operator.args:
        reduced += coefficient*word_reduce(tuple(word))
    reduced = simplify(reduced, contract=False)
    shells = {LorentzProduct(s.momentum, s.momentum): s.mass**2
              for s in (chain.left, chain.right) if s.on_shell}
    return sp.Add(*(sp.factor(c.xreplace(shells))*SpinorChain(
        chain.left, DiracExpression((1, tuple(w))), chain.right) for c, w in reduced.args))


def _chain_factors(term):
    """Separate polynomial products of chains from their scalar coefficients."""
    chains, coefficient = [], sp.S.One
    for factor in sp.Mul.make_args(term):
        if isinstance(factor, SpinorChain):
            chains.append(factor)
        elif factor.is_Pow and isinstance(factor.base, SpinorChain) and factor.exp.is_Integer and factor.exp >= 0:
            chains.extend([factor.base]*int(factor.exp))
        elif factor.has(SpinorChain):
            raise ValueError('Expected a polynomial in spinor chains, not a function or inverse of a chain')
        else:
            if factor.is_commutative is not True:
                raise TypeError('Spinor amplitudes require commutative scalar coefficients')
            coefficient *= factor
    return coefficient, chains


def SpinorSimplify(expression, *, contract=True):
    """Apply local on-shell Dirac equations at both ends of each chain.

    Matching slashes may be moved through the word using Clifford rules.
    Off-shell endpoints never supply a Dirac equation. For products of several
    fermion chains, inter-chain Lorentz contractions are deferred until SpinSum
    closes them; no Fierz rearrangement is performed.
    """
    expression = sp.sympify(expression)
    if isinstance(expression, sp.MatrixBase):
        return expression.applyfunc(lambda x: SpinorSimplify(x, contract=contract))
    result = sp.S.Zero
    for term in sp.Add.make_args(sp.expand(expression)):
        coefficient, chains = _chain_factors(term)
        if len(chains) == 1:
            chain = chains[0]
            result += _reduce_chain(SpinorChain(chain.left, coefficient*chain.operator, chain.right),
                                    contract=contract)
        else:
            result += coefficient*sp.prod(_reduce_chain(chain, contract=contract) for chain in chains)
    return sp.expand(result)


def contract_chains(expression, index=None):
    """Contract one chain per monomial, including its scalar tensor factors."""
    from .contraction import contract as contract_tensors
    result = sp.S.Zero
    for term in sp.Add.make_args(sp.expand(expression)):
        coefficient, chains = _chain_factors(term)
        if len(chains) > 1:
            raise ValueError('Inter-chain Lorentz contraction requires SpinSum first, or explicit component sums')
        if not chains:
            result += contract_tensors(coefficient, index)
        else:
            chain = chains[0]
            operator = contract_tensors(coefficient*chain.operator, index)
            result += SpinorSimplify(SpinorChain(chain.left, operator, chain.right), contract=False)
    return sp.expand(result)


def SpinorCompleteness(state):
    """Sum both spin states of one declared on-shell particle/antiparticle leg."""
    if not isinstance(state, ExternalSpinor) or not state.on_shell:
        raise ValueError('Completeness requires a declared on-shell external state')
    if not isinstance(state.spin, sp.Symbol):
        raise ValueError('Use a symbolic spin label for a complete spin sum, not a fixed helicity')
    return _slash(state.momentum) + state.kind*state.mass


def SpinSum(expression, *states, average=(), contract=True):
    """Sum selected independent spin labels in products of scalar chains.

    A paired ket/bar is joined by its completeness operator. Closed cycles are
    evaluated as traces; partial sums retain open scalar chains. average names
    a subset of states and divides by two for each, never implicitly.
    """
    expression = sp.sympify(expression)
    if not states or len(set(states)) != len(states):
        raise ValueError('Specify distinct external states to sum')
    for state in states:
        SpinorCompleteness(state)
    if len({s.spin for s in states}) != len(states):
        raise ValueError('Independent external legs require distinct spin labels')
    average = tuple(average)
    if len(set(average)) != len(average) or not set(average) <= set(states):
        raise ValueError('Average only a distinct subset of the summed external states')
    labels = {s.spin: s for s in states}
    for endpoint in expression.atoms(ExternalSpinor):
        if endpoint.spin in labels and endpoint != labels[endpoint.spin]:
            raise ValueError('A summed spin label is shared by different external states')

    result = sp.S.Zero
    for term in sp.Add.make_args(sp.expand(expression)):
        coefficient, chains = _chain_factors(term)
        if coefficient.has(*labels) or any(chain.operator.has(*labels) for chain in chains):
            raise ValueError('Completeness cannot sum additional explicit dependence on a spin label')
        for state in states:
            bars = [i for i, chain in enumerate(chains) if chain.left == state]
            kets = [i for i, chain in enumerate(chains) if chain.right == state]
            if not bars and not kets:
                coefficient *= 2
                continue
            if len(bars) != 1 or len(kets) != 1:
                raise ValueError('Each summed spin label must occur once as a ket and once as a bar per term')
            bar, ket = bars[0], kets[0]
            projector = SpinorCompleteness(state)
            if bar == ket:
                coefficient *= trace(chains[bar].operator*projector, contract=False)
                chains.pop(bar)
            else:
                left, right = chains[ket], chains[bar]
                joined = SpinorChain(left.left, left.operator*projector*right.operator, right.right)
                chains = [c for i, c in enumerate(chains) if i not in (bar, ket)]
                if joined != 0:
                    chains.append(joined)
                else:
                    coefficient = sp.S.Zero
        result += coefficient*sp.prod(chains)
    result /= 2**len(average)
    if result.has(SpinorChain):
        return SpinorSimplify(result, contract=contract)
    if contract:
        from .contraction import contract as contract_tensors
        result = contract_tensors(result)
    return sp.factor(result)


def SpinorToExplicit(expression):
    """Evaluate bound states/chains through the existing helicity implementation."""
    expression = sp.sympify(expression)
    if isinstance(expression, (ExternalSpinor, BarSpinor, SpinorChain)):
        return expression.as_explicit()
    if isinstance(expression, sp.MatrixBase):
        return expression.applyfunc(SpinorToExplicit)
    return expression.xreplace({chain: chain.as_explicit() for chain in expression.atoms(SpinorChain)})


def map_chain_coefficients(expression, operation):
    """Apply a kinematic scalar operation without rewriting endpoint metadata."""
    protected = {node: sp.Dummy() for node in sp.preorder_traversal(expression)
                 if isinstance(node, _BINDERS)}
    expression = expression.xreplace(protected)
    chains = expression.atoms(SpinorChain)
    placeholders, reverse = {}, {v: k for k, v in protected.items()}
    for chain in chains:
        placeholder = sp.Dummy()
        placeholders[chain] = placeholder
        operator = simplify(chain.operator, contract=False)
        operator = DiracExpression(*((operation(c), tuple(w)) for c, w in operator.args))
        reverse[placeholder] = SpinorChain(chain.left, operator, chain.right)
    return operation(expression.xreplace(placeholders)).xreplace(reverse)
