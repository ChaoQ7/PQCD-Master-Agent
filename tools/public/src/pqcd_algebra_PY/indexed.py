"""Symbolic selection from explicit four-component matrix families.

Gamma multiplication and traces use the stored helicity matrices. Einstein
pairs are evaluated by finite sums with (+---), never Clifford word rules.
"""
from collections import Counter
from itertools import product

import sympy as sp


def _validate_slot(index):
    if isinstance(index, sp.Symbol) or index in range(4):
        return
    # SymPy's simultaneous substitution temporarily uses Dummy products.
    if index.is_Mul and all(isinstance(arg, sp.Dummy) for arg in index.args):
        return
    raise ValueError('Lorentz index must be a symbol or a component 0..3')


class ExplicitComponent(sp.Function):
    """One scalar entry selected from four explicit Lorentz components."""
    nargs = 2
    is_commutative = True

    @classmethod
    def eval(cls, components, index):
        if not isinstance(components, sp.Tuple) or len(components) != 4:
            raise ValueError('Expected four explicit components')
        _validate_slot(index)
        if index in range(4):
            return components[int(index)]
        if all(value == 0 for value in components):
            return sp.S.Zero
        first = next(value for value in components if value != 0)
        if first.could_extract_minus_sign():
            return -cls(sp.Tuple(*(-value for value in components)), index)

    def _eval_transpose(self):
        return self

    def _eval_adjoint(self):
        return self._eval_conjugate()

    def _eval_conjugate(self):
        # The Lorentz label is discrete, not a complex scalar parameter.
        return type(self)(sp.Tuple(*(sp.conjugate(x) for x in self.args[0])), self.args[1])

    def _eval_derivative(self, symbol):
        if self.args[1].has(symbol):
            return sp.Derivative(self, symbol, evaluate=False)
        return type(self)(sp.Tuple(*(sp.diff(x, symbol) for x in self.args[0])), self.args[1])

    def _sympystr(self, printer):
        return 'Component(' + ', '.join(printer.doprint(a) for a in self.args) + ')'


class ExplicitGamma(sp.MatrixExpr):
    """A 4x4 matrix selected by a Lorentz label from four explicit matrices.

    components exposes (gamma^0, ..., gamma^3); as_array() has shape (4,4,4).
    as_explicit() expands matrix entries while preserving a symbolic label.
    """
    def __new__(cls, index, ik=sp.I):
        from .helicity import _gamma, _imaginary_unit
        index, ik = sp.sympify(index), _imaginary_unit(ik)
        _validate_slot(index)
        if index in range(4):
            return _gamma(index, ik)
        return sp.MatrixExpr.__new__(cls, index, ik)

    @property
    def shape(self):
        return (4, 4)

    @property
    def components(self):
        from .helicity import _gamma
        return tuple(_gamma(i, self.args[1]) for i in range(4))

    def as_array(self):
        return sp.ImmutableDenseNDimArray([matrix.tolist() for matrix in self.components])

    def _entry(self, i, j, **kwargs):
        return ExplicitComponent(sp.Tuple(*(matrix[i, j] for matrix in self.components)), self.args[0])

    def _sympystr(self, printer):
        suffix = '' if self.args[1] == sp.I else ', ' + printer.doprint(self.args[1])
        return 'GA(' + printer.doprint(self.args[0]) + suffix + ')'

    def _latex(self, printer):
        return r'\gamma^{' + printer.doprint(self.args[0]) + '}'


def has_explicit_indices(expression):
    return isinstance(expression, sp.Basic) and expression.has(ExplicitGamma, ExplicitComponent)


def contract_explicit(expression, index=None, *, contract=True):
    """Evaluate repeated slots term by term using actual four-component sums."""
    from .general import MetricTensor, VectorComponent, EpsilonProduct, Slash
    from .contraction import _slots
    from .helicity import dg

    if index is not None and not isinstance(index, sp.Symbol):
        raise ValueError('A contraction index must be a SymPy Symbol')
    if isinstance(expression, sp.MatrixExpr):
        expression = expression.as_explicit()
    if isinstance(expression, sp.MatrixBase):
        return expression.applyfunc(lambda entry: contract_explicit(entry, index, contract=contract))

    tensors = (ExplicitComponent, MetricTensor, VectorComponent, EpsilonProduct)
    result = sp.S.Zero
    free_components = {}
    for term in sp.Add.make_args(sp.expand(expression)):
        counts, data, factors = Counter(), [], []
        scalar = sp.S.One
        for factor in sp.Mul.make_args(term):
            base, exponent = factor.as_base_exp()
            if isinstance(base, tensors):
                slots = (base.args[1],) if isinstance(base, ExplicitComponent) else _slots(base)
                labels = [slot for slot in slots if isinstance(slot, sp.Symbol)]
                if labels:
                    if exponent.is_Integer is not True or exponent < 0:
                        raise ValueError('Indexed tensors require nonnegative integer powers')
                    counts.update(label for label in labels for _ in range(int(exponent)))
                    factors.append(factor)
                    if isinstance(base, (ExplicitComponent, VectorComponent)):
                        data.append(base.args[0])
                    elif isinstance(base, EpsilonProduct):
                        data.extend(token.args[0] for token in base.args if isinstance(token, Slash))
                    continue
            if factor.has(*tensors):
                for atom in factor.atoms(*tensors):
                    slots = (atom.args[1],) if isinstance(atom, ExplicitComponent) else _slots(atom)
                    if any(isinstance(slot, sp.Symbol) for slot in slots):
                        raise ValueError('Indexed tensors must be polynomial tensor expressions')
            scalar *= factor
        for label, count in counts.items():
            if contract and count > 2:
                raise ValueError('More than two occurrences of Lorentz index: ' + str(label))
            if scalar.has(label) or any(value.has(label) for value in data):
                raise ValueError('Lorentz index also occurs in scalar or momentum data: ' + str(label))
        if index is not None and counts[index] == 1:
            raise ValueError('Selected Lorentz index must occur twice in each dependent term')
        selected = sorted((label for label, count in counts.items()
                           if contract and count == 2 and (index is None or label == index)),
                          key=sp.default_sort_key)
        tensor_product = sp.prod(factors, start=sp.S.One)
        value = sp.S.Zero
        for values in product(range(4), repeat=len(selected)):
            bindings = dict(zip(selected, values))
            weight = sp.prod(dg[value] for value in values)
            value += scalar * weight * tensor_product.subs(bindings, simultaneous=True).doit()
        remaining = [(label, count) for label, count in counts.items() if label not in selected]
        if len(remaining) == 1 and remaining[0][1] == 1:
            label = remaining[0][0]
            table = free_components.setdefault(label, [sp.S.Zero] * 4)
            for component in range(4):
                table[component] += value.subs(label, component).doit()
        else:
            result += value
    result += sum((ExplicitComponent(sp.Tuple(*(sp.factor(v) for v in table)), label)
                   for label, table in free_components.items()), sp.S.Zero)
    return sp.factor(result.doit())
