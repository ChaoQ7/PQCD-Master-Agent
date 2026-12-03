"""Check declared light-front integration coordinates without evaluating YAML."""
import ast
import math

import sympy as sp


def scalar(value):
    """Read the scalar arithmetic supported in momentum components, exactly."""
    def read(node):
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            if isinstance(node.value, float) and not math.isfinite(node.value):
                raise ValueError('Momentum components must be finite')
            return sp.Rational(str(node.value))
        if isinstance(node, ast.Name):
            return {'Pi': sp.pi, 'I': sp.I}.get(node.id, sp.Symbol(node.id))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            return read(node.operand) * (-1 if isinstance(node.op, ast.USub) else 1)
        if isinstance(node, ast.BinOp):
            left, right = read(node.left), read(node.right)
            if isinstance(node.op, ast.Add): return left + right
            if isinstance(node.op, ast.Sub): return left - right
            if isinstance(node.op, ast.Mult): return left * right
            if isinstance(node.op, ast.Div): return left / right
            if isinstance(node.op, ast.Pow): return left ** right
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in {'Sqrt','Exp'} and len(node.args) == 1 and not node.keywords):
            return {'Sqrt':sp.sqrt,'Exp':sp.exp}[node.func.id](read(node.args[0]))
        raise ValueError('Unsupported momentum component arithmetic: '+str(value))
    try:
        result = read(ast.parse(str(value), mode='eval').body)
    except SyntaxError as error:
        raise ValueError('Invalid momentum component: '+str(value)) from error
    if result.has(sp.zoo, sp.nan, sp.oo, -sp.oo):
        raise ValueError('Momentum components must be finite: '+str(value))
    return result


def light_cone_components(components, coordinates, order=None):
    """Return [plus, minus, x, y] in the backend's fixed Cartesian frame."""
    if not isinstance(components, (list, tuple)) or len(components) != 4:
        raise ValueError('Expected four declared parton components')
    values = [scalar(value) for value in components]
    if coordinates == 'light_cone':
        order = order or ['plus', 'minus', 'x', 'y']
        if len(order) != 4 or set(order) != {'plus', 'minus', 'x', 'y'}:
            raise ValueError('Light-cone component_order must contain plus, minus, x, y once')
        slots = dict(zip(order, values))
        return [slots[key] for key in ('plus', 'minus', 'x', 'y')]
    if coordinates == 'cartesian':
        if order is not None and order != ['t', 'x', 'y', 'z']:
            raise ValueError('Cartesian components use the backend order [t, x, y, z]')
        t, x, y, z = values
        return [(t+z)/sp.sqrt(2), (t-z)/sp.sqrt(2), x, y]
    raise ValueError('Unknown momentum coordinates: '+str(coordinates))


def validate_declared(state, variables):
    """Prove each selected fraction and kT agrees with its actual parton line.

    The fraction describes a nonzero light-cone ray, not a four-vector scaling:
    a heavy meson's small component can belong wholly to the heavy parton.
    No on-shell conditions or numerator approximations are applied here.
    """
    from .convolution_measure import independent_charts
    kin = state['kinematics']
    if kin['kind'] != 'declared_components':
        return dict(checked=False, reason='constructed null-projection coordinates')
    sid = state['state']
    vectors = {p['momentum']: light_cone_components(p['components'], kin['coordinates'],
                kin.get('component_order')) for p in kin['partons']}
    total = [sp.simplify(sum(v[i] for v in vectors.values())) for i in range(4)]
    internal = {sp.Symbol(name) for name in variables}
    for axis, value in zip(('plus', 'minus', 'x', 'y'), total):
        free = value.free_symbols & internal
        if free:
            raise ValueError('State '+sid+': total hadron momentum '+axis+
                ' depends on convolution variables '+', '.join(sorted(map(str, free))))
    checks = []
    for chart in independent_charts(state):
        pid = chart['independent_parton']; vector = vectors[pid]
        fraction = sp.Symbol(chart['fraction'])
        matched = []; ratios = []
        for i, axis in enumerate(('plus', 'minus')):
            # The defining ray must carry an integration variable. An exactly
            # zero or fixed small component does not define the fraction.
            if not (vector[i].free_symbols & internal): continue
            actual = sp.simplify(vector[i]/total[i]) if total[i] != 0 else 'undefined'
            ratios.append(axis+': parton / hadron = '+str(actual))
            if total[i] != 0 and sp.simplify(vector[i]-fraction*total[i]) == 0:
                matched.append(axis)
        if not matched:
            raise ValueError('State '+sid+', independent_parton '+pid+
                ': fraction '+chart['fraction']+' disagrees with declared light-cone components ('+
                '; '.join(ratios)+'). Choose the momentum ID that actually carries this fraction, '+
                'or correct its components. A nonzero defining light-cone component is required.')
        for i, name in enumerate(chart['transverse_components'], 2):
            if sp.simplify(vector[i]-sp.Symbol(name)) != 0:
                raise ValueError('State '+sid+', independent_parton '+pid+
                    ': transverse coordinate '+name+' disagrees with declared component '+str(vector[i]))
        checks.append(dict(independent_parton=pid, fraction=chart['fraction'],
                           longitudinal_axes=matched, transverse_components=chart['transverse_components']))
    return dict(checked=True, total_momentum_independent=True, charts=checks)
