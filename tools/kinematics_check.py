"""Static kinematics self-check for plans with explicit parton components.

No library lookup and no algebra backend: the declared light-cone components
are summed with the (+---) metric, numeric symbols from the plan are
substituted, and the resulting q^2 is compared with what the plan claims.
"""
import re

METRIC_ORDER = ('plus', 'minus', 'x', 'y')


def _metric(v):
    return 2 * v[0] * v[1] - v[2] ** 2 - v[3] ** 2


def _dot(a, b):
    return a[0] * b[1] + a[1] * b[0] - a[2] * b[2] - a[3] * b[3]


def _momentum(state, order, coordinates):
    partons = state.get('partons') or []
    if not partons or any('components' not in p for p in partons):
        return None
    total = None
    for parton in partons:
        components = parton['components']
        if len(components) != 4:
            return None
        from .convolution_coordinates import light_cone_components
        vector = light_cone_components(components, coordinates, order)
        total = vector if total is None else [a + b for a, b in zip(total, vector)]
    return total


def _declared_q2(plan):
    variables = plan.get('task', {}).get('matrix_element', {}).get('kinematic_variables') or {}
    text = ' '.join(str(value) for value in variables.values())
    found = re.findall(r'q\s*\^?\s*2\s*=\s*(-?\d+(?:\.\d+)?)', text, re.I)
    return float(found[0]) if found else None


def _numeric(expression, symbols):
    from sympy import Symbol, expand
    mapping = {}
    for name, value in (symbols or {}).items():
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            continue
        mapping[Symbol(str(name))] = value
    substituted = expand(expression).subs(mapping)
    substituted = expand(substituted)
    if substituted.free_symbols:
        return None, sorted(str(s) for s in substituted.free_symbols)
    return float(substituted), []


def inspect(plan):
    """Return the declared kinematics check; raise only on a provable conflict.

    Skips silently when components, symbols or the two-body topology are not
    explicit enough to decide."""
    kinematics = plan.get('kinematics') or {}
    order = kinematics.get('component_order')
    coordinates = kinematics.get('coordinates', 'light_cone')
    states = kinematics.get('states') or []
    initial = [s for s in states if s.get('state') == 'initial']
    finals = [s for s in states if s.get('state') != 'initial']
    if len(initial) != 1 or len(finals) != 1:
        return dict(checked=False, reason='需要恰好一个初态与一个末态')
    first, second = _momentum(initial[0], order, coordinates), _momentum(finals[0], order, coordinates)
    if first is None or second is None:
        return dict(checked=False, reason='部分子分量未显式声明')
    symbols = (plan.get('output', {}).get('numeric_parameters') or {}).get('symbols') or {}
    p2, free_p = _numeric(_metric(first), symbols)
    pp2, free_pp = _numeric(_metric(second), symbols)
    q2, free_q = _numeric(_metric([a - b for a, b in zip(first, second)]), symbols)
    if q2 is None or pp2 is None or p2 is None:
        return dict(checked=False, reason='符号未全部赋值',
                    unresolved=sorted(set(free_p) | set(free_pp) | set(free_q)))
    declared = _declared_q2(plan)
    record = dict(checked=True, p2=p2, p_prime2=pp2, q2=q2, declared_q2=declared)
    scale = max(1.0, abs(p2) + abs(pp2))
    if declared is not None and abs(q2 - declared) > 1e-6 * scale:
        raise ValueError(
            'Declared q^2 = ' + str(declared) + ' GeV^2 but the declared parton components give '
            'q^2 = ' + format(q2, '.6g') + ' GeV^2 (p^2 = ' + format(p2, '.6g') + ', p_prime^2 = ' +
            format(pp2, '.6g') + '). At q^2 = 0 the final-state minus component is fixed by momentum '
            'conservation (p_prime^- = p^2/(2 p^+) for p_prime^2 = 0), i.e. both states share the '
            'same light-cone scale; m_K is not that scale.')
    masses = []
    if p2 > 0:
        masses.append(p2 ** 0.5)
    if pp2 > 0:
        masses.append(pp2 ** 0.5)
    if len(masses) == 2:
        lower, upper = 0.0, (masses[0] - masses[1]) ** 2
        record['physical_range'] = [lower, upper]
        if not (lower - 1e-6 * scale <= q2 <= upper + 1e-6 * scale):
            record['warning'] = ('q^2 = ' + format(q2, '.6g') + ' GeV^2 超出该过程的物理区间 [0, ' +
                                 format(upper, '.6g') + '] GeV^2')
    return record
