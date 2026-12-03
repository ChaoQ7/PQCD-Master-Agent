"""Evaluate the P-wave timelike factors registered by the LCDA library."""
from hashlib import sha256
import json
from math import isfinite

import sympy as sp


TIMELIKE_COORDINATES = {'f_parallel', 'f_perp'}


def _real(value, name):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f'{name} must be a finite real number for the P-wave line shape')
    return sp.Rational(str(value))


def evaluate(models, symbols, registry_path):
    """Supply one coherent pair of complex inputs at the fixed dipion mass."""
    models = [row for row in models if TIMELIKE_COORDINATES <= set(row['variables'])]
    explicit = TIMELIKE_COORDINATES & symbols.keys()
    if not models or explicit == TIMELIKE_COORDINATES or not registry_path.is_file():
        return None
    raw = registry_path.read_bytes()
    registry = json.loads(raw)
    profiles = registry.get('numerical_profiles', {})
    registered = [(name, profile, model) for model in models for name, profile in profiles.items()
                  if model['name'] in profile['lcda_records']]
    if not registered:
        return None
    if len(models) != 1 or len(registered) != 1 or explicit:
        raise ValueError('P-wave LCDA requires an unambiguous pair of f_parallel and f_perp values. '
                         'Provide both complex inputs when overriding the selected line shape.')
    if 'omega' not in symbols:
        return None

    name, profile, model = registered[0]
    parameters = registry['channels'][profile['channel']]['parameters']
    inputs = {
        **profile.get('parameters', {}),
        'omega': symbols['omega'],
        'm_rho': profile['m_rho'],
        'm_pi': symbols.get('m_pi', registry['paper_mass_inputs']['m_pi_charged']['value']),
        'n_pair': symbols.get('n_pair', model['parameters']['n_pair']['value']),
        **{key: parameters[key]['value'] for key in ('width_rho', 'f_v', 'f_v_t')},
    }
    values = {key: _real(value, key) for key, value in inputs.items()}
    threshold = 2 * values['m_pi']
    if not 0 < threshold < min(values['omega'], values['m_rho']):
        raise ValueError('The GS line shape requires omega and m_rho above the charged-pion threshold')
    if min(values[key] for key in ('width_rho', 'f_v', 'n_pair')) <= 0:
        raise ValueError('The GS width, vector decay constant and pair normalization must be positive')
    values['s'] = values['omega'] ** 2

    from tools.numeric_evaluate.s_wave import formula

    def call(function, args, stack=()):
        if function not in registry['functions'] or function in stack:
            raise ValueError('Unknown or recursive P-wave line-shape function: '+function)
        definition = registry['functions'][function]
        scope = dict(zip(definition['arguments'], args, strict=True))
        return formula(definition['expression'], scope.__getitem__,
                       call=lambda key, xs: call(key, xs, (*stack, function)))

    result = {}
    for key in ('f_parallel', 'f_perp'):
        values[key] = formula(profile['outputs'][key], values.__getitem__, call=call)
        number = complex(values[key].evalf())
        if not (isfinite(number.real) and isfinite(number.imag)):
            raise ValueError('Nonfinite P-wave line-shape result: '+key)
        result[key] = {'real': number.real, 'imag': number.imag}
    return dict(profile=name, lcda=model['name'], source=str(registry_path),
                sha256=sha256(raw).hexdigest(), inputs=inputs, symbols=result)
