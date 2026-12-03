"""Internal numerical parameter precedence shared by stages four and five.

Defaults fill absent keys; upstream values are retained; explicit call
parameters win. The prepared workflow passes its plan YAML values as call
parameters and uses the LCDA library for registered timelike factors.
"""
from copy import deepcopy
import json

from .common import RESOURCES


SECTIONS = {'integration', 'evolution', 'symbols', 'lcda_bindings',
            'observable_transform', 'wilson'}

# Planner/runtime guard against confusing samples with adaptation rounds.
# Increasing precision normally increases neval, not thousands of grid fits.
MAX_WARMUP_ROUNDS = 100


def validate_warmup(value):
    if type(value) is not int or not 0 <= value <= MAX_WARMUP_ROUNDS:
        raise ValueError('warmup 是预热轮数，不是采样点数；须为 0–'+str(MAX_WARMUP_ROUNDS)+
                         ' 的整数，默认 3。每轮采样数使用 neval。')
    return value

# Planning targets are checked against actual invariants before execution.
# They remain in frozen plan.yaml and are not integration-engine options.
PLANNING_METADATA = {'q2', 'q2_GeV2', 'q2_points_GeV2'}


def merge(*sources):
    """Combine sparse inputs in priority order without modifying the inputs.

    Symbol values (including complex records) are atomic. LCDA bindings retain
    generated coordinates and library references when only model parameters
    are overridden. Presence, rather than truthiness, determines precedence.
    """
    result = {}
    for source in sources:
        if source is None:
            continue
        if not isinstance(source, dict):
            raise ValueError('Numerical options must be a mapping')
        source = {key: value for key, value in source.items() if key not in PLANNING_METADATA}
        # Existing numerical-tool shorthand: {symbol: number}.
        if source and not (set(source) & SECTIONS) and all(
                isinstance(v, (int, float)) for v in source.values()):
            source = {'symbols': source}
        unknown = set(source) - SECTIONS
        if unknown:
            raise ValueError('Unknown numerical options: ' + str(sorted(unknown)))
        for section, incoming in source.items():
            if section == 'observable_transform':
                result[section] = deepcopy(incoming)
                continue
            if not isinstance(incoming, dict):
                raise ValueError(section + ' must be a mapping')
            target = result.setdefault(section, {})
            for name, value in incoming.items():
                if section == 'lcda_bindings' and isinstance(value, dict):
                    previous = target.get(name)
                    binding = deepcopy(previous) if isinstance(previous, dict) else {}
                    for field, item in value.items():
                        if field == 'overrides' and isinstance(item, dict):
                            previous = binding.get(field)
                            binding[field] = {**(previous if isinstance(previous, dict) else {}),
                                              **deepcopy(item)}
                        else:
                            binding[field] = deepcopy(item)
                    target[name] = binding
                else:
                    target[name] = deepcopy(value)
    return result


def defaults(scheme=None):
    generic = json.loads((RESOURCES / 'configs/numerical_defaults.json').read_text())
    config = {key: value for key, value in generic.items() if key in SECTIONS}
    config.setdefault('symbols',{})
    config.update(lcda_bindings={}, observable_transform='identity', wilson={})
    if scheme == 'source':
        profile = json.loads((RESOURCES / 'configs/sudakov_source.json').read_text())
        config = merge(config, {'evolution': profile['evolution']})
    return config


def resolve(upstream=None, parameters=None, *, scheme=None):
    return merge(defaults(scheme), upstream, parameters)


def from_plan(plan, library=None, *, frozen_line_shape=None):
    """Carry the same uniquely bound selected-library scalars into execution.

    Preflight and stages four/five must not disagree about which parameters
    the actual selected models supply. Ambiguous names remain unresolved;
    explicit task symbols retain highest priority.
    """
    from .planning_kinematics import _library, _names, numeric_symbols
    from .common import LCDA_LIBRARY
    from library.lcda.p_wave_line_shape import evaluate

    projectors, models = _library(plan, library)
    inventory = {'projectors': list(projectors.values()), 'numerical_models': list(models.values())}
    bindings = numeric_symbols(plan, inventory)[0]
    values = {}
    explicit = plan.get('output',{}).get('numeric_parameters',{})
    for symbol,value in bindings.items():
        name=str(symbol)
        if name in explicit.get('symbols',{}):continue
        if value.free_symbols:continue
        number=complex(value.evalf())
        values[name]=(number.real if abs(number.imag)<1e-15 else {'real':number.real,'imag':number.imag})
    settings = merge({'symbols': values}, explicit)
    selected = [models[name] for name in _names(plan).values() if name in models]
    line_shape = frozen_line_shape
    if line_shape is None:
        line_shape = evaluate(selected, settings['symbols'], LCDA_LIBRARY/'TWO_MESON_FORM_FACTORS_P.cq')
    if line_shape:
        settings = merge({'symbols': line_shape['symbols']}, settings)
    return settings, line_shape
