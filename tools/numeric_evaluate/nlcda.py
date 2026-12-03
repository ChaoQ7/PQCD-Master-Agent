"""Read scalar wave functions from NLCDA_*.cq without executing Python code.

Projector matrices remain in LCDA.cq. This module supplies scalar evaluations
and normalization integrals; it does not implement a baryon amplitude backend.
"""
from __future__ import annotations

import ast
from copy import deepcopy
from functools import lru_cache
import json
import math
import operator
from pathlib import Path
import re


from tools.common import LCDA_LIBRARY
DEFAULT_LIBRARY = LCDA_LIBRARY
LIBRARY_FILES = tuple(f'NLCDA_{suffix}.cq' for suffix in
                      ('BM', 'PM', 'VM', 'HM', 'CC', 'LB', 'BB', 'CB'))
_BINARY = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
           ast.Div: operator.truediv, ast.Pow: operator.pow}
_UNARY = {ast.UAdd: operator.pos, ast.USub: operator.neg}
_FUNCTIONS = {'Sqrt', 'Exp', 'Sin', 'Cos', 'Log', 'DiracDelta'}
_NUMERIC_NAMES = {'Sqrt':'sqrt', 'Exp':'exp', 'Sin':'sin', 'Cos':'cos', 'Log':'log'}


@lru_cache(maxsize=2048)
def _parse(expression: str):
    tree = ast.parse(expression, mode='eval').body
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant):
            if type(node.value) not in (int, float) or not math.isfinite(node.value):
                raise ValueError('Only finite numeric literals are allowed')
        elif isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in _FUNCTIONS:
                raise ValueError('Unsupported scalar function')
            if len(node.args) != 1 or node.keywords:
                raise ValueError('Scalar functions require one positional argument')
        elif isinstance(node, (ast.Name, ast.Load, ast.BinOp, ast.UnaryOp,
                               *_BINARY.keys(), *_UNARY.keys())):
            pass
        else:
            raise ValueError(f'Unsupported scalar syntax: {type(node).__name__}')
    return tree


def _run(node, resolve, functions):
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name):
        return resolve(node.id)
    if isinstance(node, ast.BinOp):
        return _BINARY[type(node.op)](_run(node.left, resolve, functions),
                                      _run(node.right, resolve, functions))
    if isinstance(node, ast.UnaryOp):
        return _UNARY[type(node.op)](_run(node.operand, resolve, functions))
    if isinstance(node, ast.Call):
        if node.func.id == 'DiracDelta':
            raise ValueError('DiracDelta is a distribution; use convolve_delta()')
        return functions[node.func.id](_run(node.args[0], resolve, functions))
    raise ValueError('Unsupported scalar expression')


def load(path: str | Path = DEFAULT_LIBRARY) -> dict[str, dict]:
    """Return records indexed by the matching LCDA external-state name."""
    path = Path(path)
    if path.is_dir():
        result = {}
        for filename in LIBRARY_FILES:
            incoming = load(path / filename)
            duplicate = result.keys() & incoming.keys()
            if duplicate:
                raise ValueError(f'Duplicate NLCDA external states: {sorted(duplicate)}')
            result.update(incoming)
        return result
    if path.suffix != '.cq':
        raise ValueError('NLCDA libraries must use the .cq extension')
    def unique_pairs(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f'Duplicate NLCDA key: {key}')
            result[key] = value
        return result
    records = json.loads(path.read_text(encoding='utf-8'), object_pairs_hook=unique_pairs,
                         parse_constant=lambda value: (_ for _ in ()).throw(
                             ValueError(f'Nonfinite JSON number: {value}')))
    if not isinstance(records, list) or not records:
        raise ValueError('NLCDA file must contain a nonempty external-state array')
    result = {}
    for record in records:
        if not isinstance(record, dict) or not isinstance(record.get('name'), str):
            raise ValueError('Each NLCDA record requires a name')
        name = record['name']
        if name in result:
            raise ValueError(f'Duplicate NLCDA external state: {name}')
        if not all(isinstance(record.get(key), dict) for key in
                   ('parameters', 'auxiliary', 'derived', 'distributions')):
            raise ValueError(f'{name}: missing scalar model fields')
        groups = [set(record[key]) for key in
                  ('parameters', 'auxiliary', 'derived', 'distributions')]
        identifiers = set().union(*groups, record['variables'])
        if any(not re.fullmatch('[a-z][a-z0-9_]*', key) for key in identifiers):
            raise ValueError(f'{name}: scalar identifiers must be lowercase')
        if sum(map(len, groups)) != len(set().union(*groups)):
            raise ValueError(f'{name}: scalar symbol is defined twice')
        expressions = list(record['auxiliary'].values())
        expressions += [item['expression'] for item in record['distributions'].values()]
        for item in record['distributions'].values():
            if item.get('kind') == 'delta':
                expressions += [item['support'], item['weight']]
        for recipe in record['derived'].values():
            if recipe.get('kind') == 's_wave_form_factor':
                from .s_wave import validate_recipe
                validate_recipe(record, recipe['recipe'])
                continue
            if recipe.get('kind') != 'normalization_integral':
                raise ValueError(f'{name}: unsupported derived parameter')
            expressions += [recipe['integrand'], recipe['target']]
        allowed = set().union(*groups, record['variables'], {'Pi'}, _FUNCTIONS)
        for expression in expressions:
            unknown = {n.id for n in ast.walk(_parse(expression))
                       if isinstance(n, ast.Name)} - allowed
            if unknown:
                raise ValueError(f'{name}: undefined symbols {sorted(unknown)}')
        result[name] = record
    return result


class ScalarModel:
    """Selected model with explicit parameter overrides and cached integrals."""

    def __init__(self, record: dict, *, overrides=None, allow_source_ambiguity=False):
        self.record = deepcopy(record)
        self._values = {name: item['value'] for name, item in record['parameters'].items()}
        for name, value in (overrides or {}).items():
            if name not in self._values:
                raise ValueError(f'Unknown model parameter: {name}')
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f'{name}: override must be finite')
            allowed = record['parameters'][name].get('allowed_values')
            if allowed is not None and value not in allowed:
                raise ValueError(f'{name}: expected one of {allowed}')
            self._values[name] = value
        self._normalizations = {}
        self._allow_source_ambiguity = allow_source_ambiguity
        if self.record.get('s_wave'):
            from .s_wave import validate_parameters
            validate_parameters(self)

    def _value(self, symbol, point, stack, memo, functions):
        if symbol in memo:
            return memo[symbol]
        if symbol in stack:
            raise ValueError(f'Cyclic scalar definition: {symbol}')
        stack = stack | {symbol}
        if symbol in point:
            value = point[symbol]
        elif symbol == 'Pi':
            value = math.pi
        elif symbol in self._values:
            value = self._values[symbol]
            if value is None:
                raise ValueError(f'{self.record["name"]}: missing input {symbol}')
        elif symbol in self.record['derived']:
            value = self._normalization(symbol, stack, functions)
        else:
            expr = self.record['auxiliary'].get(symbol)
            if expr is None:
                item = self.record['distributions'].get(symbol)
                if item is None:
                    raise ValueError(f'Undefined scalar symbol: {symbol}')
                if item.get('status') == 'source_ambiguity' and not self._allow_source_ambiguity:
                    raise ValueError(f'{symbol}: source formula needs clarification')
                expr = item['expression']
            value = _run(_parse(expr),
                         lambda key: self._value(key, point, stack, memo, functions), functions)
        memo[symbol] = value
        return value

    def _normalization(self, symbol, stack, functions):
        if symbol not in self._normalizations:
            import mpmath
            mp = mpmath.mp.clone()
            mp.dps = 25
            funcs = {name: getattr(mp, _NUMERIC_NAMES[name]) for name in _FUNCTIONS - {'DiracDelta'}}
            recipe = self.record['derived'][symbol]
            variable = recipe['variable']
            lower, upper = recipe['bounds']
            fixed = recipe.get('fixed', {})
            def integrand(x):
                point = {**fixed, variable: x}
                return _run(_parse(recipe['integrand']),
                            lambda key: self._value(key, point, stack, {}, funcs), funcs)
            target = _run(_parse(recipe['target']),
                          lambda key: self._value(key, fixed, stack, {}, funcs), funcs)
            integral = mp.quad(integrand, [lower, (lower + upper) / 2, upper])
            if not mp.isfinite(integral) or integral == 0:
                raise ValueError(f'{symbol}: invalid normalization integral')
            self._normalizations[symbol] = float(target / integral)
        return self._normalizations[symbol]

    def _point(self, point):
        if set(point) != set(self.record['variables']):
            raise ValueError('Supply exactly these coordinates: ' + ', '.join(self.record['variables']))
        if any(not math.isfinite(value) for value in point.values()):
            raise ValueError('Coordinates must be finite')
        if 'x' in point and not 0 < point['x'] < 1:
            raise ValueError('Expected 0 < x < 1')
        if 'b' in point and point['b'] < 0:
            raise ValueError('Expected b >= 0 in GeV**-1')
        if 'x2' in point:
            if point['x2'] <= 0 or point['x3'] <= 0 or point['x2'] + point['x3'] >= 1:
                raise ValueError('Expected x2 > 0, x3 > 0, x2 + x3 < 1')
            if 'x1' in point and (point['x1'] <= 0 or
                                  not math.isclose(sum(point.values()), 1, rel_tol=0, abs_tol=1e-12)):
                raise ValueError('Expected x1 > 0 and x1+x2+x3 == 1')
        return point

    def evaluate(self, symbol: str, **coordinates) -> float:
        if symbol not in self.record['distributions']:
            raise ValueError(f'Unknown distribution for {self.record["name"]}: {symbol}')
        point = self._point(coordinates)
        if self.record.get('s_wave'):
            from .s_wave import evaluate
            return evaluate(self, symbol, point)
        funcs = {name: getattr(math, _NUMERIC_NAMES[name]) for name in _FUNCTIONS - {'DiracDelta'}}
        for name in self.record.get('active_scales', []):
            if self._value(name, {}, set(), {}, funcs) <= 0:
                raise ValueError(f'{name}: exponential scale must be positive')
        value = float(self._value(symbol, point, set(), {}, funcs))
        if not math.isfinite(value):
            raise ValueError(f'{symbol}: nonfinite model value')
        return value

    def parameter(self, symbol: str) -> float:
        """Resolve a constant or derived normalization, without coordinates."""
        funcs = {name: getattr(math, _NUMERIC_NAMES[name]) for name in _FUNCTIONS - {'DiracDelta'}}
        value = float(self._value(symbol, {}, set(), {}, funcs))
        if not math.isfinite(value):
            raise ValueError(f'{symbol}: nonfinite parameter')
        return value

    def convolve_delta(self, symbol: str, kernel):
        """Evaluate integral_0^1 delta(x-support)*weight*kernel(x) dx."""
        item = self.record['distributions'][symbol]
        if item.get('kind') != 'delta':
            raise ValueError(f'{symbol} is not a delta distribution')
        funcs = {name: getattr(math, _NUMERIC_NAMES[name]) for name in _FUNCTIONS - {'DiracDelta'}}
        resolve = lambda key: self._value(key, {}, set(), {}, funcs)
        support = float(_run(_parse(item['support']), resolve, funcs))
        if not 0 < support < 1:
            raise ValueError('Delta support must lie inside (0, 1)')
        weight = float(_run(_parse(item['weight']), resolve, funcs))
        return weight * kernel(support)


def select(name: str, path: str | Path = DEFAULT_LIBRARY, **settings) -> ScalarModel:
    records = load(path)
    s_path = Path(path) / 'NLCDA_2M_S.cq'
    if name not in records and Path(path).is_dir() and s_path.is_file():
        records.update(load(s_path))
    record = records[name]
    if record.get('selection_status') == 'legacy_generic':
        raise ValueError('Select an explicit kaon charge-state model, not ' + name)
    # Every selection starts from CQ again. Overrides use the source convention.
    if record.get('numerical_conversion', {}).get('enabled', False):
        import importlib.util
        model = ScalarModel(record, **settings)
        record = deepcopy(record)
        for parameter, value in model._values.items():
            record['parameters'][parameter]['value'] = value
        processor = LCDA_LIBRARY / 'source_moments.py'
        spec = importlib.util.spec_from_file_location('pqcd_source_moments', processor)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return ScalarModel(module.convert(record))
    return ScalarModel(record, **settings)
