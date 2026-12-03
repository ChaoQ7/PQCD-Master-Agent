"""Small, explicit JSON contract validator (no code evaluation or third-party runtime)."""
from __future__ import annotations

import re
from fractions import Fraction


def schema_errors(value, schema: dict, root=None, location='$') -> list[str]:
    root = schema if root is None else root
    if '$ref' in schema:
        ref = schema['$ref']
        if not ref.startswith('#/'):
            raise ValueError('Only local schema references are supported')
        target = root
        for part in ref[2:].split('/'):
            target = target[part]
        return schema_errors(value, target, root, location)
    errors = []
    kind = schema.get('type')
    valid = {'object': isinstance(value, dict), 'array': isinstance(value, list),
             'string': isinstance(value, str), 'integer': type(value) is int,
             'boolean': type(value) is bool, 'number': type(value) in (int, float)}
    if kind and not valid[kind]:
        return [f'{location}: expected {kind}']
    if 'enum' in schema and value not in schema['enum']:
        errors.append(f'{location}: value not in {schema["enum"]}')
    if isinstance(value, dict):
        for key in schema.get('required', []):
            if key not in value:
                errors.append(f'{location}.{key}: required')
        props = schema.get('properties', {})
        patterns = schema.get('patternProperties', {})
        for key, child in value.items():
            if key in props:
                errors.extend(schema_errors(child, props[key], root, f'{location}.{key}'))
            elif any(re.search(pattern, key) for pattern in patterns):
                for pattern, child_schema in patterns.items():
                    if re.search(pattern, key):
                        errors.extend(schema_errors(child, child_schema, root, f'{location}.{key}'))
            else:
                extra = schema.get('additionalProperties', True)
                if extra is False:
                    errors.append(f'{location}.{key}: unknown field')
                elif isinstance(extra, dict):
                    errors.extend(schema_errors(child, extra, root, f'{location}.{key}'))
        if len(value) < schema.get('minProperties', 0):
            errors.append(f'{location}: too few properties')
    if isinstance(value, list):
        if len(value) < schema.get('minItems', 0):
            errors.append(f'{location}: too few items')
        for i, child in enumerate(value):
            if 'items' in schema:
                errors.extend(schema_errors(child, schema['items'], root, f'{location}[{i}]'))
    if isinstance(value, str):
        if len(value) < schema.get('minLength', 0):
            errors.append(f'{location}: empty string')
        if 'pattern' in schema and re.fullmatch(schema['pattern'], value) is None:
            errors.append(f'{location}: invalid format')
    return errors


def add_momentum(target: dict, momentum: dict, sign: int = 1):
    """Exact rational linear combinations in a declared momentum basis."""
    for symbol, coefficient in momentum.items():
        target[symbol] = target.get(symbol, Fraction(0)) + sign * Fraction(coefficient)
        if not target[symbol]:
            del target[symbol]


def nonempty_text(value):
    return isinstance(value, str) and bool(value.strip())
