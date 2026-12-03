"""Load external CQ LCDA records and attach them to a calculation task."""
from __future__ import annotations

from copy import deepcopy
import json
import os
from pathlib import Path

from .lcda_cq import read_records, projectors, canonical_spec
from utils.contracts import schema_errors


SCHEMA_NAME = 'cpqcd.lcda.cq.v1'
LCDA_LIBRARY = Path(os.getenv(
    'PQCD_LCDA_LIBRARY',
    str(Path(__file__).resolve().parents[4] / 'library' / 'lcda'),
))


def companion_path(path):
    return Path(path).with_suffix('.inputs.json')


def load(path: str | Path) -> dict:
    path = Path(path)
    records = read_records(path)
    schema_path = LCDA_LIBRARY / 'lcda.schema.json'
    errors = schema_errors(records, json.loads(schema_path.read_text(encoding='utf-8')))
    if errors:
        raise ValueError('Invalid CQ schema: ' + '; '.join(errors))
    companion = companion_path(path)
    settings = json.loads(companion.read_text(encoding='utf-8')) if companion.is_file() else {}
    if not isinstance(settings, dict) or set(settings) - {'bindings', 'symbols', 'functions', 'distributions', 'conventions'}:
        raise ValueError('CQ companion contains unknown task settings')
    return {'schema': SCHEMA_NAME, 'records': records, **settings}


def _merge_named(target: dict, incoming: dict, label: str) -> None:
    for name, value in incoming.items():
        if name in target and target[name] != value:
            raise ValueError(f'Conflicting {label} definition: {name}')
        target[name] = deepcopy(value)


def attach(spec: dict, documents: list[dict]) -> dict:
    """Attach external LCDA documents to an in-memory task specification.

    The task keeps ownership of graph routing and approximations. LCDA files
    contribute projectors, their scalar distribution bindings, and the
    declared symbols/functions required to parse those expressions.
    """
    result = deepcopy(spec)
    if not documents:
        return result
    if 'projectors' not in result:
        raise ValueError('LCDA attachment requires task projectors')
    definitions = result.get('process_definitions', {})
    definitions.setdefault('symbols', {})
    definitions.setdefault('functions', {})
    convolution = definitions.setdefault('convolution', {})
    distributions = convolution.setdefault('distributions', {})
    bindings = result.pop('_lcda_bindings', {})

    for document in documents:
        if not isinstance(document, dict) or document.get('schema') != SCHEMA_NAME:
            raise ValueError('LCDA attachment requires validated CQ records')
        loaded = document
        if not result.get('process_definitions') and any(loaded.get(k) for k in ('symbols', 'functions', 'distributions')):
            raise ValueError('LCDA symbol and distribution declarations require task process_definitions')
        local_bindings = {**bindings, **loaded.get('bindings', {})}
        process = result.get('graph_process', {})
        roles = {process[state]['projector']: state for state in ('initial', 'final') if state in process}
        selected = [r for r in loaded['records'] if not roles or r['name'] in roles]
        if not selected:
            raise ValueError('CQ collection has no external state referenced by this graph')
        for record in selected:
            if record['name'] in roles and record['state'] != roles[record['name']]:
                raise ValueError('CQ initial/final role disagrees with the graph: ' + record['name'])
        incoming = projectors(selected, local_bindings)
        if result['projectors']:
            result['projectors'] = canonical_spec(result)['projectors']
        _merge_named(result['projectors'], incoming, 'projector')
        _merge_named(definitions['symbols'], loaded.get('symbols', {}), 'LCDA symbol')
        _merge_named(definitions['functions'], loaded.get('functions', {}), 'LCDA function')
        for name, binding in loaded.get('distributions', {}).items():
            expression = binding['expression']
            if name in distributions and distributions[name] != expression:
                raise ValueError(f'Conflicting distribution binding: {name}')
            distributions[name] = expression
    return result


def load_and_attach(spec: dict, paths: list[str | Path]) -> dict:
    return attach(spec, [load(path) for path in paths])
