"""Resolve planner references without inventing missing physics or running a model."""
import hashlib
import json
import re
from copy import deepcopy
from pathlib import Path

from .common import FEYNMAN, LCDA_LIBRARY
from .lcda_context import PROJECTOR_FILES


def resolve_plan(plan, output_dir, *, persist=True):
    """Write auditable library inputs; incomplete bindings never become engine specs."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    sources = {}

    def read(path):
        path = Path(path)
        raw = path.read_bytes()
        sources[str(path.resolve())] = hashlib.sha256(raw).hexdigest()
        return json.loads(raw)

    def select(records, name, label):
        matches = [r for r in records if r.get('name') == name]
        if len(matches) != 1:
            raise ValueError(f'{label} 名称必须唯一且严格匹配：{name}（找到 {len(matches)} 项）')
        return deepcopy(matches[0])

    process = plan['task']['description']['process']
    requests = [('initial', process['initial'])]
    requests.extend((s['id'], s['name']) for s in process['finals'])
    ids = [s[0] for s in requests]
    if len(ids) != len(set(ids)):
        raise ValueError('初末态 ID 重复')
    kinematics = plan['kinematics']
    states = kinematics['states']
    if len(states) != len(ids) or {s['state'] for s in states} != set(ids):
        raise ValueError('kinematics.states 必须与初末态逐一对应')
    projectors = []
    for filename in PROJECTOR_FILES:
        path = LCDA_LIBRARY / filename
        if path.is_file():
            projectors.extend(read(path))
    mixing_path = LCDA_LIBRARY / 'FLAVOR_MIXING.cq'
    mixing = read(mixing_path) if mixing_path.is_file() else None
    numerical = []
    for path in sorted(LCDA_LIBRARY.glob('NLCDA_*.cq')):
        numerical.extend(read(path))
    twists = plan['calculation']['twists']
    if not isinstance(twists, list) or not twists:
        raise ValueError('calculation.twists 必须是非空列表')
    labels = set()
    for twist in twists:
        if type(twist) is int and twist > 0:
            labels.add(f'twist-{twist}')
        elif isinstance(twist, str) and (twist == 'twist-unclassified' or
                (twist.startswith('twist-') and twist[6:].isdigit() and int(twist[6:]) > 0)):
            labels.add(twist)
        else:
            raise ValueError(f'不明确的 twist：{twist}；请用整数、twist-N 或 twist-unclassified')
    resolved, selected, missing = [], [], []
    for state_id, name in requests:
        selection = None
        kin = deepcopy(next(s for s in states if s['state'] == state_id))
        if len(kin['partons'])==1 and kin['partons'][0]['constituent']=='photon':continue
        basis_name = kin.get('lcda',name)
        if mixing and name in mixing['physical_states']:
            from .lcda_mixing import flavor_components
            from .errors import UnsupportedProcessError
            final_names = [p['constituent'] for p in kin['partons']]
            candidates = flavor_components(name, library=LCDA_LIBRARY)
            matches = [c for c in candidates if sorted([c['quark'], c['antiquark']]) == sorted(final_names)]
            if len(matches) != 1:
                raise UnsupportedProcessError('混合态分量必须与末态部分子和旁观者唯一匹配')
            chosen_component = matches[0]
            basis_name = chosen_component['basis']
            selection = {'physical_state': name, 'selected': chosen_component,
                         'excluded': [dict(c, reason='与指定外态味道分量不匹配') for c in candidates if c != chosen_component],
                         'applied_at': 'projector_normalization', 'scope': 'explicit external flavor component'}
        record = select(projectors, basis_name, 'LCDA')
        from .lcda_binding import validate_physical_state
        validate_physical_state(record, kin['partons'])
        expected_role = 'initial' if state_id == 'initial' else 'final'
        if record['state'] != expected_role:
            raise ValueError(f'{name} 的库角色为 {record["state"]}，不能直接当作 {expected_role}')
        available = {k for k in record if k.startswith('twist-')}
        chosen = available & labels
        if not chosen:
            raise ValueError(f'{name} 无所选 twist；库中可用：{sorted(available)}')
        for key in available - chosen:
            del record[key]
        models=[r for r in numerical if r.get('name')==basis_name]
        if len(models)>1:raise ValueError('Duplicate NLCDA: '+basis_name)
        model=deepcopy(models[0]) if models else None
        if selection and not kin.get('flavor_component'):
            record['name'] = name
            record['normalization'] = '(' + record['normalization'] + ') * flavor_weight'
            if model is not None:
                model['name'] = name
                model['parameters']['flavor_weight'] = {'value': selection['selected']['weight'], 'unit': '1'}
        if not kin['partons'] or any('components' in p and len(p['components'])!=4 for p in kin['partons']):
            raise ValueError(f'{state_id}: 部分子动量须有名称；给出分量时须有四个')
        selected.append(record)
        resolved.append({'id': state_id, 'name': name, 'projector': record,
                         'numerical_model': model, 'kinematics': kin,
                         **({'mixing_selection': selection} if selection else {})})
        missing.append(f'{state_id}: 库中没有完整的 constituent 登记；需绑定场序、味道、颜色及投影符号到任务变量')
    two_meson = any('two-meson' in s['projector']['type'] for s in resolved)
    observables = None
    if two_meson:
        registries = {}
        for wave, filename in [('P', 'TWO_MESON_FORM_FACTORS_P.cq'), ('S', 'TWO_MESON_FORM_FACTORS_S.cq')]:
            if any(s['projector']['type'] == wave+'-wave two-meson' for s in resolved):
                registries[wave] = read(LCDA_LIBRARY / filename)
        observables = registries.get('P') if set(registries)=={'P'} else registries
    from .feynman_rules import get_rules
    rules = get_rules()
    interaction = plan['interaction']
    interactions = []
    if interaction['kind'] not in ('operator', 'hamiltonian'):
        raise ValueError('interaction.kind 必须是 operator 或 hamiltonian')
    if not isinstance(interaction['names'], list) or not interaction['names']:
        raise ValueError('interaction.names 必须是非空列表')
    for name in interaction['names']:
        if interaction['kind'] == 'operator' and name in rules['rules']:
            interactions.append({'name': name, 'definition': rules['rules'][name],
                                 'conventions': rules['conventions'], 'status': rules['status']})
            missing.append(f'{name}: 通用顶点已读取；仍需任务的味道、指标和系数绑定及约定审查')
        else:
            missing.append(f'{interaction["kind"]}: 未找到可读取的登记项 {name}')
    missing.append('振幅计算对象由消费工具根据规划、图和库在内部构建')
    result = {'schema': 'pqcd.resolved_plan.v1', 'status': 'needs_task_bindings',
              'engine_ready': False, 'plan': deepcopy(plan), 'states': resolved,
              'interactions': interactions, 'sources': sources, 'missing': missing}
    if mixing and any(name in mixing['basis_states'] or name in mixing['physical_states'] for _, name in requests):
        result['flavor_mixing'] = mixing
    if observables is not None:
        result['two_meson_observables'] = observables
    if not persist:
        return result
    (output_dir / 'selected.lcda.cq').write_text(
        json.dumps(selected, ensure_ascii=False, indent=2), encoding='utf-8')
    (output_dir / 'resolved_input.json').write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    return result


if __name__ == '__main__':
    import argparse
    import yaml
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('plan', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = resolve_plan(yaml.safe_load(args.plan.read_text(encoding='utf-8')), args.output)
    print(json.dumps({'status': result['status'], 'missing': result['missing']}, ensure_ascii=False, indent=2))
