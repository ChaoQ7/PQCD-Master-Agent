"""Read the eta flavor convention; never evaluate stored expressions as code."""
import json
import math
from pathlib import Path

from .common import LCDA_LIBRARY


def load_mixing(library=LCDA_LIBRARY):
    path = Path(library) / 'FLAVOR_MIXING.cq'
    data = json.loads(path.read_text(encoding='utf-8'))
    if data.get('schema') != 'pqcd.lcda_flavor_mixing.v1':
        raise ValueError('不支持的 LCDA 味态混合格式')
    if (data.get('basis_order') != ['eta_q', 'eta_s'] or
            data.get('physical_order') != ['eta', 'eta_prime'] or
            data.get('rotation') != [['Cos(phi)', '-Sin(phi)'], ['Sin(phi)', 'Cos(phi)']]):
        raise ValueError('eta 混合基底、顺序或符号与当前约定不符')
    return data


def flavor_components(state, *, angle_deg=None, library=LCDA_LIBRARY):
    """Return amplitude weights for pure flavor components, not form factors.

    No uncertainties are propagated. The existing library supplies the angle
    only when an angle is needed and no explicit override was supplied.
    """
    data = load_mixing(library)
    if state not in data['basis_states'] and state not in data['physical_states']:
        raise ValueError('未登记的混合态：' + str(state))
    values = {'1': 1.0, '1/Sqrt(2)': 1 / math.sqrt(2)}
    if state in data['physical_states']:
        if angle_deg is None:
            angles = []
            for key in ('parameter_reference', 'consistency_reference'):
                ref = data['angle'][key]
                records = json.loads((Path(library) / ref['file']).read_text(encoding='utf-8'))
                matches = [r for r in records if r['name'] == ref['state']]
                if len(matches) != 1:
                    raise ValueError('混合角来源必须唯一')
                param = matches[0]['parameters'][ref['parameter']]
                if param['unit'] != 'degree':
                    raise ValueError('混合角须以 degree 给出')
                angles.append(param['value'])
            if angles[0] != angles[1]:
                raise ValueError('eta_q 与 eta_s 的混合角不一致，请显式指定 angle_deg')
            angle_deg = angles[0]
        if type(angle_deg) not in (int, float) or not math.isfinite(angle_deg):
            raise ValueError('混合角必须是有限实数，单位 degree')
        angle = math.radians(angle_deg)
        values.update({'Cos(phi)': math.cos(angle), 'Sin(phi)': math.sin(angle),
                       '-Sin(phi)': -math.sin(angle)})
        bases = data['physical_states'][state]['components']
    else:
        bases = [{'basis': state, 'coefficient': '1'}]
    result = []
    for basis in bases:
        for component in data['basis_states'][basis['basis']]['components']:
            result.append({'basis': basis['basis'], 'quark': component['quark'],
                           'antiquark': component['antiquark'],
                           'weight': values[basis['coefficient']] * values[component['coefficient']]})
    return result
