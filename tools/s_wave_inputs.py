"""Validate explicit physical S-wave flavor sums at the public plan boundary."""
import json
from .common import LCDA_LIBRARY


def validate_plan(plan):
    path=LCDA_LIBRARY/'LCDA_2M_S.cq'
    if not path.is_file():return
    records={r['name']:r for r in json.loads(path.read_text())}
    process=plan['task']['description']['process']
    names={'initial':process['initial'],**{s['id']:s['name'] for s in process['finals']}}
    for state in plan['kinematics']['states']:
        record=records.get(state.get('lcda',names.get(state['state'])))
        if not record:continue
        required=record['field_convention'].get('required_flavor_components')
        if not required:continue
        rows=state.get('flavor_components')
        if rows is None:
            raise ValueError(record['name']+': full f980 requires explicit uubar, ddbar, ssbar flavor_components; use a named _uubar/_ddbar/_ssbar_S record for one component. Read pqcd_context(two_meson=true) for the approved [R,R,1] rows.')
        from .flavor_components import expand
        expand(dict(kinematics=dict(states=[state])))
        flavors=[tuple(row[1:]) for row in rows]
        if len(flavors)!=3 or set(flavors)!={tuple(r[1:]) for r in required}:
            raise ValueError(record['name']+': full f980 must retain uubar, ddbar and ssbar once each')
