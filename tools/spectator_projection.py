"""Per-graph soft light-cone chart selection before tensor contraction.

Read the saved field endpoints, never regenerate a graph.  This exchanges the
retained plus/minus component, not the sign of a momentum or a final-state label.
Only hard bindings consume these overrides. LCDA tensors, auxiliary directions,
functions, arguments and the LCDA evolution chart keep their original bindings.
"""
from copy import deepcopy

from symbolic.engine_api import scalar as sp, algebra

SCHEMA = 'pqcd.spectator_projection.v1'


def light_cone(vector):
    return [(vector[0]+vector[3])/sp.sqrt(2),
            (vector[0]-vector[3])/sp.sqrt(2), vector[1], vector[2]]


def direction(vector):
    plus, minus = (sp.expand(v) for v in light_cone(vector)[:2])
    if plus != 0 and minus == 0:
        return 'plus'
    if minus != 0 and plus == 0:
        return 'minus'
    return None


def select(plan, network, context):
    """Inspect the initial light endpoints, using one rule for all valence sizes."""
    record = dict(schema=SCHEMA, applied=False, component_overrides={},
                  operation='exchange retained plus/minus; preserve transverse components',
                  scope='hard_kernel_only', lcda_bindings='unchanged',
                  final_momenta='fixed', source='X-simplify saved initial-light vertex endpoints')

    def unchanged(reason):
        record['reason'] = reason
        return record

    kin = plan['kinematics']
    initial = next((s for s in kin['states'] if s['state'] == 'initial'), None)
    if initial is None:
        return unchanged('No initial valence state')
    heavy = [p for p in initial['partons'] if p['constituent'].removeprefix('anti_') in ('b', 'c')]
    light = [p for p in initial['partons'] if p['constituent'].removeprefix('anti_') in ('u', 'd', 's')]
    if len(heavy) != 1 or len(light) != len(initial['partons'])-1:
        return unchanged('No unique heavy companion and light valence constituents')
    heavy = heavy[0]
    # A formal or two-component soft momentum has not made this approximation.
    # Do not silently replace it by a single-component chart.
    if any('components' not in p for p in initial['partons']):
        return unchanged('Initial momentum is formal; no retained component declared')
    fields = {}
    for factor in network['factors']:
        projector = factor.get('projector', {})
        for slot in (projector.get('field_binding', {}).get('field_slots', [])
                     or projector.get('slot_binding', [])):
            fields[slot['parton']] = slot
    decisions = [_decision(part, network, context, fields) for part in light]
    record['decisions'] = decisions
    selected = [d for d in decisions if d['applied']]
    if not selected:
        return unchanged('; '.join(dict.fromkeys(d['reason'] for d in decisions)))
    # Retain convenient single-line details, also for the one-emitter baryon case.
    if len(selected) == 1:
        record.update({key:value for key,value in selected[0].items() if key != 'applied'})
    soft = {part['momentum']: light_cone(context.vector(part['momentum'])) for part in light}
    for decision in selected:
        value = soft[decision['spectator_momentum']]
        value[0], value[1] = value[1], value[0]
    parent = light_cone(context.vector(initial['momentum']))
    companion = [sp.expand(parent[i]-sum(v[i] for v in soft.values())) for i in range(4)]
    if kin['coordinates'] == 'light_cone':
        order = kin.get('component_order', ['plus', 'minus', 'x', 'y'])
        positions = dict(zip(('plus', 'minus', 'x', 'y'), range(4)))
        encode = lambda values: [str(sp.expand(values[positions[key]])) for key in order]
    else:
        encode = lambda values: [str(sp.expand(v)) for v in
            ((values[0]+values[1])/sp.sqrt(2), values[2], values[3],
             (values[0]-values[1])/sp.sqrt(2))]
    changed = {d['spectator_momentum'] for d in selected}
    overrides = {name:encode(value) for name,value in soft.items() if name in changed}
    overrides[heavy['momentum']] = encode(companion)
    record.update(applied=True, reason='Same-direction quark legs at the initial light vertex',
                  companion_momentum=heavy['momentum'], initial_momentum=initial['momentum'],
                  original_components={p['momentum']:deepcopy(p['components']) for p in initial['partons']
                                       if p['momentum'] in overrides},
                  component_overrides=overrides, coordinates=kin['coordinates'],
                  component_order=kin.get('component_order', ['plus', 'minus', 'x', 'y']),
                  fraction_binding='unchanged; same LCDA field owns the same fraction',
                  conservation='heavy = initial hadron - sum(all initial light hard momenta)')
    return record


def _decision(light, network, context, fields):
    record = dict(applied=False, spectator_momentum=light['momentum'])
    def done(reason):
        record['reason'] = reason
        return record
    source_direction = direction(context.vector(light['momentum']))
    if source_direction is None:
        return done('Initial light momentum has no unique retained light-cone component')
    spectator = next((p for p, slot in fields.items() if slot['momentum'] == light['momentum']), None)
    pairs = network['metadata'].get('fermion_pairs', [])
    partners = {a: b for pair in pairs for a, b in (pair, pair[::-1])}
    end = partners.get(str(spectator)+'|external', '')
    vertex, _, port = end.partition('|')
    factor = next((f for f in network['factors'] if f['id'] == vertex), None)
    if factor is None or factor['rule_id'] not in ('quark_gluon', 'quark_photon'):
        return done('Initial light endpoint is not directly attached to a quark-boson vertex')
    other_port = 'in' if port == 'out' else 'out'
    other_end = partners.get(vertex+'|'+other_port, '')
    other_name = other_end.partition('|')[0]
    other = fields.get(other_name)
    if other is not None:
        momentum = context.vector(other['momentum'])
        other_label = other['momentum']
    else:
        index = factor['indices']['si' if other_port == 'in' else 'so']
        propagator = next((f for f in network['factors'] if f['rule_id'] == 'quark_propagator'
                           and index in f['indices'].values()), None)
        if propagator is None:
            return done('Other vertex fermion leg has no saved momentum binding')
        momentum = context.binding(propagator['bindings']['momentum'])
        other_label = propagator['id']
    target_direction = direction(momentum)
    record.update(spectator_parton=spectator, spectator_momentum=light['momentum'],
                  vertex=vertex, rule_id=factor['rule_id'], other_fermion_leg=other_label,
                  initial_direction=source_direction, other_direction=target_direction)
    if target_direction is None:
        return done('Other vertex fermion leg has no unique light-cone direction')
    if target_direction != source_direction:
        return done('Initial light and connected quark already retain opposite components')
    record.update(applied=True, effective_direction='minus' if source_direction == 'plus' else 'plus')
    return done('Same-direction quark legs at the initial light vertex')


def apply_hard_projection(context, record):
    """Change hard parton vectors only; do not rebind LCDA/auxiliary vectors."""
    if not record or not record.get('applied'):
        return
    if record.get('schema') != SCHEMA:
        raise ValueError('Unknown saved spectator projection schema')
    if record.get('scope') != 'hard_kernel_only':
        raise ValueError('Spectator projection must leave LCDA bindings fixed')
    for name,components in record['component_overrides'].items():
        value = sp.ImmutableMatrix([context.read(str(x)) for x in components])
        if record['coordinates'] == 'light_cone':
            slots = dict(zip(record['component_order'], value))
            value = algebra.FromLightCone(sp.ImmutableMatrix([slots[k] for k in ('plus','minus','x','y')]))
        context.vectors[name] = value
