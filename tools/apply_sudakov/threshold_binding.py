"""Bind a selected jet prescription to the SAME saved quark propagator.

All physics expressions are stage-three inputs. This module only associates
their stored denominator order with factor/edge identities, removes transverse
components for the already-selected Fourier virtuality, and binds its affine
endpoint variable. It never constructs a propagator or changes its i0.
"""
import json
from symbolic.engine_api import scalar as sp, substitute
from tools.projection_checks import normal


def two_meson_states(plan, payload):
    from tools.common import LCDA_LIBRARY
    kinds = {r['name']:r.get('type','') for path in LCDA_LIBRARY.glob('LCDA*.cq')
             for r in json.loads(path.read_text(encoding='utf-8'))}
    selected = {}
    for entry in payload['amplitudes']:
        for factor in entry.get('tensor_contraction',{}).get('factors',[]):
            p = factor.get('projector') or {}
            if 'two-meson' in kinds.get(p.get('lcda'), '').lower():
                selected[p['state']] = p['lcda']
    # The current coordinate adapter also has an original plan. Explicit LCDA
    # selection there is authoritative; the process name is its existing
    # default binding when no lcda override was specified.
    process = plan.get('task',{}).get('description',{}).get('process',{})
    names = {'initial':process.get('initial'), **{s['id']:s['name'] for s in process.get('finals',[])}}
    for state in plan['kinematics']['states']:
        name = state.get('lcda',names.get(state['state']))
        if 'two-meson' in kinds.get(name,'').lower():
            selected[state['state']] = name
    return selected


def _quark_factor_id(graph, route):
    endpoints = set(route.get('endpoints', []))
    candidates = []
    for edge in graph.get('internal_lines', graph.get('edges', [])):
        if edge.get('rule_id') == 'quark_propagator':
            ports = set(edge.get('endpoints', []))
        elif edge.get('kind') == 'fermion':
            ports = {edge['source']+'__'+edge['source_port'], edge['target']+'__'+edge['target_port']}
        else:
            continue
        if endpoints and ports == endpoints:
            candidates.append(edge['id'])
    if len(candidates) != 1:
        raise ValueError('Threshold binding needs one saved quark edge for CXZ endpoints '+str(sorted(endpoints)))
    return candidates[0]


def saved_quark_virtuality(entry, denominators, graph, route, coords, kernel):
    from tools.symbolic_tensor import _nodes
    edge_id = _quark_factor_id(graph, route)
    ordered = []
    for factor in entry.get('tensor_contraction', {}).get('factors', []):
        ordered.extend([factor]*len(_nodes(factor['expression'], 'FeynmanDenominator')))
    if len(ordered) != len(denominators):
        raise ValueError('Saved propagator identities and denominator order disagree at '+graph['id'])
    matches = [i for i,f in enumerate(ordered) if f['id'] == edge_id and f['rule_id'] == 'quark_propagator']
    if len(matches) != 1:
        raise ValueError('Threshold binding cannot identify the saved quark denominator '+edge_id+' at '+graph['id'])
    index = matches[0];factor = ordered[index];denominator = denominators[index]
    transverse = {v:sp.S.Zero for pair in coords.pairs for v in pair}
    # Same Q=-D convention as both Fourier implementations. Keep this signed
    # quantity and its branch separately from the real jet argument.
    virtuality_with_i0 = normal(-substitute(denominator, transverse))
    i0 = coords.read(str(factor['bindings']['i0']))
    regulators = {s:sp.S.Zero for s in virtuality_with_i0.free_symbols if str(s) in ('epsilon','i0')}
    if i0 != 0:
        regulators[i0] = sp.S.Zero
    real_virtuality = normal(substitute(virtuality_with_i0, regulators))
    virtualities = kernel['longitudinal_virtualities']
    if index >= len(virtualities) or normal(substitute(virtualities[index],regulators)-real_virtuality) != 0:
        raise ValueError('Fourier and threshold virtualities refer to different propagators at '+graph['id'])
    return dict(edge_id=edge_id, denominator_index=index, denominator=denominator,
                virtuality_with_i0=virtuality_with_i0, virtuality=real_virtuality,
                i0=i0, momentum_binding=factor['bindings']['momentum'])


def affine_argument(virtuality, endpoint, fractions):
    """Resolve V=C(x-x0) in the LCDA endpoint's original x or 1-x chart."""
    fractions = set(fractions)
    variables = endpoint.free_symbols & fractions
    if len(variables) != 1:
        raise ValueError('Shifted threshold needs one independent LCDA endpoint fraction')
    variable = next(iter(variables));dx = normal(endpoint.diff(variable))
    if dx == 0 or variable in dx.free_symbols:
        raise ValueError('Threshold endpoint is not affine in its LCDA fraction')
    C = normal(virtuality.diff(variable)/dx)
    if C == 0 or variable in C.free_symbols:
        raise ValueError('Shifted threshold needs a nonzero linear longitudinal virtuality')
    if virtuality.free_symbols & (fractions-{variable}):
        raise ValueError('No shifted-threshold prescription for a multi-fraction virtuality')
    ratio = normal(virtuality/C);shift = normal(endpoint-ratio)
    if normal(virtuality-C*(endpoint-shift)) != 0 or variable in shift.free_symbols:
        raise ValueError('Longitudinal virtuality has no unique affine endpoint shift')
    # x and 1-x are nonnegative on their declared valence-fraction interval.
    # This preserves the existing zero-shift expression exactly.
    argument = endpoint if shift == 0 else (getattr(sp,'Abs',None) or sp.SCALAR_FUNCTIONS['Abs'])(ratio)
    return dict(argument=argument, C=C, x0=shift, endpoint=endpoint,
                independent_fraction=variable, dimensionless_combination=ratio)


def bind(kernel, *, graph, coords, entry, denominators, profile, pair_states):
    """Shared by the optimized-current and general Fourier execution paths."""
    jet = dict(kernel['jet_decision'])
    rule = profile.get('threshold_argument_rules',{}).get('two_meson_lcda')
    if not jet['included'] or not pair_states:
        return kernel
    if rule is None or rule.get('prescription') != 'two_meson_affine_virtuality':
        raise ValueError('Missing two-meson LCDA shifted-threshold prescription')
    if jet['topology'] not in rule['topologies']:
        raise ValueError('No two-meson threshold-argument rule for '+jet['topology'])
    try:
        line = saved_quark_virtuality(entry,denominators,graph,jet['route'],coords,kernel)
        endpoint = coords.read(jet['argument_text'])
        fractions = [lim[0] for lim in coords.fraction_limits]
        binding = affine_argument(line['virtuality'],endpoint,fractions)
    except ValueError as error:
        raise ValueError('Two-meson threshold at graph '+graph['id']+', quark cut '+
                         str(jet['route'].get('edge_id'))+': '+str(error)) from error
    binding.update(line, prescription=rule['prescription'], source=rule['source'],
        two_meson_lcda_states=dict(pair_states),
        topology=jet['topology'], domain='0 <= xi <= 1; enforced by the existing numerical threshold function; never clipped',
        denominator_unchanged=True, lcda_unchanged=True, hard_kernel_i0_unchanged=True,
        rule='V=C*(x-x0); xi=Abs(V/C); zero shift retains the original nonnegative LCDA endpoint')
    kernel['threshold_x'] = binding['argument']
    jet['argument_binding'] = binding
    jet['reference'] = jet.get('reference','')+'; '+rule['source']
    kernel['jet_decision'] = jet
    kernel['threshold_route'] = dict(kernel.get('threshold_route',{}),
        propagator_id=line['edge_id'], denominator_index=line['denominator_index'],
        argument_prescription=rule['prescription'])
    return kernel
