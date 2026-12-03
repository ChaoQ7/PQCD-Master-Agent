"""Generate explicit charge-state records from a frozen, documented source.

This is a library maintenance command, never a runtime sign resolver.
"""
from copy import deepcopy
import hashlib
import json
from pathlib import Path

TARGETS = {
    'minus': ('s', 'u', 1, 'plus'),
    'plus': ('u', 's', -1, 'minus'),
    'zero': ('d', 's', -1, 'bar_zero'),
    'bar_zero': ('s', 'd', 1, 'zero'),
}


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def negate(item):
    item['value'] = -item['value']
    if 'error_plus' in item or 'error_minus' in item:
        if not {'error_plus', 'error_minus'} <= item.keys():
            raise ValueError('Both asymmetric error widths must be specified')
        item['error_plus'], item['error_minus'] = item['error_minus'], item['error_plus']
    if 'interval' in item:
        lo, hi = item['interval']
        item['interval'] = [-hi, -lo]


def specialize(value, quark, antiquark):
    if isinstance(value, dict):
        return {k: specialize(v, quark, antiquark) for k, v in value.items()}
    if isinstance(value, list):
        return [specialize(v, quark, antiquark) for v in value]
    if isinstance(value, str):
        # q1/q2 are flavor labels only; scalar formula symbols are untouched.
        return value.replace('q2', quark).replace('q1', antiquark)
    return value


def generate(profile):
    if profile.get('status') != 'user_confirmed_sign_alignment':
        raise ValueError('Unverified source convention')
    raw = profile['model']
    if 'charge_state_generation' in raw:
        raise ValueError('Cannot generate from an already effective model')
    if raw['auxiliary']['t'].replace(' ', '') != '2*x-1':
        raise ValueError('Source expansion variable must be aligned first')
    orders = profile['source_moment_orders']
    if not set(orders) <= raw['parameters'].keys():
        raise ValueError('Unknown source moment')
    results = []
    for charge, (q, aq, sector, partner) in TARGETS.items():
        base = raw['name']
        prefix, suffix = ('Kstar', '_' + base.rsplit('_', 1)[1]) if base.startswith('Kstar_') else ('K', '')
        name = prefix + '_' + charge + suffix
        physical = dict(quark=q, antiquark=aq, constituents=[q, 'anti_' + aq],
                        coordinate='quark_fraction', expansion_variable='2*x-1',
                        isospin_approximation=charge in ('zero', 'bar_zero'))
        model = specialize(deepcopy(raw), q, aq)
        projector = specialize(deepcopy(profile['projector']), q, aq)
        model['name'] = projector['name'] = name
        factors = {}
        for param, order in orders.items():
            factor = profile['source_alignment_factors'].get(param, 1)
            factors[param] = factor
            if factor == -1:
                negate(model['parameters'][param])
        model['numerical_conversion'] = dict(enabled=True, processor='source_moments_v1',
            reference=dict(quark='s', antiquark='u'),
            target=dict(quark=q, antiquark=aq), moment_orders=orders,
            parameter_convention='raw_source_reference', evidence=profile['sign_evidence'])
        provenance = dict(source_profile=profile['id'], original_record_sha256=digest(raw),
                          source_profile_sha256=digest(profile), applied_factors=factors,
                          status='raw_source_charge_state', runtime_flavor_conversion=True,
                          override_convention='effective_parameters_only',
                          evidence=profile['sign_evidence'])
        model['physical_state'] = physical
        model['argument_convention']['projector_record'] = name
        model['argument_convention']['notes'] = [
            'x is the physical quark fraction. Use the existing binding for the whole DA at x or 1-x once.',
            'Stored moments use the common source convention; stage-five select converts a fresh copy.',
            'Projector field order and phases remain separate from source-moment signs.']
        model['argument_convention']['model_orientation'] = {
            'fraction': 'x belongs to ' + q + '; 1-x belongs to anti_' + aq,
            'source': profile['id'],
            'odd_moment': 'Stored source moments; numerical_conversion selects the target sign only in stage five.',
            'caveat': profile['sign_evidence']}
        model['notes'] = ['Generated charge-state model; original formulas and magnitudes retained. Sign evidence: ' + profile['sign_evidence']]
        projector['field_convention']['physical_state'] = physical
        projector['field_convention']['notes'] = [
            'Explicit physical state: mismatched constituent flavors are rejected, including the C partner.',
            'x always belongs to the quark; the partner has its own record.']
        projector['charge_conjugation']['explicit_partner_record'] = prefix + '_' + partner + suffix
        projector['charge_conjugation']['notes'].append(
            'For this explicit charge-state record, choose the partner record rather than C-binding this state to another physical flavor.')
        results.append((projector, model))
    return results


def rebuild(library):
    library = Path(library)
    profiles = json.loads((library / 'sources/KAON_COMMON_SOURCE.cq').read_text())
    generated = [pair for profile in profiles for pair in generate(profile)]
    names = {p['name'] for p, _ in generated}
    for filename, new in [('LCDA.cq', [p for p, _ in generated]),
                          ('NLCDA_PM.cq', [m for _, m in generated if m['name'].startswith('K_')]),
                          ('NLCDA_VM.cq', [m for _, m in generated if m['name'].startswith('Kstar_')])]:
        path = library / filename
        records = [r for r in json.loads(path.read_text()) if r['name'] not in names]
        path.write_text(json.dumps(records + new, ensure_ascii=False, indent=2) + '\n')
    return sorted(names)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path)
    print(json.dumps(rebuild(parser.parse_args().library), ensure_ascii=False))
