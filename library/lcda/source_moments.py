"""Numerical CQ source moments -> fresh target copy; no persistent state."""
from copy import deepcopy


def convert(record):
    out = deepcopy(record)
    rule = out.get('numerical_conversion')
    if not rule or not rule.get('enabled', False):
        return out
    if rule.get('processor') != 'source_moments_v1':
        raise ValueError('Unsupported LCDA numerical processor')
    reference = rule['reference']
    target = rule['target']
    if reference != {'quark': 's', 'antiquark': 'u'}:
        raise ValueError('Unverified source reference')
    sectors = {('s', 'u'): 1, ('s', 'd'): 1,
               ('u', 's'): -1, ('d', 's'): -1}
    pair = (target['quark'], target['antiquark'])
    if pair not in sectors:
        raise ValueError('Unregistered target flavor')
    variable = 'z' if 'z' in out['variables'] else 'x'
    if out['auxiliary']['t'].replace(' ', '') != f'2*{variable}-1':
        raise ValueError('Source variable requires explicit alignment')
    if 'covariance' in out:
        raise ValueError('Covariance conversion is not registered')
    for name, order in rule['moment_orders'].items():
        if type(order) is not int or order < 0:
            raise ValueError('Invalid source moment order')
        if order % 2 and sectors[pair] == -1:
            item = out['parameters'][name]
            item['value'] = -item['value']
            if 'error_plus' in item or 'error_minus' in item:
                item['error_plus'], item['error_minus'] = item['error_minus'], item['error_plus']
            for key in ('interval', 'range', 'bounds'):
                if key in item:
                    lo, hi = item[key]
                    item[key] = [-hi, -lo]
    return out
