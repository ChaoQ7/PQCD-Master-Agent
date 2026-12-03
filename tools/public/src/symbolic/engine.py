"""Select one scalar engine per process; no implicit engine fallback."""
import os
import sys


def validate_backend(name):
    if name not in ('helicity', 'general'):
        raise ValueError('Algebra backend must be helicity or general')
    return name


def select(name):
    if name not in ('native', 'sympy'):
        raise ValueError('Symbol engine must be native or sympy')
    loaded = sys.modules.get('symbolic.engine_api')
    if loaded is not None and getattr(loaded, 'NAME', name) != name:
        raise RuntimeError('Changing scalar engines requires a fresh Python process')
    os.environ['CPQCD_SYMBOL_ENGINE'] = name
    return name


def current():
    return select(os.environ.get('CPQCD_SYMBOL_ENGINE', 'native'))
