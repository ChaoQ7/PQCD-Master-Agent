"""Resolve the selected Hamiltonian's numerical constants, CKM and Wilson inputs."""
from copy import deepcopy
import json
from pathlib import Path
import re

from interaction_library import bind_coefficient_flavor, resolve


ROOT = Path(__file__).resolve().parents[1]
LIBRARY = ROOT/'library/hamiltonian'
REGISTRY = LIBRARY/'weak_parameters.json'
WILSON = ROOT/'tools/numeric_evaluate/wilson'
SOURCES = (Path(__file__),REGISTRY,LIBRARY/'Hamiltonian.txt',LIBRARY/'Hamiltonian_hc.txt',
           ROOT/'interaction_library.py',WILSON/'profile.json',WILSON/'running.hpp')
CKM_NAME = re.compile(r'\bV[uct][dsbq]\b')
WILSON_NAME = re.compile(r'\b(?:C[0-9]+[A-Za-z]*|[XY](?=\())\b')


def bind(plan, selection):
    """Freeze library inputs without changing symbolic operator coefficients."""
    choices = selection['weak_parameter_profiles']
    registry = json.loads(REGISTRY.read_text(encoding='utf-8'))
    if registry['schema'] != 'pqcd.weak-parameters.v1':
        raise ValueError('Unsupported Hamiltonian parameter registry')
    ckm_profile = registry['ckm_profiles'][choices['ckm']]
    resolved = resolve(plan['interaction'],plan['kinematics']['states'])
    ckm_names, wilson_names, prefactor_names = set(), set(), set()
    for term in resolved['terms']:
        operator = term['record']
        prefactor_names.update(re.findall(r'\b[A-Za-z][A-Za-z0-9_]*\b',operator['factor']))
        ckm_names.update(CKM_NAME.findall(bind_coefficient_flavor(operator['ckm'],term['bindings'])))
        wilson_names.update(WILSON_NAME.findall(operator['wilson']))
    unknown = ckm_names-ckm_profile['symbols'].keys()
    if unknown:
        raise ValueError('Hamiltonian library CKM profile lacks '+', '.join(sorted(unknown)))
    parameters = plan['output'].setdefault('numeric_parameters',{})
    symbols = parameters.setdefault('symbols',{})
    constant_sources = {}
    for name in choices['constants']:
        if name not in prefactor_names:
            continue
        source = f'{REGISTRY.relative_to(ROOT)}:constants.{name}'
        if name in symbols:
            source = f'plan.output.numeric_parameters.symbols.{name}'
        else:
            symbols[name] = registry['constants'][name]['value']
        constant_sources[name] = source
    # Redundant entries in earlier public plans remain readable when they agree.
    for name, value in list(symbols.items()):
        if CKM_NAME.fullmatch(name) and value != ckm_profile['symbols'].get(name):
            raise ValueError('CKM input '+name+' conflicts with the selected Hamiltonian library profile')
    for name in sorted(ckm_names):
        symbols[name] = deepcopy(ckm_profile['symbols'][name])
    scheme = choices.get('wilson_four_quark')
    running = []
    if scheme:
        profile = registry['wilson_profiles'][scheme]
        running = sorted(wilson_names.intersection(profile['coefficients']))
        if running:
            runtime = json.loads((ROOT/profile['runtime_profile']).read_text(encoding='utf-8'))
            if runtime['scheme'] != scheme or parameters.get('wilson',{}).get('scheme',scheme) != scheme:
                raise ValueError('Wilson scheme conflicts with the selected Hamiltonian library profile')
            fixed = set(running).intersection(symbols)
            if fixed:
                raise ValueError('Hamiltonian library runs '+', '.join(sorted(fixed))+' at the graph hard scale; omit fixed YAML values')
            parameters['wilson'] = {'scheme':scheme}
    missing = sorted(wilson_names.difference(running,symbols))
    return {'hamiltonian':selection['hamiltonian'], 'ckm_profile':choices['ckm'],
            'constant_sources':constant_sources,
            'ckm_source':ckm_profile['source'], 'ckm_symbols':sorted(ckm_names),
            'wilson_scheme':scheme if running else None,'running_coefficients':running,
            'missing_wilson':missing}
