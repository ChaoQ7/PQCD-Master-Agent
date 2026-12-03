"""Geometry and angular convention for the charged-pion P-wave form factors."""
import json
import re

import sympy as sp


ANGLE_POINT = 0
PION_ANGLE_ALPHA = '-m_pi**2/omega**2'


def reduced_pair(plan):
    return plan['task'].get('matrix_element',{}).get('kinematic_variables',{}).get('p_wave_reduced_angle') == 'zeta'


def fix_projector_angle(terms):
    """Use the same sqrt branch as the daughter momenta in the projection basis."""
    bindings = {'zeta': str(ANGLE_POINT), 'alpha': PION_ANGLE_ALPHA}
    return [re.sub(r'\b(?:zeta|alpha)\b', lambda match: '('+bindings[match[0]]+')', term)
            for term in terms]


def charged_pion_mass():
    """Read the daughter mass from the single-pion LCDA's registered mass role."""
    from .common import LCDA_LIBRARY
    from .physical_parameters import mass_values

    models = json.loads((LCDA_LIBRARY/'NLCDA_PM.cq').read_text(encoding='utf-8'))
    pion = mass_values({'numerical_models': [row for row in models if row['name']=='pi']}).get('pi')
    if pion is None or pion['status'] != 'verified':
        raise ValueError('The charged-pion LCDA must provide its registered mass in GeV')
    return pion


def derive_kinematics(plan, state, library, initial, contract, automatic_chart):
    from .calculation_reduction import _final_chart, _text
    from .convolution_coordinates import scalar
    from .planning_kinematics import _dot, _real_number, _substitute, _vectors, numeric_symbols

    kin = plan['kinematics']
    sid = state['state']
    params = plan['output'].setdefault('numeric_parameters',{})
    symbols = params.setdefault('symbols',{})
    if 'zeta' in symbols:
        raise ValueError('The reduced P-wave calculation supplies its own algebraic zeta point; omit zeta from the plan')
    if 'omega' not in symbols:
        raise ValueError('The selected dipion invariant mass omega is required')
    constraints = kin.setdefault('constraints',{})
    q2 = constraints.get('q2',params.get('q2_GeV2',params.get('q2',symbols.get('q2'))))
    if q2 is None:
        points = contract.get('q2_points_GeV2',[])
        if len(points)!=1:
            raise ValueError('Select a q² point for the P-wave form factors')
        q2 = points[0]
    bindings = numeric_symbols(plan,library)[0]
    q2 = _substitute(scalar(q2),bindings) if automatic_chart else scalar(q2)
    if automatic_chart:
        mass = scalar(initial['mass_expression'])
        m = _real_number(_substitute(mass,bindings))
        w = _real_number(_substitute(sp.Symbol('omega'),bindings))
        transfer = _real_number(q2)
        if m is None or w is None or transfer is None or not (0 < w < m and 0 <= transfer < (m-w)**2):
            raise ValueError('Automatic P-wave kinematics require 0 ≤ q² < (M−omega)² and 0 < omega < M')
        # Keep recoil symbolic until numerical evaluation. The shifted jet
        # prescription uses the affine virtuality before taking u -> 1.
        energy = (m*m+w*w-transfer)/(2*m)
        u = sp.Symbol('u')
        recoil = 1 if transfer == 0 else (energy+(energy**2-w*w)**0.5)/m
        if 'u' in symbols:
            raise ValueError('P-wave recoil u is derived from q², omega and the parent mass')
        symbols['u'] = recoil
        bindings[u] = scalar(recoil)
        total = sp.Matrix([sp.Symbol('omega')**2/(sp.sqrt(2)*mass*u),mass*u/sp.sqrt(2),0,0])
        record = next(r for r in library['projectors'] if r['name']==state['lcda'])
        _final_chart(state,record,total,2,longitudinal_axis=1)
    total = _vectors(plan)[0][state['momentum']]
    plus,minus,x,y = total
    omega = sp.Symbol('omega')
    invariant_error = _substitute(sp.simplify(_dot(total,total)-omega**2),bindings)
    ray = _substitute(plus-minus,bindings)
    if x!=0 or y!=0 or invariant_error!=0 or ray.is_real is not True or ray==0:
        raise ValueError('Reduced P-wave geometry requires on-shell dipion recoil along a nonzero light-cone axis')
    constraints.setdefault('mass_squared',{}).setdefault(sid,'omega**2')
    constraints.setdefault('q2',_text(q2))

    if 'm_pi' in symbols:
        pion = {'value': symbols['m_pi'], 'source': 'plan.output.numeric_parameters.symbols.m_pi'}
    else:
        pion = charged_pion_mass()
        symbols['m_pi'] = pion['value']
    mpi = scalar(pion['value'])
    if not 0 < 2*mpi < scalar(symbols['omega']):
        raise ValueError('The reduced P-wave geometry requires a positive pion mass below omega/2')
    zeta = ANGLE_POINT
    d = zeta*(1-zeta)+scalar(PION_ANGLE_ALPHA)
    longitudinal = [plus*zeta,minus*(1-zeta)] if ray>0 else [plus*(1-zeta),minus*zeta]
    vectors = {'p1':[*longitudinal,-omega*sp.sqrt(d),0],
               'eps_t':[0,0,0,1], 'nminus':[0,1,0,0] if ray>0 else [1,0,0,0]}
    aliases = state.setdefault('lcda_symbols',{})
    occupied = set(_vectors(plan)[0])
    for role,components in vectors.items():
        name = aliases.setdefault(role,role+'_'+sid)
        if name in occupied:
            raise ValueError('Generated dipion vector collides with momentum '+name)
        occupied.add(name)
        kin['vectors'].append({'id':name,'components':[_text(v) for v in components]})
    return {'algebraic_zeta':ANGLE_POINT,'daughter_mass_GeV':pion['value'],'daughter_mass_source':pion['source'],
            'angle_convention':'2*zeta-1 = sqrt(1-4*m_pi**2/omega**2)*cos(theta)',
            'normalization':'reduced P-wave coefficient; normalized angular measure integrates a constant to itself'}
