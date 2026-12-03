"""Deterministic standalone strategy tool: definitions, extraction, pQCD policy.

Only physical inputs and a named form-factor selection come from plan.yaml.
No hard kernel or form-factor prediction is supplied by this module.  The
existing topology reducer makes its graph-dependent decision in X-amplitude.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
from itertools import permutations
from pathlib import Path

import sympy as sp

from .form_factor_definition_check import _is_pseudoscalar, _physical_mass
from .planning_kinematics import _names, _vectors, numeric_symbols
from .planning_validation import selected_library


VERSION = 'pqcd.strategy-reduction.v1'
PP_NAMES = ('Fplus', 'F0', 'FT')
PAIR_NAMES = ('F_perp', 'F_parallel', 'F_0', 'F_t', 'F_perp_T', 'F_parallel_T', 'F_0_T',
              'F_0_prime', 'F_t_prime', 'F_0_T_prime')
TRANSVERSE_PAIR_FACTORS = frozenset(('F_perp','F_parallel','F_perp_T','F_parallel_T'))
FAMILIES = {'pseudoscalar_to_pseudoscalar': PP_NAMES, 'p_wave_two_meson': PAIR_NAMES}
PURE_CURRENTS = {'vector_current','axial_current','tensor_current','pseudotensor_current',
                 'scalar_current','pseudoscalar_current'}
REDUCTION = {'enabled': True, 'exchange_topologies': True}
ROOT = Path(__file__).resolve().parents[1]


def catalog():
    return dict(tool='strategy_reduction', version=VERSION, owner='program',
                form_factor_definitions={k:list(v) for k,v in FAMILIES.items()},
                pqcd_reduction=deepcopy(REDUCTION),
                instruction='Keep the original plan format. Actual states and inserted currents/Hamiltonian '
                            'determine form factors versus amplitude. The program generates strategy; '
                            'existing pQCD graph checks decide applicability.')


def source_hashes():
    paths = ['tools/strategy_reduction.py', 'tools/physical_projection.py',
             'tools/pqcd_reduction.py', 'tools/pqcd_exchange.py']
    return {p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths}


def identify(plan, library, contract=None):
    """Classify by the original states and actual insertion, without new fields."""
    interaction=plan['interaction'];currents=set(interaction['names'])
    if interaction['kind']!='operator' or not currents & PURE_CURRENTS:return None
    if not currents<=PURE_CURRENTS:raise ValueError('Cannot mix a pure current and weak operators in one built-in form-factor strategy')
    states=plan['kinematics']['states'];names=_names(plan)
    first=[s for s in states if s['state']=='initial'];last=[s for s in states if s['state']!='initial']
    records={r['name']:r for r in library.get('projectors',library.get('selected_projectors',[]))}
    if len(first)!=1 or len(last)!=1 or not _is_pseudoscalar(records.get(names[first[0]['state']],{})):
        raise ValueError('No built-in form-factor definition for these actual initial/final projectors and currents')
    final=records.get(names[last[0]['state']],{})
    if _is_pseudoscalar(final):
        family='pseudoscalar_to_pseudoscalar'
        by_current={'vector_current':['Fplus','F0'],'tensor_current':['FT']}
    elif final.get('type')=='P-wave two-meson':
        family='p_wave_two_meson'
        by_current={'vector_current':['F_perp'],'axial_current':['F_parallel','F_0','F_t'],
                    'tensor_current':['F_perp_T'],'pseudotensor_current':['F_parallel_T','F_0_T']}
        bindings=numeric_symbols(plan,library)[0];vectors,_=_vectors(plan)
        transfer=vectors[first[0]['momentum']]-vectors[last[0]['momentum']]
        from .planning_kinematics import _dot as lc_dot
        if sp.simplify(lc_dot(transfer,transfer).subs(bindings))==0:
            by_current['axial_current']=['F_parallel','F_0_prime','F_t_prime']
            by_current['pseudotensor_current']=['F_parallel_T','F_0_T_prime']
    else:raise ValueError('No built-in form-factor definition for the selected projector class')
    if currents-set(by_current):raise ValueError('No built-in form-factor extraction for these currents: '+repr(sorted(currents-set(by_current))))
    available=[name for current in interaction['names'] for name in by_current[current]]
    # Existing, explicitly named targets select a subset. With no named subset,
    # the selected currents determine their complete form-factor set.
    explicit=(contract or {}).get('observables')
    if explicit:
        from .task_contract import normalize_observable
        normalized={normalize_observable(n):n for n in available}
        # Accept finite names even away from Q=0 when explicitly requested.
        if family=='p_wave_two_meson':
            for current,extra in [('axial_current',['F_0_prime','F_t_prime']),('pseudotensor_current',['F_0_T_prime'])]:
                if current in currents:normalized.update({n:n for n in extra})
        if any(normalize_observable(n) not in normalized for n in explicit):
            raise ValueError('Requested form factors do not match the selected states/currents: '+repr(explicit))
        requested=[normalized[normalize_observable(n)] for n in explicit]
    else:
        requested=available
    if len(set(requested))!=len(requested):raise ValueError('Duplicate form-factor targets')
    return dict(definition=family,names=requested)


def _method(interaction, method):
    return dict(interaction=interaction,method=method,
                steps=['Solve the complete saved component equations; apply the fixed physical observable map.'],
                checks=['Require independent basis columns and zero residual in every reconstructed component.',
                        'Apply the same exact map to every graph and LCDA component.'])


def _entry(interaction,current,definition,basis,coefficients,observables,conventions,source):
    return dict(interaction=interaction,current=current,matrix_element=definition,
                decomposition_type='covariant',decomposition='J = '+ ' + '.join(
                    c+'*('+b+')' for c,b in zip(coefficients,basis)),
                basis=basis,coefficients=coefficients,observables=observables,
                conventions=conventions,source=source)


def _currents(plan,required):
    interaction=plan['interaction']
    if interaction['kind']!='operator' or set(interaction['names'])!=set(required):
        raise ValueError('plan.interaction: selected form factors require exactly '+repr(sorted(required)))
    element=plan['task']['matrix_element']
    if element['coefficient_policy']!='unit' or str(element['insertion_factor'])!='1':
        raise ValueError('Built-in pure-current form factors require coefficient_policy: unit and insertion_factor: 1')


def _pp(plan,request,library,contract):
    states=plan['kinematics']['states'];names=_names(plan)
    initial=[s for s in states if s['state']=='initial'];final=[s for s in states if s['state']!='initial']
    records={r['name']:r for r in library.get('projectors',library.get('selected_projectors',[]))}
    if len(initial)!=1 or len(final)!=1 or not all(
            _is_pseudoscalar(records.get(names[s['state']],{})) for s in initial+final):
        raise ValueError('pseudoscalar_to_pseudoscalar requires the actual initial and final pseudoscalar projectors')
    p,pp=initial[0]['momentum'],final[0]['momentum'];wanted=set(request['names'])
    required=({'vector_current'} if wanted & {'Fplus','F0'} else set()) | ({'tensor_current'} if 'FT' in wanted else set())
    _currents(plan,required)
    definition=plan['task']['matrix_element']['definition'];entries=[];methods=[]
    q=p+'-'+pp;Q='SP('+q+','+q+')';delta='SP('+p+','+p+')-SP('+pp+','+pp+')'
    if 'vector_current' in required:
        observables={}
        if 'Fplus' in wanted:observables['Fplus']='(a+b)/2'
        if 'F0' in wanted:observables['F0']='(a+b)/2+('+Q+')*(a-b)/(2*('+delta+'))'
        entries.append(_entry('vector_current','vector',definition,[p,pp],['a','b'],observables,
            'q=p_initial-p_final; Fplus=(a+b)/2; Fminus=(a-b)/2; '
            'F0=Fplus+q^2*Fminus/(p_initial^2-p_final^2). At q^2=0, F0=Fplus.',
            'Built-in P→P definition; references/form-factor-recipes.md'))
        methods.append(_method('vector_current','gram_projection'))
    if 'tensor_current' in required:
        mass,_=_physical_mass(plan,library,final[0]['state'],contract or {})
        basis='I*Wedge('+p+'+'+pp+','+q+')/(Sqrt(SP('+p+','+p+'))+('+str(mass)+'))'
        entries.append(_entry('tensor_current','tensor',definition,[basis],['ft'],{'FT':'ft'},
            'sigma=I*[gamma_mu,gamma_nu]/2; q=p_initial-p_final; full I and physical mass sum '
            'are in the basis, also for massless final-state kinematics. No extra factor two.',
            'Built-in P→P definition; references/form-factor-recipes.md'))
        methods.append(_method('tensor_current','tensor_contraction'))
    return entries,methods


def _dot(a,b):return (a.T*sp.diag(1,-1,-1,-1)*b)[0]


def _epsilon(a,b,c):
    metric=[1,-1,-1,-1]
    return sp.Matrix([sum(sp.LeviCivita(mu,i,j,k)*metric[i]*metric[j]*metric[k]*a[i]*b[j]*c[k]
                         for i,j,k in permutations(range(4),3)) for mu in range(4)])


def _pair_maps(p,q,pbar):
    """Paper (2.12–2.15), with finite (3.7) maps regular at Q=0.

    Inputs and returned basis are Cartesian; epsilon_internal^{0123}=+1.
    The report uses epsilon^{0123}=-1, hence the explicit minus in vperp.
    Full 4/6-component bases avoid a singular q/sqrt(Q) basis at Q=0.
    """
    s=sp.factor(_dot(p,p));Q=sp.factor(_dot(q,q));R=sp.factor(_dot(p,q));S=sp.factor(_dot(q,pbar))
    lam=sp.factor(4*(R**2-s*Q))
    if s==0 or lam==0:raise ValueError('Degenerate pair kinematics: s=0 or lambda_B=0')
    parallel=(pbar-4*R*S*p/lam+4*s*S*q/lam)/sp.sqrt(s)
    perp=-2*sp.I*_epsilon(q,p,pbar)/(sp.sqrt(s)*sp.sqrt(lam))
    norm=sp.factor(_dot(perp,perp))
    if norm==0:raise ValueError('Degenerate pair angle: v_perp^2=0; specify non-collinear daughter momenta')
    a=sp.Matrix(sp.symbols('a0:4'))
    labels=['t01','t02','t03','t12','t13','t23'];tensor=sp.zeros(4)
    for (i,j),name in zip([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],labels):
        tensor[i,j]=sp.Symbol(name);tensor[j,i]=-sp.Symbol(name)
    contracted=tensor*sp.diag(1,-1,-1,-1)*q
    return {
        'vector_current':{'F_perp':sp.I*_dot(perp,a)/norm},
        'axial_current':{'F_parallel':sp.I*_dot(parallel,a)/norm,
            'F_0_prime':2*sp.I*(Q*_dot(p,a)-R*_dot(q,a))/sp.sqrt(lam),
            'F_t_prime':-sp.I*_dot(q,a)},
        'tensor_current':{'F_perp_T':_dot(perp,contracted)/norm},
        'pseudotensor_current':{'F_parallel_T':-_dot(parallel,contracted)/norm,
            'F_0_T_prime':-2*_dot(p,contracted)/sp.sqrt(lam)},
    },Q


def _pair(plan,request,library):
    names=_names(plan);states=plan['kinematics']['states']
    first=[s for s in states if s['state']=='initial'];last=[s for s in states if s['state']!='initial']
    records={r['name']:r for r in library.get('projectors',library.get('selected_projectors',[]))}
    if (len(first)!=1 or len(last)!=1 or not _is_pseudoscalar(records.get(names[first[0]['state']],{}))
            or records.get(names[last[0]['state']],{}).get('type')!='P-wave two-meson'):
        raise ValueError('p_wave_two_meson requires a pseudoscalar initial state and one actual P-wave pair projector')
    aliases=last[0].get('lcda_symbols',{})
    daughters=[aliases.get('p1'),aliases.get('p2')]
    vectors,incomplete=_vectors(plan)
    if incomplete or any(not isinstance(n,str) or n not in vectors for n in daughters):
        raise ValueError('P-wave definition requires explicit daughter vectors bound by final.lcda_symbols.p1/p2')
    def cart(v):return sp.Matrix([(v[0]+v[1])/sp.sqrt(2),v[2],v[3],(v[0]-v[1])/sp.sqrt(2)])
    p=cart(vectors[last[0]['momentum']]);q=cart(vectors[first[0]['momentum']])-p
    p1,p2=[cart(vectors[n]) for n in daughters]
    if any(sp.simplify(v)!=0 for v in p1+p2-p):raise ValueError('Daughter momenta must sum to the actual pair momentum')
    s=sp.factor(_dot(p,p));delta=sp.factor(_dot(p1,p1)-_dot(p2,p2))
    if s==0:raise ValueError('P-wave pair invariant mass must be nonzero')
    maps,Q=_pair_maps(p,q,p1-p2-delta*p/s)
    maps['axial_current']['F_0']=maps['axial_current']['F_0_prime']/sp.sqrt(Q)
    maps['axial_current']['F_t']=maps['axial_current']['F_t_prime']/sp.sqrt(Q)
    maps['pseudotensor_current']['F_0_T']=maps['pseudotensor_current']['F_0_T_prime']*sp.sqrt(Q)
    from .pair_angle import ANGLE_POINT, reduced_pair
    reduced = reduced_pair(plan)
    if reduced:
        c = (2*ANGLE_POINT-1)/sp.sqrt(1-4*sp.Symbol('m_pi')**2/sp.Symbol('omega')**2)
        for current,values in maps.items():
            for name in values.keys()-TRANSVERSE_PAIR_FACTORS:
                values[name] /= c
    wanted=set(request['names']);bindings=numeric_symbols(plan,library)[0]
    if sp.simplify(Q.subs(bindings))==0 and wanted & {'F_0','F_t','F_0_T'}:
        raise ValueError('At q^2=0 request finite F_0_prime, F_t_prime and F_0_T_prime (paper Eq. 3.7)')
    needed={current for current,values in maps.items() if set(values)&wanted};_currents(plan,needed)
    vector_basis=['Vec(1,0,0,0)','Vec(0,1,0,0)','Vec(0,0,1,0)','Vec(0,0,0,1)']
    tensor_basis=['Wedge('+vector_basis[i]+','+vector_basis[j]+')' for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]]
    conventions=('P2_BtoPPll_v3 (2.12)-(2.15),(3.7); q=pB-p1-p2; ordered daughter binding; '
        'metric +---; sigma=i[gamma,gamma]/2; gamma5=i*gamma0*gamma1*gamma2*gamma3; '
        'report epsilon0123=-1, internal +1, vperp_report=-vperp_internal. '
        'Full Cartesian components are reconstructed before the fixed covariant projection. '
        'Q=0 finite maps are algebraically regular. ')
    conventions += ('Reduced P wave: remove cos(theta) from the longitudinal coefficients and use the '
                    'transverse covariants to cancel the transverse angular factor. '
                    'LCDA and covariants use the same algebraic zeta=0 point.' if reduced else
                    'Fixed-angle covariants retain the physical angular factors.')
    entries=[];methods=[]
    for current,values in maps.items():
        observed={name:str(sp.factor(values[name])) for name in request['names'] if name in values}
        if not observed:continue
        tensor=current in {'tensor_current','pseudotensor_current'}
        entries.append(_entry(current,'tensor' if tensor else 'vector',plan['task']['matrix_element']['definition'],
            tensor_basis if tensor else vector_basis,
            ['t01','t02','t03','t12','t13','t23'] if tensor else ['a0','a1','a2','a3'],observed,conventions,
            'P2_BtoPPll_v3.pdf (2.12)-(2.15),(3.7); references/two-meson-seven-form-factors.md'))
        methods.append(_method(current,'component_solve'))
    return entries,methods


def build(plan, *, task_contract=None, library=None):
    """Generate the original strategy format from explicit YAML selection."""
    library=selected_library(plan,library)
    request=identify(plan,library,task_contract)
    strategy=dict(matrix_element_definitions=None,extraction_method=None,pqcd_reduction=deepcopy(REDUCTION))
    if request is not None:
        if request['definition']=='pseudoscalar_to_pseudoscalar':
            entries,methods=_pp(plan,request,library,task_contract)
        else:entries,methods=_pair(plan,request,library)
        strategy.update(matrix_element_definitions=entries,extraction_method=methods)
    return dict(status='ok',tool='strategy_reduction',version=VERSION,strategy=strategy,
                form_factors=deepcopy(request),owner='program',sources=source_hashes(),
                pqcd_decision='Enabled. Existing X-amplitude reducer checks actual operators and CXZ graph connections.')
