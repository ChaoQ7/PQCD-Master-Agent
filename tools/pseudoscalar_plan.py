"""Optional mathematical template filler for two pseudoscalar current matrix elements.

No channel names, reference hard kernels, example files, or numerical form-factor
formulas are used. The ordinary structured plan path remains authoritative for
all other representations. The output is a candidate plan, never approval to run.
"""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
import math
import re

from .physical_parameters import mass_values
from .planning_kinematics import solve_two_body_kinematics
from .task_contract import normalize_process, normalize_observable
from .calculation_reduction import MESON_CHART, initial_parton_chart


HARD_OPTIONS = {'numerator_transverse_zero','denominator_transverse_retained',
                'numerator_initial_fraction_zero','heavy_mass_equal_hadron',
                'massless_quark_flavors'}
HEAVY = {'b','c'}


def _unsupported(reason):
    return dict(status='unsupported',applicable=False,reason=reason,
        next='Use the generic structured plan interface; strategy_reduction supplies the built-in definitions. This mathematical template does not limit the calculation engine.')


def _records(library,key,alternate):
    records=library.get(key,library.get(alternate,[]))
    if not isinstance(records,list):raise ValueError('library.'+key+' must contain actual selected records')
    return records


def _projector(name,records):
    found=[r for r in records if r.get('name')==name]
    if len(found)!=1:raise ValueError('Select exactly one actual projector record for '+str(name))
    return found[0]


def _pseudoscalar(record,role):
    fields=(record.get('field_convention') or {}).get('fields') or []
    if len(fields)!=2 or record.get('state')!=role:return False
    kind=str(record.get('type','')).lower()
    if 'meson' not in kind or 'two-meson' in kind or any(word in kind for word in ['vector','tensor','baryon']):return False
    terms=[term for key,value in record.items() if key.startswith('twist-')
           for term in (value if isinstance(value,list) else [value])]
    # The current library describes parity through the projector, not a
    # universal spin/parity metadata key. Require every retained structure to
    # contain gamma5 and reject external polarization/free-index projectors.
    return bool(terms) and all(isinstance(term,str) and re.search(r'\b(?:GA\(5\)|Gamma5(?:\(\))?)',term)
        and not re.search(r'\b(?:eps|epsilon|eps_l|eps_t|mu|nu)\b',term) for term in terms)


def _mass(name,source,contract,sid,*,physical=False):
    override=(contract.get('mass_overrides') or {}).get(sid)
    if override is not None:value=override
    elif not physical and sid in (contract.get('massless_states') or []):value=0
    else:
        info=source.get(name,{})
        if info.get('status')!='verified':raise ValueError('No verified external mass source for '+name+'; obtain a user-confirmed mass instead of inventing it')
        value=info['value']
    if type(value) not in (int,float) or not math.isfinite(value) or value<0:raise ValueError('Invalid confirmed mass for '+sid)
    return float(value)


def _twists(selected,first,second,contract):
    if selected is None:selected=contract.get('twists')
    if not isinstance(selected,list) or not selected:raise ValueError('Retained twists must be explicitly supplied from the confirmed task')
    normalize=lambda item:'twist-'+str(item) if type(item) is int else str(item)
    labels=[normalize(x) for x in selected]
    if len(labels)!=len(set(labels)) or any(not re.fullmatch(r'twist-(?:[1-9][0-9]*|unclassified)',x) for x in labels):
        raise ValueError('Invalid retained twist selection')
    frozen=contract.get('twists')
    if frozen is not None and set(labels)!={normalize(x) for x in frozen}:raise ValueError('Retained twists differ from the host-frozen selection')
    for record in (first,second):
        if not set(labels)&set(record):raise ValueError('Requested twists retain no projector term for '+record['name'])
    if set(labels)-set(first)-set(second):raise ValueError('Requested twists do not exist in the actual selected projectors')
    return labels


def _hard_rules(requested,contract,initial_parts,final_parts,raw_rules):
    frozen=contract.get('hard_approximations') or {}
    if not isinstance(frozen,dict) or set(frozen)-HARD_OPTIONS:raise ValueError('Unknown host hard-approximation choices')
    active=deepcopy(frozen) if requested is None else deepcopy(requested)
    if not isinstance(active,dict) or set(active)-HARD_OPTIONS:raise ValueError('Unknown hard-approximation options')
    for key,value in active.items():
        if key=='massless_quark_flavors':
            if not isinstance(value,list) or any(f not in {'u','d','s','c','b'} for f in value):raise ValueError('massless_quark_flavors must contain explicit actual quark flavors')
            if not set(value)<=set(frozen.get(key,[])):raise ValueError('Massless hard-quark approximation was not confirmed by the user')
        elif type(value) is not bool:raise ValueError(key+' must be boolean')
        elif value and frozen.get(key) is not True:raise ValueError('Hard approximation '+key+' was not confirmed by the user')
    if raw_rules:
        # Free-form rewrites would reintroduce arbitrary plan generation and
        # could silently apply a physical choice the host never froze.
        raise ValueError('Use the explicit hard_approximations options; arbitrary approximation strings are not accepted by this optional template')
    rules=[]
    fraction, kx, ky = MESON_CHART
    if active.get('numerator_transverse_zero'):
        rules.append(f'numerator: {kx}=0,{ky}=0,kPx=0,kPy=0')
    if active.get('numerator_initial_fraction_zero'):
        rules.append(f'numerator: {fraction}=0')
    heavy=[p.removeprefix('anti_') for p in initial_parts if p.removeprefix('anti_') in HEAVY]
    if active.get('heavy_mass_equal_hadron'):
        if len(heavy)!=1:raise ValueError('Heavy-quark mass replacement requires one actual heavy initial parton')
        rules.extend([f'numerator: m_{heavy[0]}=M',f'denominator: m_{heavy[0]}=M'])
    actual={p.removeprefix('anti_') for p in initial_parts+final_parts}
    for flavor in active.get('massless_quark_flavors',[]):
        if flavor not in actual:raise ValueError('Massless hard flavor is absent from the actual task: '+flavor)
        rules.extend([f'numerator: m_{flavor}=0',f'denominator: m_{flavor}=0'])
    # Retaining transverse momenta in denominators is the exact construction;
    # the flag records an explicit choice and adds no destructive replacement.
    return rules,active


def variables():
    fraction, kx, ky = MESON_CHART
    return {'initial_mass':'M','physical_final_mass':'mP','kinematic_final_mass':'mPkin',
        'initial_fraction':fraction,'final_fraction':'xP','initial_transverse':[kx,ky],
        'final_transverse':['kPx','kPy'],'initial_momentum':'p','final_momentum':'p_prime',
        'transfer':'q','transfer_squared':'q2','initial_parton_momenta':['k_initial_heavy','k_initial_s1'],
        'final_parton_momenta':['kP1','kP2'],'final_longitudinal':'exact expressions in M, mPkin and q2'}


def build_plan(initial_model,final_model,task_contract,library,direction='minus',twists=None,
               approximations=None,integration=None,symbols=None,hard_approximations=None):
    """Construct a candidate generic P→P plan from host-frozen physical inputs.

    ``library`` must be the actual selected projector/model inventory.
    ``task_contract`` supplies process/one q² point, any explicitly named subset,
    and any authorized
    massless-state or hard approximations. Unsupported representation returns
    ``status=unsupported`` so the caller can retain the ordinary structured path.
    The caller must send the result through the sole shared validation/review
    entry before execution; this helper does not run or approve a calculation.
    """
    if not isinstance(task_contract,dict):raise ValueError('A host-frozen task_contract is required')
    contract=deepcopy(task_contract)
    process=normalize_process(contract.get('process'))
    if process is None:raise ValueError('Confirm the actual physical process before constructing a plan')
    if len(process['finals'])!=1:return _unsupported('This optional template requires exactly one actual final hadron')
    initial,final=process['initial'],process['finals'][0];sid=final['id']
    if 'constituents' not in initial or 'constituents' not in final:return _unsupported('Explicit flavor sums use the generic structured plan path')
    ip,fp=initial['constituents'],final['constituents']
    if len(ip)!=2 or len(fp)!=2:return _unsupported('This optional template requires two valence partons in each state')
    records=_records(library,'projectors','selected_projectors')
    first,second=_projector(initial_model,records),_projector(final_model,records)
    if not _pseudoscalar(first,'initial') or not _pseudoscalar(second,'final'):
        return _unsupported('The actual selected two-field projectors do not establish initial/final pseudoscalar structures')
    from .strategy_reduction import PP_NAMES
    targets=[normalize_observable(name) for name in contract.get('observables') or PP_NAMES]
    if not targets or set(targets)-{'Fplus','F0','FT'}:return _unsupported('Requested observables need another generic matrix-element definition')
    if len(targets)!=len(set(targets)):raise ValueError('Duplicate requested form factors')
    points=contract.get('q2_points_GeV2')
    if not isinstance(points,list) or len(points)!=1 or type(points[0]) not in (int,float) or not math.isfinite(points[0]):
        raise ValueError('Construct one numerical point per plan; a scan requires separate frozen tasks')
    q2=float(points[0])
    trusted={'projectors':records,'numerical_models':_records(library,'numerical_models','selected_numerical_models')}
    masses=mass_values(trusted)
    M=_mass(initial_model,masses,contract,'initial',physical=True)
    mP=_mass(final_model,masses,contract,sid,physical=True)
    mPkin=_mass(final_model,masses,contract,sid)
    if 'initial' in (contract.get('massless_states') or []):raise ValueError('This mathematical template needs a massive initial hadron')
    selected_twists=_twists(twists,first,second,contract)
    rules,hard=_hard_rules(hard_approximations,contract,ip,fp,approximations)
    solution=solve_two_body_kinematics(M,mPkin,q2,direction=direction)
    # Momentum components remain exact scalar expressions. Only independent
    # mass/q² parameters receive numbers at the numerical input boundary.
    scalars={'M':M,'mP':mP,'mPkin':mPkin,'q2':q2}
    user_symbols=deepcopy(symbols or {})
    if not isinstance(user_symbols,dict):raise ValueError('symbols must be a mapping')
    if set(user_symbols)&set(scalars):raise ValueError('Do not override constructed kinematic symbols: '+', '.join(sorted(set(user_symbols)&set(scalars))))
    scalars.update(user_symbols)
    # Resolve spectator identity from actual flavor continuity, never from a
    # channel label. The current binder remains responsible for fermion flow.
    shared=Counter(ip)&Counter(fp)
    if sum(shared.values())!=1:raise ValueError('The confirmed constituents do not define a unique unchanged spectator for a bilinear two-valence current')
    heavy_indices=[i for i,p in enumerate(ip) if p.removeprefix('anti_') in HEAVY]
    dependent = heavy_indices[0] if len(heavy_indices) == 1 else 1
    initial_parts, initial_chart = initial_parton_chart(
        [ip[1-dependent], ip[dependent]], 'M', 0 if direction=='minus' else 1)
    final_independent=next(i for i,flavor in enumerate(fp) if shared[flavor])
    final_parts=[]
    for i,flavor in enumerate(fp):
        factor='xP' if i==final_independent else '(1-xP)'
        longitudinal=[0 if component==0 else factor+'*('+component+')'
                      for component in solution['final_components'][:2]]
        final_parts.append(dict(constituent=flavor,momentum='kP'+str(i+1),components=[
            *longitudinal,'kPx' if i==final_independent else '-kPx','kPy' if i==final_independent else '-kPy']))
    currents=[]
    if {'Fplus','F0'}&set(targets):currents.append('vector_current')
    if 'FT' in targets:currents.append('tensor_current')
    from .feynman_rules import get_rules
    rules_library=library.get('feynman_rules') or get_rules()
    if any(name not in (rules_library.get('rules') or {}) for name in currents):
        return _unsupported('The actual rule library does not provide the required pure bilinear current vertices')
    definition='<'+final['name']+'(p_prime)|J_Gamma|'+initial['name']+'(p)>; '
    definition+='J_Gamma is the selected pure vector or tensor bilinear with actual flavor flow; q=p-p_prime; Sigma(mu,nu)=I*[gamma_mu,gamma_nu]/2'
    plan={'task':{'name':'pseudoscalar_current_matrix_elements','description':{'process':{
        'initial':initial_model,'finals':[{'id':sid,'name':final_model}]},
        'observable':', '.join(targets)+' at q^2 = '+str(q2)+' GeV^2'},'task_mode':'standard',
        'matrix_element':{'definition':definition,'coefficient_policy':'unit','insertion_factor':'1',
            'kinematic_variables':{'q2':'q^2 = '+str(q2)+' GeV^2'}}},
        'interaction':{'kind':'operator','names':currents},
        'kinematics':{'coordinates':'light_cone','component_order':['plus','minus','x','y'],
            'vectors':[{'id':'q','expression':'p-p_prime'}],
            'states':[{'state':'initial','momentum':'p','partons':initial_parts,
                'convolution':initial_chart},
                {'state':sid,'momentum':'p_prime','partons':final_parts,
                'convolution':{'independents':[{'independent_parton':'kP'+str(final_independent+1),'fraction':'xP',
                                               'transverse_components':['kPx','kPy']}]}}],
            'constraints':{'mass_squared':{'initial':'M**2',sid:'mPkin**2'},'q2':'q2'}},
        'calculation':{'order':'LO single hard-gluon exchange','gs_power':2,'loops':0,
            'twists':selected_twists,'approximations':rules},
        'output':{'items':['amplitude','coefficients','convolution_formula','numerical_result'],
            'numeric_parameters':{'symbols':scalars,'q2_GeV2':q2,'integration':deepcopy(integration or {})}}}
    mass_role=masses.get(initial_model,{}).get('parameter')
    if mass_role:plan['kinematics']['states'][0]['lcda_symbols']={mass_role:'M'}
    if mPkin!=0 and 'reference_vectors' in second:
        n=[0,1,0,0] if direction=='minus' else [1,0,0,0]
        v=[1,0,0,0] if direction=='minus' else [0,1,0,0]
        plan['kinematics']['vectors'] += [dict(id='n_ref',components=n),dict(id='v_ref',components=v)]
        plan['kinematics']['states'][1]['lcda_symbols']={'n':'n_ref','v':'v_ref'}
    from .strategy_reduction import build as strategy_reduction
    strategy=strategy_reduction(plan,task_contract=contract,library=trusted)['strategy']
    return {'status':'constructed','applicable':True,'plan':plan,'strategy':strategy,'variables':variables(),
        'kinematics_solution':solution,'hard_approximations':hard,
        'selected_models':{'initial':initial_model,sid:final_model},
        'validation':'not_checked; submit through the shared planning validation and review entry before any calculation',
        'scope':'Optional two-pseudoscalar current representation; hard amplitudes, diagrams and numerical integration are still derived by the generic five tools.'}
