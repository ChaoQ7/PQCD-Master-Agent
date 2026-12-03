"""Bind external mass targets to actual library roles or host-frozen choices.

A candidate plan cannot prove its physical mass by repeating the same invented
number in its components and its own constraints.  This module establishes the
target independently, without changing any DA model or redefining form factors.
"""
from __future__ import annotations

from copy import deepcopy
import json
import math
from pathlib import Path


def _check(kind,status,location,detail,**evidence):
    return dict(kind=kind,status=status,location=location,detail=str(detail),**evidence)


def _finite_mass(value,location):
    if type(value) not in (int,float) or not math.isfinite(value) or value<0:
        raise ValueError(location+': external mass must be a finite nonnegative number in GeV')
    return float(value)


def _roles():
    path=Path(__file__).resolve().parents[1]/'resources/planning/parameter_roles.json'
    value=json.loads(path.read_text(encoding='utf-8'))
    if value.get('schema')!='pqcd.parameter-roles.v1' or not isinstance(value.get('models'),dict):
        raise ValueError('Invalid external-mass parameter-role metadata: '+str(path))
    return value['models']


def mass_values(library):
    """Return mass values from the supplied selected numerical model records.

    Unregistered roles, absent parameters, duplicate records, or invalid units
    remain explicitly unverified.  A resonance pole mass or a quark mass is
    never selected by guessing its name. No plan symbol overrides this source.
    """
    if not isinstance(library,dict):raise ValueError('library must contain trusted selected model records')
    models=library.get('numerical_models',library.get('selected_numerical_models',[])) or []
    roles=_roles();result={}
    for model in models:
        name=model.get('name')
        if not isinstance(name,str):continue
        source={'status':'unverified','value':None,'parameter':None,
                'source':'library:'+name,'detail':''}
        if name in result:
            result[name]={**source,'detail':'Multiple selected numerical model records have the same name'}
            continue
        role=roles.get(name)
        if role is None:
            source['detail']='No external-mass parameter role is registered for this selected model; provide a user-confirmed mass or source'
            result[name]=source;continue
        parameter=role.get('mass_parameter')
        source.update(parameter=parameter,source='library:'+str(role.get('record'))+':'+name+'.parameters.'+str(parameter))
        record=(model.get('parameters') or {}).get(parameter)
        if not isinstance(record,dict) or record.get('unit')!='GeV' or 'value' not in record:
            source['detail']='The declared external-mass parameter is absent or is not in GeV'
            result[name]=source;continue
        try:value=_finite_mass(record['value'],source['source'])
        except ValueError as error:
            source['detail']=str(error);result[name]=source;continue
        source.update(status='verified',value=value,detail='External mass read from its declared parameter role',
                      reference=deepcopy(record.get('source',model.get('source'))))
        result[name]=source
    return result


def _state_models(plan):
    process=plan.get('task',{}).get('description',{}).get('process',{})
    labels={'initial':process.get('initial'),**{s['id']:s.get('name') for s in process.get('finals',[])}}
    return {s['state']:s.get('lcda',labels.get(s['state'])) for s in plan.get('kinematics',{}).get('states',[])}


def _host_choices(plan,contract):
    states=plan.get('kinematics',{}).get('states',[])
    ids={s['state'] for s in states};aliases={s['momentum']:s['state'] for s in states}
    aliases.update({sid:sid for sid in ids})
    massless=(contract or {}).get('massless_states',[])
    overrides=(contract or {}).get('mass_overrides',{})
    if not isinstance(massless,list) or any(not isinstance(s,str) for s in massless):
        raise ValueError('host.task_contract.massless_states must be a list of confirmed state IDs')
    if not isinstance(overrides,dict):raise ValueError('host.task_contract.mass_overrides must be a state-to-mass mapping')
    missing=(set(massless)|set(overrides))-aliases.keys()
    if missing:raise ValueError('Unknown state in host mass choices: '+', '.join(sorted(map(str,missing))))
    selected={aliases[s] for s in massless};values={}
    for sid,value in overrides.items():
        key=aliases[sid];number=_finite_mass(value,'host.task_contract.mass_overrides.'+sid)
        if key in values and values[key]!=number:
            raise ValueError('Conflicting host mass overrides for state '+key)
        values[key]=number
    if any(values.get(sid,0)!=0 for sid in selected):
        raise ValueError('A nonzero host mass override conflicts with a massless-state choice')
    return selected,values


def expected_masses(plan,library,task_contract=None):
    """Establish per-state targets independently of a generated plan's values.

    New host tasks enforce selected-library masses unless the host froze an
    explicit ``massless_states`` approximation or a ``mass_overrides`` value.
    Without a host contract old plugin plans keep their explicit constraints;
    this compatibility path does not claim the mass approximation was confirmed.
    """
    checks=[];states={};models=mass_values(library);selected=_state_models(plan)
    numeric=bool(set(plan.get('output',{}).get('items',[]))&{'numerical_result','numerical_program'})
    strict=task_contract is not None
    try:massless,overrides=_host_choices(plan,task_contract)
    except ValueError as error:
        return dict(status='fail',states={},checks=[_check('physical.mass_choice','fail','host.task_contract',error)])
    for state in plan.get('kinematics',{}).get('states',[]):
        sid=state['state'];name=selected.get(sid);location='plan.kinematics.states.'+sid
        library_mass=deepcopy(models.get(name,dict(status='unverified',value=None,parameter=None,
            source='library:'+str(name),detail='No selected numerical model supplies an external-mass role')))
        elementary=(len(state.get('partons',[]))==1 and state['partons'][0].get('constituent')=='photon')
        if elementary:
            target=dict(status='verified',value=0.0,parameter=None,source='elementary:photon',detail='Declared elementary photon is massless')
        elif sid in overrides:
            target=dict(status='verified',value=overrides[sid],parameter=None,
                source='host.task_contract.mass_overrides.'+sid,detail='User-confirmed mass override; LCDA model parameters remain unchanged')
        elif sid in massless:
            target=dict(status='verified',value=0.0,parameter=None,
                source='host.task_contract.massless_states',detail='User-confirmed external-massless approximation; physical mass in the form-factor definition is separate')
        else:target=deepcopy(library_mass)
        target.update(model=name,state=sid,momentum=state['momentum'],library_mass=library_mass,enforced=strict)
        if target.get('value') is not None:target['mass_squared']=target['value']**2
        states[sid]=target
        if target['status']=='verified':
            checks.append(_check('physical.mass_source','pass' if strict or elementary else 'unverified',location,
                target['detail'] if strict or elementary else 'Library mass role is available, but this legacy plan has no host-frozen mass/approximation choice',
                expected_mass_GeV=target['value'],source=target['source'],enforced=strict))
        else:
            checks.append(_check('physical.mass_source','unverified',location,target['detail'],model=name))
            if strict and numeric:
                checks.append(_check('physical.mass_confirmation','fail','host.task_contract.mass_overrides.'+sid,
                    'No verified mass source for '+str(name)+'; obtain the external mass or source from the user instead of inventing it'))
    status='fail' if any(c['status']=='fail' for c in checks) else 'unverified' if any(c['status']=='unverified' for c in checks) else 'pass'
    return dict(status=status,states=states,checks=checks)


def validate_mass_sources(plan,library,task_contract,invariants):
    """Compare actual invariant masses with host/library targets, not self-claims.

    ``invariants`` is the ``invariants`` mapping returned by the shared
    kinematics inspector (passing its whole report is also accepted).
    """
    report=expected_masses(plan,library,task_contract);checks=list(report['checks'])
    if task_contract is None:
        # Old plugin inputs did not freeze physical-mass choices. Their own
        # explicit constraints are still checked by planning_kinematics; do not
        # silently upgrade an old massless approximation into a massive state.
        return checks
    if not isinstance(invariants,dict):invariants={}
    if 'invariants' in invariants:invariants=invariants['invariants'] or {}
    numeric=bool(set(plan.get('output',{}).get('items',[]))&{'numerical_result','numerical_program'})
    from .convolution_coordinates import scalar
    from .planning_kinematics import numeric_symbols
    bindings=numeric_symbols(plan,library)[0]
    for sid,target in report['states'].items():
        if target['status']!='verified':continue
        location='plan.kinematics.states.'+sid
        record=invariants.get(target['momentum'],{})
        try:
            actual=record.get('mass_squared_GeV2',record.get('mass_squared'))
            if actual is None:raise ValueError('Actual mass invariant was not computed')
            expression=scalar(actual)
            for _ in range(len(bindings)+1):
                result=expression.subs(bindings,simultaneous=True)
                if result==expression:break
                expression=result
            if expression.free_symbols:raise ValueError('Actual mass invariant has unresolved symbols: '+', '.join(sorted(map(str,expression.free_symbols))))
            value=float(expression)
            if not math.isfinite(value):raise ValueError('Actual mass invariant is nonfinite')
        except (ValueError,TypeError,ArithmeticError) as error:
            checks.append(_check('physical.mass_invariant','fail' if numeric else 'unverified',location,error,
                source=target['source']))
            continue
        wanted=target['mass_squared'];tolerance=1e-8+1e-7*max(1.0,abs(value),abs(wanted))
        agrees=abs(value-wanted)<=tolerance
        checks.append(_check('physical.mass_invariant','pass' if agrees else 'fail',location,
            'Actual invariant agrees with the independent mass source' if agrees else
            'Actual invariant disagrees with the selected library/user mass; repeating a value in plan constraints cannot authorize a mass change',
            actual_mass_squared_GeV2=value,expected_mass_squared_GeV2=wanted,
            expected_mass_GeV=target['value'],source=target['source'],library_mass=target['library_mass']))
    return checks
