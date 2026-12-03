"""Verify standard P→P form-factor maps by symbolic coefficient comparison.

These are definitions of matrix elements, not a reference convolution or a
prediction of a form-factor value.  No amplitude is evaluated here.  A change
of basis is accepted when it reconstructs the same declared physical quantity.
"""
from __future__ import annotations

import math
import re

import sympy as sp

from .planning_kinematics import (Expressions, _dot, _names, _substitute, _vectors,
                                  numeric_symbols, projection_conditions)
from .physical_parameters import mass_values
from .task_contract import normalize_observable


def _check(status,location,detail,**evidence):
    return dict(kind='form_factor.definition',status=status,location=location,detail=str(detail),**evidence)


def _is_pseudoscalar(record):
    """Use the actual spin class and projector, never the particle name."""
    kind=str(record.get('type','')).lower()
    if kind in {'pseudoscalar meson','light pseudoscalar meson','heavy pseudoscalar meson'}:
        return True
    if kind not in {'light meson','heavy meson'}:return False
    terms=[term for key,items in record.items() if str(key).startswith('twist-')
           for term in (items if isinstance(items,list) else [items])]
    return bool(terms) and all(isinstance(term,str) and
        re.search(r'\b(?:GA\s*\(\s*5\s*\)|Gamma5\s*\(\s*\)|Gamma5\b)',term)
        for term in terms)


def _physical_mass(plan,library,sid,contract):
    by_id={s['state']:s for s in plan['kinematics']['states']}
    override=(contract or {}).get('mass_overrides',{})
    state=by_id[sid]
    if sid in override or state['momentum'] in override:
        value=override.get(sid,override.get(state['momentum']))
        if type(value) not in (int,float) or not math.isfinite(value) or value<0:
            raise ValueError('The host physical mass override is not a finite nonnegative scalar')
        return sp.Rational(str(value)),'host.task_contract.mass_overrides.'+sid
    record=mass_values(library).get(_names(plan).get(sid),{})
    if record.get('status')!='verified':
        raise ValueError('No verified physical external mass role for state '+sid)
    # A massless hard-kinematics choice does not set the mass entering the
    # standard tensor definition to zero.  It remains a separate library input.
    return sp.Rational(str(record['value'])),record['source']


def _derive_vector(amplitude,P,Q):
    fplus,fminus=sp.Dummy('Fplus_definition'),sp.Dummy('Fminus_definition')
    matrix=sp.Matrix.hstack(P,Q)
    if matrix.rank()!=2:raise ValueError('The canonical P/q vector basis is degenerate at the declared kinematics')
    answer=sp.linsolve(list(matrix*sp.Matrix([fplus,fminus])-amplitude),[fplus,fminus])
    if answer is sp.EmptySet or answer==sp.EmptySet or not answer:
        raise ValueError('The declared vector basis does not lie in the standard P/q span')
    values=list(answer)
    if len(values)!=1:raise ValueError('The canonical vector coefficients are not unique')
    return tuple(sp.simplify(v) for v in values[0])


def _derive_tensor(amplitude,canonical):
    entries=[(a,b) for a,b in zip(amplitude,canonical) if sp.simplify(b)!=0]
    if not entries:raise ValueError('The standard tensor structure vanishes at this kinematic point')
    value=sp.simplify(entries[0][0]/entries[0][1])
    if any(sp.simplify(a-value*b)!=0 for a,b in zip(amplitude,canonical)):
        raise ValueError('The declared tensor basis does not reconstruct the standard antisymmetric structure')
    return value


def _identity(residual,coefficients,bindings):
    """Compare functions of every extracted coefficient, never sample them."""
    original=sp.factor(sp.together(residual))
    if original==0:
        return 'pass','symbolic_for_declared_kinematics','0',[]
    evaluated=sp.factor(sp.together(_substitute(original,bindings)))
    if evaluated==0:
        return 'pass','declared_numerical_point','0',[]
    # Multiplying through a coefficient-dependent denominator preserves a
    # necessary identity test, without assuming any particular coefficient is 0.
    try:parts=sp.Poly(evaluated,*coefficients).coeffs() if coefficients else [evaluated]
    except sp.PolynomialError:
        numerator,_=sp.fraction(evaluated)
        try:parts=sp.Poly(numerator,*coefficients).coeffs() if coefficients else [numerator]
        except sp.PolynomialError:parts=[numerator]
    unknown=set().union(*(part.free_symbols for part in parts))-set(coefficients)
    if unknown:return 'unverified','unresolved_parameters',str(evaluated),sorted(map(str,unknown))
    try:
        numbers=[complex(part.evalf()) for part in parts]
    except (TypeError,ValueError,OverflowError):
        return 'unverified','unresolved_parameters',str(evaluated),[]
    finite=all(math.isfinite(value.real) and math.isfinite(value.imag) for value in numbers)
    # Exact rational inputs normally give exact zero.  This tolerance only
    # accommodates decimal encodings of an equivalent mass ratio, not a change
    # of phase, a factor 2, or an arbitrary coefficient value.
    agrees=finite and all(abs(value)<1e-10 for value in numbers)
    return ('pass' if agrees else 'fail'),'declared_numerical_point',str(evaluated),[]


def inspect(plan,strategy,library,kinematics=None,task_contract=None):
    """Return definition evidence for recognized standard P→P observables.

    Recognized names are Fplus/F₊, F0/Fzero and FT, via the shared observable
    normalizer. Other processes, observables, or host-confirmed custom form
    factors remain explicitly unverified; no process whitelist is imposed.
    A trusted host may list ``custom_form_factors`` in its task contract to
    state that the user intentionally chose a nonstandard definition.
    """
    checks=[]
    states=plan.get('kinematics',{}).get('states',[])
    first=[s for s in states if s.get('state')=='initial'];last=[s for s in states if s.get('state')!='initial']
    entries=strategy.get('matrix_element_definitions') or []
    if not entries:return dict(status='unverified',checks=[_check('unverified','strategy.matrix_element_definitions','No form-factor coefficient decomposition was requested')])
    if len(first)!=1 or len(last)!=1:
        return dict(status='unverified',checks=[_check('unverified','plan.kinematics.states','Standard P→P definition check requires one actual initial and one actual final hadron')])
    projectors=library.get('projectors',library.get('selected_projectors',[])) or []
    selected={r['name']:r for r in projectors};names=_names(plan)
    if not all(_is_pseudoscalar(selected.get(names.get(state['state']),{})) for state in first+last):
        return dict(status='unverified',checks=[_check('unverified','plan.kinematics.states','Actual selected library projectors do not establish a pseudoscalar-to-pseudoscalar matrix element')])
    try:
        vectors,_=_vectors(plan);reader=Expressions(vectors)
        bindings,_,_,_=numeric_symbols(plan,library)
    except (ValueError,TypeError,KeyError,ArithmeticError) as error:
        return dict(status='fail',checks=[_check('fail','plan.kinematics',error)])
    p=vectors[first[0]['momentum']];pp=vectors[last[0]['momentum']]
    P=p+pp;Q=p-pp;q2=sp.simplify(_dot(Q,Q));delta=sp.simplify(_dot(p,p)-_dot(pp,pp))
    custom={normalize_observable(name) for name in (task_contract or {}).get('custom_form_factors',[])}
    for index,entry in enumerate(entries):
        location='strategy.matrix_element_definitions['+str(index)+']'
        observables=entry.get('observables') or {}
        current=entry.get('current')
        canonical_operator={'vector':'vector_current','tensor':'tensor_current'}.get(current)
        if canonical_operator is None or entry.get('interaction')!=canonical_operator:
            checks.append(_check('unverified',location+'.interaction',
                'The inserted operator is not the standard vector or bare sigma bilinear for this definition check; its physical form-factor convention must be established separately'))
            continue
        expected={'vector':{'Fplus','F0'},'tensor':{'FT'}}.get(current,set())
        known={name:normalize_observable(name) for name in observables}
        for name,canonical_name in sorted(known.items()):
            if canonical_name not in expected:
                checks.append(_check('unverified',location+'.observables.'+name,
                    'This observable/current does not declare a recognized standard P→P form factor'))
        wanted={name:value for name,value in known.items() if value in expected}
        if not wanted:continue
        for name,value in list(wanted.items()):
            if value in custom:
                checks.append(_check('unverified',location+'.observables.'+name,
                    'The host records a user-selected custom form-factor definition; standard normalization is not asserted'))
                wanted.pop(name)
        if not wanted:continue
        if entry.get('decomposition_type','covariant')!='covariant':
            checks.append(_check('unverified',location+'.basis','Noncovariant coefficient extraction requires its own declared physical definition'))
            continue
        coefficients=[sp.Symbol(str(c)) for c in entry.get('coefficients',[])]
        try:
            apply,condition_checks,method=projection_conditions(plan,strategy,entry,reader,bindings)
            checks.extend(condition_checks)
            if 'left_projector' in method or 'right_projector' in method:
                checks.append(_check('unverified',location+'.basis',
                    'A declared spinor sandwich changes the comparison; standard full matrix-element normalization is not asserted'))
                continue
            basis=[apply(reader.read(value)) for value in entry.get('basis',[])]
            actual_P,actual_Q=apply(P),apply(Q)
            if not basis or len(basis)!=len(coefficients):raise ValueError('Basis elements and coefficients do not pair')
            shape=(4,1) if current=='vector' else (4,4)
            if any(not isinstance(value,sp.MatrixBase) or value.shape!=shape for value in basis):
                raise ValueError('The declared current basis has the wrong Lorentz shape')
            amplitude=sum((c*b for c,b in zip(coefficients,basis)),sp.zeros(*shape))
            if current=='vector':
                plus,minus=_derive_vector(amplitude,actual_P,actual_Q)
                actual_q2,actual_delta=apply(q2),apply(delta)
                if actual_delta==0 and 'F0' in wanted.values():raise ValueError('The standard F0 definition requires a finite limit when the two external invariant masses coincide')
                maps={'Fplus':plus,'F0':sp.simplify(plus+actual_q2/actual_delta*minus) if actual_delta!=0 else sp.nan}
                canonical_definition='J^mu = Fplus*(p+p_prime)^mu + Fminus*(p-p_prime)^mu; F0 = Fplus + SP(q,q)/(SP(p,p)-SP(p_prime,p_prime))*Fminus'
                source={}
            else:
                M,source_first=_physical_mass(plan,library,first[0]['state'],task_contract)
                m,source_last=_physical_mass(plan,library,last[0]['state'],task_contract)
                if M+m==0:raise ValueError('The physical mass sum in the tensor definition is zero')
                canonical=sp.I*(actual_P*actual_Q.T-actual_Q*actual_P.T)/(M+m)
                maps={'FT':_derive_tensor(amplitude,canonical)}
                canonical_definition='J^{mu nu} = I*FT*Wedge(p+p_prime,q)/(M_initial_physical+M_final_physical), q=p-p_prime, Sigma=I/2*[gamma^mu,gamma^nu]'
                source={'initial_mass_GeV':str(M),'final_mass_GeV':str(m),
                        'initial_mass_source':source_first,'final_mass_source':source_last,
                        'massless_hard_kinematics_does_not_remove_physical_definition_mass':True}
        except (ValueError,TypeError,KeyError,ArithmeticError) as error:
            status='unverified' if 'No verified physical external mass role' in str(error) else 'fail'
            checks.append(_check(status,location+'.basis',error))
            continue
        for name,canonical_name in sorted(wanted.items()):
            try:
                declared=reader.read(observables[name])
                if isinstance(declared,sp.MatrixBase):raise ValueError('An observable coefficient map must be scalar')
                derived=maps[canonical_name]
                status,scope,residual,unresolved=_identity(declared-derived,coefficients,bindings)
                checks.append(_check(status,location+'.observables.'+name,
                    'Declared coefficient map equals the standard matrix-element definition' if status=='pass' else
                    'Declared coefficient map disagrees with the standard matrix-element definition' if status=='fail' else
                    'Definition comparison requires unresolved physical inputs',
                    canonical_definition=canonical_definition,derived_map=str(derived),
                    declared_map=str(declared),residual=residual,proof_scope=scope,
                    symbolic_residual=str(sp.factor(sp.together(declared-derived))),
                    unresolved=unresolved,mass_sources=source,
                    qualification='A definition identity only; no amplitude, convolution, LCDA or numerical form factor has been evaluated'))
            except (ValueError,TypeError,KeyError,ArithmeticError) as error:
                checks.append(_check('fail',location+'.observables.'+name,error))
    status='fail' if any(c['status']=='fail' for c in checks) else 'unverified' if any(c['status']=='unverified' for c in checks) else 'pass'
    return dict(status=status,checks=checks,
        scope='Symbolic equivalence of declared standard P→P coefficient maps; no reference prediction or amplitude calculation')
