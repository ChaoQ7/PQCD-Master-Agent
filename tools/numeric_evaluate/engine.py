"""Numerically evaluate stage-four scalar convolutions using shared-sample VEGAS."""
import hashlib
import json
import re
import gvar as gv
import numpy as np
import sympy as sp
import vegas
from sympy.core.function import AppliedUndef
from ..common import LCDA_LIBRARY, _safe
from ..convolution_artifact import expression_value
from ..numerical_parameters import merge, resolve, validate_warmup
from ..apply_sudakov import evolution
from .nlcda import select
from .integration import lower as lower_integrals, impact_distances
from .special_functions import numeric_bind, numerical_functions, promote_complex_powers, input_value
from . import wilson


def settings(payload, parameters):
    upstream=payload.get('numerical',{})
    config=resolve(upstream,parameters,scheme=payload.get('scheme'))
    explicit_bmax='bmax' in merge(upstream,parameters).get('integration',{})
    if config['observable_transform'] not in ('identity','absolute'):
        raise ValueError('Unknown observable integrand transformation')
    threshold_c=config['evolution']['threshold_c']
    if isinstance(threshold_c,bool) or not isinstance(threshold_c,(int,float)) or not np.isfinite(threshold_c) or threshold_c<0:
        raise ValueError('threshold_c must be finite and nonnegative')
    p=config['integration']
    lambda_qcd=config['evolution']['lambda_qcd']
    if not isinstance(lambda_qcd,(int,float)) or not np.isfinite(lambda_qcd) or lambda_qcd<=0:
        raise ValueError('lambda_qcd must be finite and positive')
    # Stay strictly below the Landau endpoint. The source default at Lambda=.25
    # remains 3.99999996; changing Lambda now changes the physical upper bound.
    physical_bmax=(1-1e-8)/lambda_qcd
    if not explicit_bmax:p['bmax']=physical_bmax
    for key in ('nitn','neval','batch_size'):
        if type(p[key]) is not int or p[key]<=0: raise ValueError('Invalid '+key)
    validate_warmup(p['warmup'])
    if type(p['seed']) is not int: raise ValueError('Invalid seed')
    if not 0<=p['endpoint_cut']<.5 or not np.isfinite(p['bmax']) or p['bmax']<=0:
        raise ValueError('Invalid integration domain')
    p['bmax']=min(p['bmax'],physical_bmax)
    evolution.coefficients(config)
    if config['wilson']:config['wilson']=wilson.configuration(config['wilson'])
    return config


def functions(config, wilson_dir=None):
    registry={**numerical_functions(),'AlphaS':lambda t:evolution.alpha_s(t,config),
              'SudakovS':lambda q,b:evolution.sudakov_s(q,b,config),
              'QuarkRG':lambda b,t,w:evolution.quark_rg(b,t,w,config),
              'SudakovFactor':lambda exponent:evolution.factor(exponent,config),
              'CappedExp':lambda exponent,cap:np.exp(np.minimum(exponent,cap)),
              'Threshold':lambda x:evolution.threshold(x,config)}
    hashes={}
    if config.get('wilson'):
        registry['WilsonC']=wilson.evaluator(config['wilson'],wilson_dir)
    for name,binding in config['lcda_bindings'].items():
        if not re.fullmatch('[A-Z][A-Za-z0-9_]*',name) or name in registry:
            raise ValueError('Invalid/duplicate CQ function name: '+name)
        path=_safe(binding['path']) if binding.get('path') else LCDA_LIBRARY
        if path.is_file():hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
        model=select(binding['state'],path=path,overrides=binding.get('overrides',{}))
        symbol=binding['distribution']; coords=binding['coordinates']
        if set(coords)!=set(model.record['variables']) or len(set(coords))!=len(coords):
            raise ValueError('CQ coordinates must match model variables exactly')
        if symbol not in model.record['distributions']: raise ValueError('Unknown CQ distribution')
        # Resolve the scalar CQ formula once. Complex external coordinates
        # (time-like form factors) must not pass through ScalarModel's real-only
        # point checker or be cast to float.
        from .cpp_program import da_expression
        expression=da_expression(model,symbol)
        scalar=sp.lambdify([sp.Symbol(v,real=True) for v in coords],expression,'numpy')
        s_model=model if model.record.get('s_wave') else None
        def evaluate(*args,_scalar=scalar,_coords=coords,_s_model=s_model):
            if len(args)!=len(_coords): raise ValueError('Wrong CQ function arity')
            arrays=np.broadcast_arrays(*args)
            if _s_model is not None:
                from .s_wave import check_coordinates
                check_coordinates(_s_model,dict(zip(_coords,arrays)))
            return np.broadcast_to(np.asarray(_scalar(*arrays),dtype=complex),arrays[0].shape)
        registry[name]=evaluate
    for path in sorted(LCDA_LIBRARY.glob('NLCDA_*.cq')):
        hashes[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
    return registry,hashes


def compile_expression(expr,variables,config,registry):
    if not isinstance(expr,sp.Expr): raise ValueError('Expected a scalar expression')
    if {s.name for s in variables} & config['symbols'].keys():
        raise ValueError('Do not bind an integration variable as a constant')
    for name,value in config['symbols'].items():input_value(value)
    expr=promote_complex_powers(numeric_bind(expr,config['symbols']))
    unknown=expr.free_symbols-set(variables)
    if unknown: raise ValueError('Unbound symbols: '+str(sorted(str(s) for s in unknown)))
    intrinsics=numerical_functions()
    undefined={f.func.__name__ for f in expr.atoms(AppliedUndef)}-registry.keys()-intrinsics.keys()
    if undefined: raise ValueError('Unbound functions: '+str(sorted(undefined)))
    # SymPy emits Python internally; constructor input and all printed names are restricted.
    if any(not re.fullmatch('[a-zA-Z][a-zA-Z0-9_]*',s.name) for s in expr.atoms(sp.Symbol)):
        raise ValueError('Invalid numerical symbol name')
    if expr.has(sp.Integral,sp.Derivative,sp.DiracDelta):
        raise ValueError('Eliminate nested integrals, derivatives and deltas before numerical evaluation')
    modules={**intrinsics,**registry,
             'Heaviside':lambda x,h=.5:np.heaviside(x,h)}
    return sp.lambdify(variables,expr,modules=[modules,'scipy','numpy'],dummify=True,cse=True)


def integral_channel(record,config,registry,radial):
    expr=expression_value(record)
    rectangular=isinstance(expr,sp.Integral) and not expr.function.has(sp.Integral)
    variables=[lim[0] for lim in expr.limits] if rectangular else []
    rectangular=rectangular and len(set(variables))==len(variables) and all(
        isinstance(v,sp.Symbol) and re.fullmatch('[a-zA-Z][a-zA-Z0-9_]*',v.name)
        and v.name not in config['symbols'] for v in variables)
    ranges=[]
    for lim in expr.limits if rectangular else ():
        if len(lim)!=3:
            rectangular=False;break
        symbol,lo,hi=lim
        sub={s:input_value(config['symbols'][s.name]) for v in (lo,hi) for s in v.free_symbols if s.name in config['symbols']}
        lo,hi=lo.subs(sub),hi.subs(sub)
        # Rectangular radial coordinates use the same physical cutoff;
        # Cartesian/correlated distance domains use the joint branch below.
        if hi==sp.oo and symbol.name in radial: hi=sp.Float(config['integration']['bmax'])
        if lo.free_symbols or hi.free_symbols:
            rectangular=False;break
        lo,hi=float(lo),float(hi)
        if not np.isfinite([lo,hi]).all() or hi<=lo:
            rectangular=False;break
        ranges.append((lo,hi))
    if rectangular:
        for distance in impact_distances(expr.function):
            if distance not in variables or distance.name not in radial:
                rectangular=False;break
            lo,hi=ranges[variables.index(distance)]
            if lo<0 or hi>config['integration']['bmax']:
                rectangular=False;break
    if not rectangular:
        plan=lower_integrals(expr,config,radial)
        compiled=[]
        for piece in plan['pieces']:
            fn=compile_expression(piece['body'],plan['variables'],config,registry)
            distances=[compile_expression(value,plan['variables'],config,{}) for value in piece['distances']]
            compiled.append((fn,distances,float(piece['upper'])))
        def evaluate_joint(u):
            values=np.zeros(len(u),dtype=complex)
            args=[u[:,j] for j in range(plan['dimension'])]
            for fn,distances,upper in compiled:
                keep=np.ones(len(u),dtype=bool)
                for distance in distances:
                    radius=np.asarray(distance(*args))
                    keep &= np.isfinite(radius) & (radius>0) & (radius<upper)
                if np.any(keep):values[keep]+=np.asarray(fn(*(arg[keep] for arg in args)),dtype=complex)
            return values
        evaluate_joint.integration_plan=plan
        return evaluate_joint,plan['variables'],plan['bounds']
    fn=compile_expression(expr.function,variables,config,registry)
    jac=float(np.prod([hi-lo for lo,hi in ranges]))
    eps=config['integration']['endpoint_cut']
    effective_bounds=[[v.name,lo+(hi-lo)*eps,hi-(hi-lo)*eps]
                      for v,(lo,hi) in zip(variables,ranges)]
    def evaluate(u):
        args=[lo+(hi-lo)*(eps+(1-2*eps)*u[:,j]) for j,(lo,hi) in enumerate(ranges)]
        return np.broadcast_to(np.asarray(fn(*args),dtype=complex),(len(u),))*jac*(1-2*eps)**len(variables)
    return evaluate,variables,effective_bounds


def domain_signature(function,bounds):
    plan=getattr(function,'integration_plan',None)
    return ('joint',json.dumps(plan['terms'],sort_keys=True)) if plan is not None else ('rectangular',repr(bounds))


def calculate(payload,parameters=None):
    if payload.get('status')!='assembled' or payload.get('representation')!='impact_space_amplitude_convolutions':
        raise ValueError('Stage five requires assembled stage-four convolutions')
    # Stage five inspects and lowers the actual expressions. An upstream
    # Fourier-method flag must not reject an otherwise integrable expression.
    config=settings(payload,parameters);registry,hashes=functions(config)
    if config['integration'].get('sampling','shared')=='sequential_observables':
        return sequential_observables(payload,config,registry,hashes)
    if config['integration'].get('sampling','shared')!='shared':
        raise ValueError('Unknown sampling profile')
    channels=[];labels=[];domains=[];dimensions=[];signatures=[]
    for entry in payload['amplitudes']:
        for i,record in enumerate(entry['components']):
            fn,variables,bounds=integral_channel(record,config,registry,set(payload.get('radial_variables',[])))
            channels.append(fn);labels.append({'graph_id':entry['graph_id'],'component':i,'shape':entry.get('shape')})
            if 'component_names' in entry:
                labels[-1]['observable']=entry['component_names'][i]
            domains.append(bounds);dimensions.append(len(variables))
            signatures.append(domain_signature(fn,bounds))
    if not channels: raise ValueError('No scalar components to integrate')
    if config['observable_transform']=='absolute':
        if payload.get('mode')!='decomposed':
            raise ValueError('Absolute-sum prescription requires named coefficients')
        # Reproduce a declared legacy prescription on the SUM, never abs per graph.
        original_count=len(channels)
        for name in dict.fromkeys(c['observable'] for c in labels[:original_count]):
            indices=[i for i,c in enumerate(labels[:original_count]) if c['observable']==name]
            if any(signatures[i]!=signatures[indices[0]] for i in indices):
                raise ValueError('Absolute-sum prescription requires identical integration coordinates')
            funcs=tuple(channels[i] for i in indices)
            channels.append(lambda u,fs=funcs:np.abs(sum(fn(u) for fn in fs)))
            labels.append({'graph_id':'sum_before_absolute','component':0,'observable':name,'aggregate':True})
            domains.append(domains[indices[0]]);dimensions.append(dimensions[indices[0]])
    # A common unit cube gives real/imag and cross-graph covariance, even for unequal dimensions.
    dim=max(max(dimensions),1);p=config['integration']
    @vegas.lbatchintegrand
    def integrand(u):
        values=np.stack([fn(u) for fn in channels],axis=1)
        if not np.isfinite(values).all(): raise ValueError('Nonfinite integrand; calculation stopped')
        out=np.empty((len(u),2*len(channels)))
        out[:,0::2]=values.real;out[:,1::2]=values.imag
        return out
    gv.ranseed(p['seed'])
    integrator=vegas.Integrator([[0,1]]*dim,min_neval_batch=p['batch_size'])
    # Train on an envelope, not the first Lorentz component (which can vanish).
    # The final signed complex vector is integrated only with adaptation frozen.
    @vegas.lbatchintegrand
    def envelope(u):
        return np.max(np.abs(integrand(u)),axis=1)
    if p['warmup']: integrator(envelope,nitn=p['warmup'],neval=p['neval'])
    result=integrator(integrand,nitn=p['nitn'],neval=p['neval'],adapt=False)
    means=np.asarray(gv.mean(result));errors=np.asarray(gv.sdev(result))
    cov=np.asarray(gv.evalcov(result))
    if not np.isfinite(means).all() or not np.isfinite(errors).all() or not np.isfinite(cov).all():
        raise ValueError('Nonfinite numerical estimate')
    for i,label in enumerate(labels):
        label.update({'real':float(means[2*i]),'imag':float(means[2*i+1]),
                      'real_error':float(errors[2*i]),'imag_error':float(errors[2*i+1]),'domain':domains[i]})
    totals={}
    if payload.get('mode')=='decomposed':
        for name in dict.fromkeys(c['observable'] for c in labels):
            indices=[i for i,c in enumerate(labels) if c['observable']==name and
                     (c.get('aggregate',False) if config['observable_transform']=='absolute' else True)]
            real=sum(result[2*i] for i in indices);imag=sum(result[2*i+1] for i in indices)
            totals[name]={'real':float(gv.mean(real)),'imag':float(gv.mean(imag)),
                          'real_error':float(gv.sdev(real)),'imag_error':float(gv.sdev(imag))}
    return {'status':'evaluated','mode':payload.get('mode','components'),
            'observables':totals,'matrix_element':payload.get('matrix_element'),'observable_transform':config['observable_transform'],
            'method':'vegas_shared_samples','components':labels,
            'covariance_order':'[component0.real, component0.imag, component1.real, ...]',
            'covariance':cov.tolist(),'chi2':float(result.chi2),'dof':int(result.dof),
            'Q':float(result.Q) if np.isfinite(result.Q) else None,'config':config,
            'lcda_sha256':hashes,'physical_validation':'requires_review',
            'qualification':'Statistical integration errors only; endpoint and radial-cutoff systematics are not included.'}


def sequential_observables(payload,config,registry,hashes):
    """Legacy-compatible scalar adaptation, one observable after another.

    Reuses a VEGAS map, but does not invent cross-observable covariance.
    Graph coefficients still come solely from upstream production amplitudes.
    """
    if payload.get('mode')!='decomposed':raise ValueError('Sequential observables require a declared decomposition strategy')
    groups={};domains=None;variables=None;bounds=None
    for entry in payload['amplitudes']:
        for name,record in zip(entry['component_names'],entry['components']):
            fn,vs,bs=integral_channel(record,config,registry,set(payload.get('radial_variables',[])))
            signature=[v.name for v in vs]
            if not vs:raise ValueError('Sequential profile requires explicit definite integrals')
            if domains is None:domains=(signature,bs);variables=vs;bounds=bs
            elif domains!=(signature,bs):raise ValueError('Sequential profile requires common domains')
            groups.setdefault(name,[]).append(fn)
    p=config['integration'];eps=p['endpoint_cut'];widths=np.array([b-a for _,a,b in bounds])
    lows=np.array([a for _,a,_ in bounds]);jac=float(np.prod(widths))
    gv.ranseed(p['seed']);integrator=vegas.Integrator([[a,b] for _,a,b in bounds],min_neval_batch=p['batch_size'])
    values={};diagnostics={};components=[]
    for name,funcs in groups.items():
        @vegas.lbatchintegrand
        def scalar_integrand(points):
            u=(points-lows)/widths
            z=sum(fn(u) for fn in funcs)/jac
            if not np.isfinite(z).all():raise ValueError('Nonfinite scalar observable')
            if config['observable_transform']=='absolute':return np.abs(z)
            if np.any(np.abs(z.imag)>1e-12):raise ValueError('Sequential scalar profile requires real observables')
            return z.real
        if p['warmup']:integrator(scalar_integrand,nitn=p['warmup'],neval=p['neval'])
        result=integrator(scalar_integrand,nitn=p['nitn'],neval=p['neval'])
        mean,error=float(gv.mean(result)),float(gv.sdev(result))
        if not np.isfinite([mean,error]).all():raise ValueError('Nonfinite integration estimate')
        values[name]={'real':mean,'imag':0.,'real_error':error,'imag_error':0.}
        diagnostics[name]={'chi2':float(result.chi2),'dof':int(result.dof),'Q':float(result.Q) if np.isfinite(result.Q) else None}
        components.append({'graph_id':'sum_before_transform','observable':name,'domain':bounds,**values[name]})
    return {'status':'evaluated','mode':payload.get('mode'),'method':'vegas_sequential_observables',
            'observables':values,'matrix_element':payload.get('matrix_element'),'components':components,'observable_transform':config['observable_transform'],
            'covariance':None,'covariance_status':'not_estimated_separate_observable_samples',
            'diagnostics':diagnostics,'config':config,'lcda_sha256':hashes,'physical_validation':'requires_review',
            'qualification':'Scalar observables sampled separately with a reused adaptive map. Statistical errors only.'}
