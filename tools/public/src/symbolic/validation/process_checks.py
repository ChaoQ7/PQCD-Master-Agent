"""Checks parameterized by task data, without B->K benchmark assumptions."""
from functools import lru_cache
from ..engine_api import scalar as sp, algebra, NAME as SYMBOL_ENGINE, rational, substitute
dg = algebra.dg
from ..reporting.calculation_record import zero_check, expression


@lru_cache(maxsize=None)
def clifford_trace(word):
    if not word: return sp.Integer(4)
    if len(word)%2: return sp.S.Zero
    first,rest=word[0],word[1:]
    return sum(((-1)**j*dg[first]*clifford_trace(rest[:j]+rest[j+1:])
                for j,index in enumerate(rest) if index==first),sp.S.Zero)


def product(*polynomials):
    result={():sp.S.One}
    for p in polynomials:
        new={}
        for a,ca in result.items():
            for b,cb in p.items(): new[a+b]=new.get(a+b,0)+ca*cb
        result=new
    return result


def add(*polynomials):
    result={}
    for p in polynomials:
        for word,c in p.items(): result[word]=result.get(word,0)+c
    return result


def independent_trace(calculation, entry, component, sample):
    d=calculation.definitions
    def scalar(x): return {():sp.sympify(x).subs(sample)}
    def sl(vector): return {(i,):dg[i]*vector[i].subs(sample) for i in range(4)}
    def projector(node):
        if not isinstance(node,dict): return scalar(d.expr.read(node))
        op=node['op']; args=node.get('args',[])
        if op=='Gamma5': return {(0,1,2,3):sp.I}
        if op=='Identity': return scalar(1)
        if op=='Slash': return sl(d.expr.matrix(args[0]))
        if op=='Symbol': return scalar(d.expr.read(node['name']))
        if op in ('Times','NCProduct'): return product(*(projector(a) for a in args))
        if op=='Plus': return add(*(projector(a) for a in args))
        if op=='Power': return scalar(d.expr.matrix(node))
        raise ValueError('Independent projector checker does not support '+op)
    initial,final=[projector(p['matrix']) for p in d.projectors]
    graph,built=entry['graph'],entry['built']
    quark=next(e for e in graph['edges'] if e['rule_id']=='quark_propagator')
    propagator=add(sl(built.quark_momentum),scalar(d.masses[quark['particle']]))
    mu=component[0]
    current={(mu,):sp.S.One} if len(component)==1 else {(mu,component[1]):sp.I/2,(component[1],mu):-sp.I/2}
    total=sp.S.Zero
    # This ordering is independent of the production path traversal.
    for rho in range(4):
        gamma={(rho,):sp.S.One}
        operators=(gamma,final,current,propagator,gamma,initial) if graph['topology_id']=='before_current' else (
                    gamma,final,gamma,propagator,current,initial)
        total+=dg[rho]*sum(c*clifford_trace(w) for w,c in product(*operators).items())
    return sp.simplify(total)


def dimension(value, definitions):
    """Mass dimension through expression trees, including unevaluated integrals."""
    if SYMBOL_ENGINE == 'native':
        return sp.dimension(value, definitions)
    symbol_dims={definitions.symbols[k]:v['dimension'] for k,v in definitions.data['symbols'].items()}
    function_dims=definitions.data['functions']
    def dim(x):
        if x.is_number: return sp.S.Zero
        if isinstance(x,sp.Symbol):
            if x not in symbol_dims: raise ValueError('Undeclared symbol dimension: '+str(x))
            return sp.Integer(symbol_dims[x])
        if isinstance(x,sp.Add) or x.func==sp.Max:
            values={dim(a) for a in x.args if a!=0}
            if len(values)!=1: raise ValueError('Inhomogeneous sum: '+str(x))
            return values.pop()
        if isinstance(x,sp.Mul): return sum(map(dim,x.args),sp.S.Zero)
        if isinstance(x,sp.Pow):
            a,b=x.args
            if dim(b)!=0: raise ValueError('Dimensionful exponent')
            if dim(a)!=0 and not b.is_number: raise ValueError('Symbolic power of dimensionful base')
            return dim(a)*b
        if isinstance(x,sp.Integral):
            for var,lo,hi in x.limits:
                for bound in (lo,hi):
                    if bound not in (0,sp.oo,-sp.oo) and dim(bound)!=dim(var): raise ValueError('Wrong integration bound units')
            return dim(x.function)+sum(dim(lim[0]) for lim in x.limits)
        if x.func==sp.Heaviside:
            dim(x.args[0]); return sp.S.Zero
        if x.func in (sp.exp,sp.besselk,sp.besseli):
            if any(dim(a)!=0 for a in x.args): raise ValueError('Dimensionful special-function argument')
            return sp.S.Zero
        if x.func.__name__ in function_dims:
            for a in x.args: dim(a)
            return sp.Integer(function_dims[x.func.__name__])
        raise ValueError('No dimension rule for '+str(x.func))
    return dim(value)


def matrix_trace(calculation, entry, component, sample):
    """Independent explicit-matrix check of the general production engine."""
    AlgebraBackend, GA, GS, Sigma = algebra.AlgebraBackend, algebra.GA, algebra.GS, algebra.Sigma
    from ..process_definitions import identity
    d=calculation.definitions
    with AlgebraBackend('helicity'):
        initial,final=[substitute(d.expr.matrix(p['matrix']),sample) for p in d.projectors]
    graph,built=entry['graph'],entry['built']
    quark=next(e for e in graph['edges'] if e['rule_id']=='quark_propagator')
    propagator=GS(built.quark_momentum.subs(sample))+d.masses[quark['particle']].subs(sample)*identity()
    current=GA(component[0]) if len(component)==1 else Sigma(*component)
    total=sp.S.Zero
    for rho in range(4):
        operators=(GA(rho),final,current,propagator,GA(rho),initial) if graph['topology_id']=='before_current' else (
            GA(rho),final,GA(rho),propagator,current,initial)
        chain=identity()
        for operator in operators:
            chain=chain*operator
        total+=dg[rho]*sp.trace(chain)
    return sp.simplify(total)


def verify(calculation):
    d=calculation.definitions; checks=[]
    samples=d.data['validation_samples']
    if not samples: raise ValueError('At least one exact independent-trace sample is required')
    for entry in calculation.graphs:
        graph,built=entry['graph'],entry['built']; gid=graph['id']
        checks.append(zero_check('projection-'+gid,'Output basis reconstruction',entry['projection_residual']))
        for index,values in enumerate(samples):
            sample={d.symbols[k]:d.expr.read(v) for k,v in values.items()}
            if any(x.free_symbols or not rational(x) for x in sample.values()):
                raise ValueError('Trace samples must contain exact rational constants')
            components=[(i,) for i in range(4)] if graph['current_id']=='vector' else [(i,j) for i in range(4) for j in range(i+1,4)]
            for component in components:
                actual=built.raw_trace[component[0]] if len(component)==1 else built.raw_trace[component]
                if actual.subs(sample).free_symbols: raise ValueError('Incomplete independent-trace sample')
                general=getattr(calculation,'backend','helicity')=='general'
                checker=matrix_trace if general else independent_trace
                residual=sp.simplify(actual.subs(sample)-checker(calculation,entry,component,sample))
                suffix='-'.join(map(str,component))
                checks.append(zero_check(f'clifford-{gid}-{index}-{suffix}',
                    'Independent explicit-matrix trace' if general else 'Independent Clifford trace',residual,
                    method='Exact rational sample; all independent Lorentz components. Not a proof of arbitrary input projector physics.'))
        for vertex,residue in built.routing_residuals.items():
            checks.append(zero_check(f'routing-{gid}-{vertex}','Recomputed momentum conservation',d.momentum(residue)))
        pairing=d.wick(graph)
        pairs=sorted(pairing['pairs'])
        crossings=sum(a<c<b<e for index,(a,b) in enumerate(pairs) for c,e in pairs[index+1:])
        reversed_pairs=sum(d.data['field_order'][a]['bar'] for a,_ in pairs)
        checks.append(zero_check('wick-'+gid,'Independent crossing-parity Wick sign',
            entry['ledger']['ordered_fermion_contraction']-(-1)**(crossings+reversed_pairs),
            method='Count crossing contraction arcs independently of pair-removal permutation algorithm.'))
        kernel=calculation.kernels[gid]
        checks.append(zero_check('dimension-kernel-'+gid,'Dimension of Bessel kernel',dimension(kernel['kernel'],d)))
    for term in calculation.terms:
        for name,value in term['expressions'].items():
            checks.append(zero_check('dimension-'+term['graph_id']+'-'+name,'Dimension of integrated observable',
                                     dimension(value,d)-d.data['observable_dimensions'][name]))
    nc=sp.Integer(3)
    color=sum((1-sp.KroneckerDelta(i,j)/nc)/2 for i in range(3) for j in range(3))
    for entry in calculation.graphs:
        checks.append(zero_check('color-'+entry['graph']['id'],'Independent SU(3) Fierz contraction',entry['ledger']['color_trace']-color))
    for identity in d.data.get('identities',[]):
        for topology in {e['graph']['topology_id'] for e in calculation.graphs}:
            values={k:v for e in calculation.graphs if e['graph']['topology_id']==topology for k,v in e['coefficients'].items()}
            residue=values[identity['left']]-values[identity['right']]
            residue=d.apply(residue,d.substitutions([identity['substitutions']]))
            checks.append(zero_check('identity-'+identity['id']+'-'+topology,'Declared observable identity',residue))
    for index,test in enumerate(fourier_samples()):
        checks.append({'id':'fourier-'+str(index),'title':test['name'],'status':'pass' if test['pass'] else 'fail',
                       'method':'Independent numerical quadrature of transform identities', 'evidence':test,
                       'residual':expression(sp.Float(test['abs_error']))})
    return checks


@lru_cache(maxsize=1)
def fourier_samples():
    """Check standard analytic transform rules by convergent quadratures."""
    import mpmath as mp
    results=[]
    with mp.workdps(35):
        samples=[('0.7','0.4','1.1'),('2.3','1.4','0.6'),('1.2','0.8','1.7')]
        for index,(a,left,right) in enumerate(samples):
            a,left,right=map(mp.mpf,(a,left,right))
            schwinger=mp.quad(lambda t:mp.exp(-a*t-left**2/(4*t))/t,[0,1,mp.inf])/(4*mp.pi)
            expected=mp.besselk(0,mp.sqrt(a)*left)/(2*mp.pi)
            angular=mp.quad(lambda theta:mp.besselk(0,mp.sqrt(a)*mp.sqrt(left**2+right**2-2*left*right*mp.cos(theta))),[0,mp.pi,2*mp.pi])/(2*mp.pi)
            addition=mp.besseli(0,mp.sqrt(a)*min(left,right))*mp.besselk(0,mp.sqrt(a)*max(left,right))
            for name,actual,target in [('Schwinger',schwinger,expected),('Bessel addition',angular,addition)]:
                error=abs(actual-target)
                results.append({'name':f'{name} sample {index+1}','actual':mp.nstr(actual,33),
                    'expected':mp.nstr(target,33),'abs_error':mp.nstr(error,8),
                    'tolerance':'1e-28','pass':error<mp.mpf('1e-28')})
    return results

