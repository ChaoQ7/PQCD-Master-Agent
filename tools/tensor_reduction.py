"""Exact rule-tree reduction, with paired CQ terms and open spinor endpoints.

Only the planning YAML and the saved stage-two tensors are consumed.  Momentum
components, DA functions and external spinors may remain symbolic.  No shell
condition, spin sum or Fierz rearrangement is added.  The graph-local spectator
light-cone chart is selected before contraction and recorded for downstream use.
"""
import ast
from collections import defaultdict
from copy import deepcopy
from itertools import product, permutations

from symbolic.engine_api import scalar as sp, algebra, SCALAR_CONSTANTS, SCALAR_FUNCTIONS
from symbolic.reporting.calculation_record import expression
from .symbolic_tensor import Union, _nodes, color_factor

METRIC = (1, -1, -1, -1)
MATRIX_NODES = {'Gamma', 'Gamma5', 'Identity', 'AxialGamma', 'ChiralGamma',
                'Sigma', 'SigmaGamma5', 'ChiralSigma', 'DipoleMatrix', 'DiracNumerator'}
COLOR_NODES = {'Generator', 'StructureConstant', 'ColorDelta', 'AdjointDelta',
               'ColorEpsilon'}


def identity():
    return algebra.Identity() if callable(getattr(algebra, 'UU', None)) else algebra.UU


def explicit(value):
    # general performs Clifford algebra up to this final, exact output conversion.
    return value.as_explicit() if hasattr(value, 'as_explicit') else value


def reduced_matrix(value):
    # Explicit multiplication has already evaluated the Dirac algebra. A
    # generic heuristic simplify() of all rational components is unnecessary.
    if algebra.GetBackend() == 'helicity':
        value=explicit(value)
    if not isinstance(value,sp.MatrixBase):
        value=algebra.DiracSimplify(value,contract=False)
    value=explicit(value)
    return value.doit() if hasattr(value,'doit') else value


def conjugate(value):
    fn = getattr(algebra, 'Conjugate', None)
    return fn(value) if fn else sp.conjugate(value)


class Context:
    def __init__(self, plan, networks, *, check_declared_momenta=True):
        self.names = dict(SCALAR_CONSTANTS, pi=sp.pi, nc=sp.Integer(3))
        self.vectors = {}
        self.vector_definitions = {}
        self.spinors = {}
        declared = set()
        kin = plan['kinematics']
        states = kin['states']
        for item in kin.get('vectors',[]):
            self.vector(item['id'])
        # Unspecified four-vectors are formal Cartesian components, without
        # silently imposing the collinear or on-shell approximation.
        for state in states:
            for parton in state['partons']:
                name = parton['momentum']
                if 'components' in parton:
                    declared.add(name)
                    value = sp.ImmutableMatrix([self.read(x) for x in parton['components']])
                    if kin['coordinates'] == 'light_cone':
                        order = kin.get('component_order', ['plus', 'minus', 'x', 'y'])
                        slots = dict(zip(order, value))
                        value = algebra.FromLightCone(sp.ImmutableMatrix([slots[k] for k in ('plus','minus','x','y')]))
                    self.vectors[name] = value
                else:
                    self.vector(name)
        relations = {}
        for network in networks:
            for key, relation in network['metadata'].get('external_momentum_relation', {}).items():
                if key in relations and relations[key] != relation:
                    raise ValueError('Inconsistent saved external momentum relation: '+key)
                relations[key] = relation
        for key, relation in relations.items():
            routed=self.route(relation)
            if check_declared_momenta and key in declared and any(sp.expand(x)!=0 for x in self.vectors[key]-routed):
                raise ValueError('Declared external momentum violates saved conservation relation: '+key)
            self.vectors[key] = routed
        for state in states:
            self.vectors[state['momentum']] = sum((self.vector(p['momentum']) for p in state['partons']), sp.zeros(4,1))
        # Auxiliary polarization, daughter and reference vectors share the same
        # original YAML. Resolve dependencies, and reject cycles explicitly.
        definitions={item['id']:item for item in kin.get('vectors',[])}
        self.declared_auxiliary_vectors=set(definitions)
        if len(definitions)!=len(kin.get('vectors',[])):raise ValueError('Duplicate kinematics.vectors ID')
        pending=dict(definitions)
        while pending:
            ready=[]
            for name,item in pending.items():
                text=item.get('expression')
                dependencies={n.id for n in ast.walk(ast.parse(text,mode='eval')) if isinstance(n,ast.Name)} if text else set()
                if dependencies & pending.keys():continue
                if text is not None:value=self.read(text,vector=True)
                else:
                    components=item.get('components')
                    if not isinstance(components,list) or len(components)!=4:raise ValueError('Auxiliary vector needs four components or an expression: '+name)
                    value=sp.ImmutableMatrix([self.read(x) for x in components])
                    coordinates=item.get('coordinates',kin['coordinates'])
                    if coordinates=='light_cone':
                        slots=dict(zip(item.get('component_order',kin.get('component_order',['plus','minus','x','y'])),value))
                        value=algebra.FromLightCone(sp.ImmutableMatrix([slots[k] for k in ('plus','minus','x','y')]))
                    elif coordinates!='cartesian':raise ValueError('Unknown auxiliary vector coordinates: '+coordinates)
                if not isinstance(value,sp.MatrixBase) or value.shape!=(4,1):raise ValueError('Expected a four-vector: '+name)
                self.vectors[name]=value;self.vector_definitions.pop(name,None);ready.append(name)
            if not ready:raise ValueError('Cyclic auxiliary vector definitions: '+', '.join(pending))
            for name in ready:del pending[name]
        reference_bindings=[]
        for network in networks:
            for f in network['factors']:
                p = f.get('projector', {})
                if p.get('reference_vectors'):
                    from .reference_vectors import bind
                    reference_bindings.append(bind(self,p))
                for source, alias in p.get('symbol_aliases', {}).items():
                    if alias in self.vectors:continue
                    if source in ('n_plus', 'n_minus'):
                        sign = 1 if source == 'n_plus' else -1
                        self.vectors[alias] = sp.ImmutableMatrix([1,0,0,sign])/sp.sqrt(2)
                for name,arguments in p.get('distribution_arguments',{}).items():
                    function=sp.Function(name)(*(self.read(a) for a in arguments))
                    if name in self.names and self.names[name]!=function:
                        raise ValueError('Inconsistent saved DA argument binding: '+name)
                    self.names[name]=function
        self.conventions = dict(metric=list(METRIC), components='Cartesian (0,x,y,z)',
            transverse_indices=[1,2], n_plus='(1,0,0,1)/sqrt(2)', n_minus='(1,0,0,-1)/sqrt(2)',
            unspecified_vectors='independent symbolic components; no on-shell relations imposed',
            projected_spinors='CQ plus/minus spinors retained as labelled external states',
            approximations_applied=False,reference_vector_bindings=reference_bindings)

    def vector(self, name):
        if name not in self.vectors:
            self.vectors[name] = sp.ImmutableMatrix([sp.Symbol(name+'_'+str(i)) for i in range(4)])
            self.vector_definitions[name] = [str(x) for x in self.vectors[name]]
        return self.vectors[name]

    def route(self, route):
        return sum((sp.Rational(c)*self.vector(k) for k,c in route.items()), sp.zeros(4,1))

    def read(self, text, *, vector=False):
        if type(text) is int: return sp.Integer(text)
        if not isinstance(text, str): raise ValueError('Expected exact scalar expression')
        def has_vector(n):return any(isinstance(x,ast.Name) and x.id in self.vectors for x in ast.walk(n))
        def visit(n, vector=False):
            if isinstance(n, ast.Constant) and type(n.value) is int: return sp.Integer(n.value)
            if isinstance(n, ast.Name):
                if vector: return self.vector(n.id)
                return self.names.setdefault(n.id, sp.Symbol(n.id))
            if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub,ast.UAdd)):
                return (-1 if isinstance(n.op,ast.USub) else 1)*visit(n.operand, vector)
            if isinstance(n, ast.BinOp):
                if isinstance(n.op,(ast.Mult,ast.Div)) and vector:
                    a,b=visit(n.left,has_vector(n.left)),visit(n.right,has_vector(n.right))
                else:a,b=visit(n.left,vector),visit(n.right,vector)
                if isinstance(n.op,ast.Add): return a+b
                if isinstance(n.op,ast.Sub): return a-b
                if isinstance(n.op,ast.Mult): return a*b
                if isinstance(n.op,ast.Div): return a/b
                if isinstance(n.op,ast.Pow): return a**b
            if isinstance(n, ast.Call) and isinstance(n.func,ast.Name) and not n.keywords:
                key=n.func.id
                if key=='SP' and len(n.args)==2:
                    return algebra.MinkowskiDot(*(visit(a,True) for a in n.args))
                args=[visit(a) for a in n.args]
                if key=='conjugate' and len(args)==1: return conjugate(args[0])
                functions=dict(SCALAR_FUNCTIONS, sqrt=sp.sqrt, Sqrt=sp.sqrt, Exp=sp.exp)
                if key in functions: return functions[key](*args)
                if key.isidentifier(): return sp.Function(key)(*args)
            raise ValueError('Unsupported saved scalar expression: '+ast.dump(n))
        return visit(ast.parse(text.replace('^','**'),mode='eval').body,vector)

    def vector_tree(self,tree):
        from symbolic.lcda_cq import python_expression
        return self.read(python_expression(tree),vector=True)

    def epsilon_vector(self,a,b,c):
        """epsilon^{mu nu rho sigma} a_nu b_rho c_sigma; epsilon^{0123}=+1."""
        values=[sp.S.Zero]*4
        for indices in permutations(range(4)):
            mu,nu,rho,sigma=indices
            sign=(-1)**sum(indices[i]>indices[j] for i in range(4) for j in range(i+1,4))
            values[mu]+=sign*METRIC[nu]*METRIC[rho]*METRIC[sigma]*a[nu]*b[rho]*c[sigma]
        return sp.ImmutableMatrix(values)

    def binding(self, value):
        return self.route(value['vector']) if isinstance(value,dict) and 'vector' in value else self.read(value)

    def matrix(self, tree, projector=None, auxiliary=()):
        if not isinstance(tree,dict): return self.read(tree)
        op=tree.get('op')
        if op=='ChargeConjugationMatrix':return sp.I*algebra.GA(2)*algebra.GA(0)
        if op=='Symbol':
            name=tree['name']; aliases=(projector or {}).get('symbol_aliases',{})
            definitions=(projector or {}).get('matrix_definitions',{})
            if name in definitions:
                reduced=dict(projector,matrix_definitions={k:v for k,v in definitions.items() if k!=name})
                return self.matrix(definitions[name],reduced,auxiliary)
            original=next((k for k,v in aliases.items() if v==name),name)
            if original=='c': return sp.I*algebra.GA(2)*algebra.GA(0)
            if '_perp_' in original:
                if not auxiliary: raise ValueError('Unbound paired transverse index: '+name)
                mu=auxiliary[0]
                if original.startswith('gamma_perp_'): value=algebra.GA(mu)
                elif original.startswith('sigma_perp_perp_prime_'):
                    value=algebra.Sigma(mu,auxiliary[1])
                elif original.startswith(('sigma_perp_p_', 'sigma_perp_z_')):
                    source='p' if original.startswith('sigma_perp_p_') else 'z'
                    if source=='p':
                        keys=[k for k in aliases if k.startswith('p_') and not k.rsplit('_',1)[-1].isdigit()]
                        if len(keys)!=1: raise ValueError('Ambiguous CQ momentum for '+name)
                        source=keys[0]
                    slash=algebra.GS(self.vector(aliases.get(source,source)))
                    value=sp.I/2*(algebra.GA(mu)*slash-slash*algebra.GA(mu))
                else: raise ValueError('Unsupported CQ transverse matrix: '+original)
                if original.endswith('_lower'):
                    value*=sp.prod(METRIC[x] for x in auxiliary)
                return value
            if original in ('sigma_p_z','sigma_z_p'):
                keys=[k for k in aliases if k.startswith('p_') and not k.rsplit('_',1)[-1].isdigit()]
                if len(keys)!=1: raise ValueError('Ambiguous CQ momentum for '+name)
                a,b=(keys[0],'z') if original=='sigma_p_z' else ('z',keys[0])
                a,b=[algebra.GS(self.vector(aliases.get(k,k))) for k in (a,b)]
                return sp.I/2*(a*b-b*a)
            return self.read(name)
        if op=='Slash':
            node=tree['args'][0]
            return algebra.GS(self.vector_tree(node))
        if op=='EpsilonGamma':
            return algebra.GS(self.epsilon_vector(*(self.vector_tree(a) for a in tree['args'])))
        args=[self.matrix(a,projector,auxiliary) for a in tree.get('args',[])]
        if op=='Gamma' and len(args)==1:return algebra.GA(int(args[0]))
        if op=='Sigma' and len(args)==2:return algebra.Sigma(*(int(a) for a in args))
        if op=='Identity' and not args: return identity()
        if op=='Gamma5' and not args: return algebra.GA(5)
        if op=='Transpose' and len(args)==1: return algebra.DiracTranspose(args[0])
        if op=='Power' and len(args)==2: return args[0]**args[1]
        if op in ('Times','NCProduct'):
            out=sp.S.One
            for a in args:out=out*a
            return out
        if op=='Plus':
            out=args[0]
            for a in args[1:]:out+=a
            return out
        raise ValueError('Unsupported saved projector operation: '+str(op))


def monomials(tree):
    """Distribute bosonic sums, keeping their colour and Lorentz factors paired."""
    if isinstance(tree,dict) and tree.get('op')=='Plus':
        return [x for child in tree['args'] for x in monomials(child)]
    if isinstance(tree,dict) and tree.get('op')=='Times':
        return [dict(op='Times',args=list(xs)) for xs in product(*(monomials(a) for a in tree['args']))]
    return [tree]


def layout(network, selected):
    """Follow undirected spin-index edges; a backwards edge is a transpose."""
    edges={};endpoints={};adj=defaultdict(list)
    for f in network['factors']:
        ix=f['indices'];key=f['id']
        if 'so' in ix and 'si' in ix: edges[key]=(ix['so'],ix['si'])
        elif f['rule_id']=='baryon_projector':
            t=selected[key];slots=dict(zip(('alpha','beta','gamma'),('s0','s1','s2')))
            ext=key+'__external'
            if ext in network['indices']: raise ValueError('External spinor index collision')
            edges[key+'__M']=tuple(ix[slots[k]] for k in t['pair_order'])
            edges[key+'__E']=(ext,ix['s2']) if t['row_spinor'] else (ix['s2'],ext)
            endpoints[ext]=dict(state=f['bindings']['projector'],name=t['external_spinor'],row=t['row_spinor'])
    for key,ends in edges.items():
        for index in ends:adj[index].append(key)
    if any(len(es)!=(1 if i in endpoints else 2) for i,es in adj.items()):
        raise ValueError('Unpaired or multiply connected spin-index path')
    unused=set(edges)
    def walk(start):
        current=start;steps=[]
        while True:
            options=sorted(set(adj[current])&unused)
            if not options:break
            key=options[0];a,b=edges[key];transpose=current!=a
            unused.remove(key);steps.append((key,transpose));current=a if transpose else b
            if current==start or current in endpoints:break
        return steps,current
    pending=set(endpoints);chains=[];cycles=[]
    while pending:
        start=min(pending,key=lambda k:(not endpoints[k]['row'],k));steps,end=walk(start)
        if end==start or end not in pending:raise ValueError('Invalid open spinor endpoints')
        pending.remove(start);pending.remove(end)
        chains.append(dict(left=endpoints[start],right=endpoints[end],steps=steps))
    while unused:
        key=min(unused);start=edges[key][0];steps,end=walk(start)
        if end!=start:raise ValueError('Unclosed spinor cycle')
        cycles.append(steps)
    return dict(cycles=cycles,chains=chains)


def reduce_network(network, ctx, *, lcda_context=None, progress=None):
    """Enumerate CQ combinations, then contract and retain each row directly."""
    from .lcda_components import ComponentExpansion
    components = ComponentExpansion(network)
    lcda_context=lcda_context or ctx
    components.bind(lcda_context.read)
    results, cache = {}, {}
    for index, (key, selected) in enumerate(components.combinations()):
        if progress is not None:
            progress(index, len(components.inventory), key)
        results[key] = _reduce_network(selected, ctx, lcda_context, cache=cache)
    if progress is not None:
        progress(len(results), len(components.inventory), None)
    objects, record = components.finish(results)
    record['tensor_contraction'] = network
    return objects, record


def _normalization_factors(network, ctx, lcda_context):
    """Record saved scalar factors; colour is filled by the actual contraction."""
    def prefactor(tree, factor):
        if isinstance(tree, int):
            return sp.Integer(tree)
        if 'binding' in tree:
            value = factor['bindings'][tree['binding']]
            return sp.S.One if isinstance(value, dict) else ctx.read(value)
        if tree.get('op') == 'Symbol':
            return ctx.read(tree['name'])
        if tree.get('op') == 'Times':
            return sp.prod(prefactor(arg, factor) for arg in tree['args'])
        # Sums, momenta and Dirac/Lorentz/colour tensors stay in the hard rule.
        return sp.S.One

    projectors, rules, projector_values = [], [], {}
    for factor in network['factors']:
        if factor['rule_id'] in ('external_projector', 'baryon_projector'):
            p = factor['projector']
            norm = lcda_context.matrix(p['normalization'])
            amplitude = lcda_context.matrix(p.get('amplitude', 1))
            colour = lcda_context.read(p.get('color_normalization', p.get('color', {}).get('normalization', '1')))
            value = norm*amplitude*colour
            projector_values[factor['id']] = value
            projectors.append(dict(factor_id=factor['id'], state=p.get('state'),
                lcda_normalization=expression(norm), external_scalar=expression(amplitude),
                color_restoration=expression(colour), product=expression(value),
                color_convention=p.get('color_convention'), source=p.get('source')))
        else:
            value = prefactor(factor['expression'], factor)
            rules.append(dict(factor_id=factor['id'], rule_id=factor['rule_id'],
                role='weak_coefficient' if factor['id'] == 'weak_coefficient' else 'rule_prefactor',
                value=expression(value)))
    ledger = dict(schema='pqcd.normalization.v1', already_included=True,
        matrix_element=network['metadata'].get('matrix_element'),
        ordered_fermion_contraction=expression(sp.Integer(network['sign'])),
        graph_prefactor=expression(ctx.read(network['metadata'].get('graph_prefactor', '1'))),
        projector_factors=projectors, rule_factors=rules, color_branches=[])
    return ledger, projector_values


def _reduce_network(network, ctx, lcda_context, *, cache=None):
    """Reduce all supplied rules; external spinors remain independent symbols."""
    baryons=[f for f in network['factors'] if f['rule_id']=='baryon_projector']
    cache={} if cache is None else cache
    matrix_cache={};projector_cache=cache.setdefault('projectors',{})
    hard_cache=cache.setdefault('hard_matrices',{})
    open_coefficients={};open_descriptors={}
    if 'normalization' not in cache:
        cache['normalization'] = _normalization_factors(network, ctx, lcda_context)
    normalization, projector_values = cache['normalization']
    denominators=cache.get('denominators',[])
    for f in ([] if 'denominators' in cache else network['factors']):
        for node in _nodes(f['expression'],'FeynmanDenominator'):
            args=node['args'];bindings=f['bindings']
            def bound(n):return ctx.binding(bindings[n['binding']]) if isinstance(n,dict) and 'binding' in n else sp.Integer(n)
            momentum,mass,i0=map(bound,args)
            denominators.append(algebra.PropagatorDenominator(momentum,mass)+sp.I*i0)
    cache['denominators']=denominators
    choices=[monomials(f['expression']) for f in network['factors']]
    free_names=list(network['free_indices'])
    free_shape=[4 for _ in free_names]
    component_results={key:sp.S.Zero for key in product(range(4),repeat=len(free_names))};plans=[]
    def spinor(desc):
        name=desc['name'];symbols=[sp.Symbol(name+'__'+str(i)) for i in range(4)]
        ctx.spinors[name]=dict(row=desc['row'],components=[str(x) for x in symbols],state=desc['state'])
        return symbols
    for branch_id, selected_terms in enumerate(product(*(range(len(terms)) for terms in choices)), 1):
        expressions = [terms[index] for terms, index in zip(choices, selected_terms)]
        branch=deepcopy(network)
        for f,tree in zip(branch['factors'],expressions):
            f['expression']=tree
            if f['rule_id']=='four_gluon':f['rule_id']='expanded_boson_tensor'
        colors=cache.setdefault('colors',{})
        if branch_id not in colors:
            colors[branch_id]=color_factor(branch)
            normalization['color_branches'].append(dict(branch_id=branch_id,
                color_factor=expression(ctx.read(str(colors[branch_id]))), zero=colors[branch_id] == 0,
                rule_terms={factor['id']:dict(term=index+1, expression=deepcopy(tree))
                    for factor, terms, index, tree in zip(network['factors'], choices, selected_terms, expressions)
                    if len(terms) > 1}))
        colour=colors[branch_id]
        if colour==0:continue
        colour=ctx.read(str(colour))
        u=Union(k for k,t in branch['indices'].items() if t=='lorentz');metrics=[]
        for f in branch['factors']:
            for node in _nodes(f['expression'],'Metric'):
                a,b=[f['indices'][n['index']] for n in node['args']];u.join(a,b);metrics.append(a)
        labels=list(dict.fromkeys(u.root(k) for k,t in branch['indices'].items() if t=='lorentz'))
        hard={f['id']:f for f in branch['factors'] if 'so' in f['indices'] and 'si' in f['indices']}
        scalar_cache={}
        def arguments(node,f,assignment):
            if isinstance(node,dict) and 'index' in node:return assignment[u.root(f['indices'][node['index']])]
            if isinstance(node,dict) and 'binding' in node:return ctx.binding(f['bindings'][node['binding']])
            return sp.Integer(node)
        def matrix(f,assignment):
            key=(branch_id,f['id'],tuple(assignment[u.root(v)] for k,v in f['indices'].items() if branch['indices'][v]=='lorentz'))
            storage=matrix_cache if f['rule_id']=='external_projector' else hard_cache
            if key in storage:return storage[key]
            if f['rule_id']=='external_projector':
                value=lcda_context.matrix(f['projector']['matrix'],f['projector'])
            else:
                nodes=[n for op in MATRIX_NODES for n in _nodes(f['expression'],op)]
                if len(nodes)!=1:raise ValueError('Expected one ordered Dirac factor at '+f['id'])
                n=nodes[0];op=n['op']
                # Spinor positions are supplied by the graph path, not summed here.
                a=[arguments(x,f,assignment) for x in n['args'] if not (isinstance(x,dict) and 'index' in x and branch['indices'][f['indices'][x['index']]]=='spinor')]
                if op=='Gamma':value=algebra.GA(int(a[0]))
                elif op=='Gamma5':value=algebra.GA(5)
                elif op=='Identity':value=identity()
                elif op=='AxialGamma':value=algebra.GA(int(a[0]))*algebra.GA(5)
                elif op=='ChiralGamma':value=algebra.GA(int(a[0]))*(identity()+a[1]*algebra.GA(5))*(METRIC[int(a[0])] if int(a[2]) else 1)
                elif op=='Sigma':value=algebra.Sigma(int(a[0]),int(a[1]))
                elif op=='SigmaGamma5':value=algebra.Sigma(int(a[0]),int(a[1]))*algebra.GA(5)
                elif op=='ChiralSigma':value=algebra.Sigma(int(a[0]),int(a[1]))*(identity()+a[2]*algebra.GA(5))
                elif op=='DiracNumerator':value=algebra.QuarkNumerator(a[0],a[1])
                elif op=='DipoleMatrix':
                    p,mu,chi=a;mu=int(mu)
                    value=sum((-2*sp.I*METRIC[nu]*p[nu]*algebra.Sigma(nu,mu) for nu in range(4)),0*identity())*(identity()+chi*algebra.GA(5))
                else:raise ValueError('Unsupported Dirac node: '+op)
            storage[key]=value
            return value
        def scalar(tree,f,assignment):
            if isinstance(tree,int):return sp.Integer(tree)
            if 'binding' in tree:return ctx.binding(f['bindings'][tree['binding']])
            op=tree.get('op')
            if op in MATRIX_NODES|COLOR_NODES|{'Metric','FeynmanDenominator'}:return sp.S.One
            if op=='ExternalProjector' or op=='BaryonProjector':
                return projector_values[f['id']]
            if op=='Symbol':return ctx.read(tree['name'])
            if op=='MomentumComponent':
                a=[arguments(n,f,assignment) for n in tree['args']];return a[0][int(a[1])]
            if op=='ExternalPolarization':
                a=[ctx.vector(f['bindings'][tree['args'][0]['binding']]),
                   *[arguments(n,f,assignment) for n in tree['args'][1:]]];v=a[0][int(a[1])]
                return METRIC[int(a[1])]*(conjugate(v) if int(a[2]) else v)
            args=[scalar(n,f,assignment) for n in tree.get('args',[])]
            if op=='Times':return sp.prod(args)
            if op=='Plus':return sum(args)
            if op=='Power':return args[0]**args[1]
            raise ValueError('Unsupported scalar/boson rule node: '+str(op)+' at '+f['id'])
        def scalar_weight(f,assignment):
            key=(f['id'],tuple(assignment[u.root(v)] for v in f['indices'].values()
                               if branch['indices'][v]=='lorentz'))
            if key not in scalar_cache:scalar_cache[key]=scalar(f['expression'],f,assignment)
            return scalar_cache[key]
        # Pair M_i and E_i before either the CQ term or shared transverse sum.
        for terms in product(*(f['projector']['matrix']['terms'] for f in baryons)):
            selected={f['id']:t for f,t in zip(baryons,terms)}
            paths=layout(branch,selected)
            if not plans:plans.append(paths)
            for auxiliaries in product(*(list(product((1,2),repeat=t['auxiliary_rank'])) for t in terms)):
                extra={}
                for f,t,aux in zip(baryons,terms,auxiliaries):
                    key=(f['id'],t['label'],aux)
                    if key not in projector_cache:
                        projector_cache[key]=(lcda_context.matrix(t['pair'],f['projector'],aux),lcda_context.matrix(t['external_matrix'],f['projector'],aux))
                    extra[f['id']+'__M'],extra[f['id']+'__E']=projector_cache[key]
                for values in product(range(4),repeat=len(labels)):
                    assignment=dict(zip(labels,values))
                    component=tuple(assignment[u.root(k)] for k in free_names)
                    weight=colour*network['sign']*ctx.read(network['metadata'].get('graph_prefactor','1'))
                    weight*=sp.prod(METRIC[assignment[u.root(k)]] for k in metrics)
                    for f in branch['factors']:weight*=scalar_weight(f,assignment)
                    if weight==0:continue
                    def chain(steps):
                        out=identity()
                        for key,transposed in steps:
                            m=extra[key] if key in extra else matrix(hard[key],assignment)
                            out=out*(algebra.DiracTranspose(m) if transposed else m)
                        return out
                    for cycle in paths['cycles']:weight*=algebra.DiracTrace(chain(cycle),form='raw')
                    if weight==0:continue
                    if not paths['chains']:
                        component_results[component]+=weight;continue
                    # One coefficient tensor per independent set of external
                    # spinors; no sum over physical spins is performed.
                    if len(paths['chains'])!=1:
                        for c in paths['chains']:
                            m=reduced_matrix(chain(c['steps']))
                            a,b=spinor(c['left']),spinor(c['right'])
                            weight*=sum(a[i]*m[i,j]*b[j] for i,j in product(range(4),repeat=2))
                        component_results[component]+=weight
                        continue
                    c=paths['chains'][0];key=(component,c['left']['name'],c['right']['name'])
                    m=chain(c['steps'])
                    open_coefficients[key]=open_coefficients[key]+weight*m if key in open_coefficients else weight*m
                    open_descriptors[key]=(c['left'],c['right'])
    denominator=sp.prod(denominators)
    component_results={key:value/denominator for key,value in component_results.items()}
    open_objects={};open_records={}
    for number,(key,coefficient) in enumerate(open_coefficients.items(),1):
        coefficient=reduced_matrix(coefficient)/denominator
        if hasattr(coefficient,'doit'):coefficient=coefficient.doit()
        left,right=open_descriptors[key]
        a,b=spinor(left),spinor(right)
        component_results[key[0]]+=sum(a[i]*coefficient[i,j]*b[j] for i,j in product(range(4),repeat=2))
        name='chain_'+str(number);open_objects[name]=coefficient
        open_records[name]=dict(left=left,right=right,coefficient=None,
                               free_component=list(key[0]))
    scalar_result=(sp.ImmutableMatrix(4**max(1,len(free_names)-1),1 if len(free_names)==1 else 4,
                     list(component_results.values())) if free_names else component_results[()])
    if hasattr(scalar_result,'doit'):scalar_result=scalar_result.doit()
    return dict(expression=scalar_result,denominators=denominators,open_spinor_coefficients=open_objects),dict(
        matrix_order=plans[0] if plans else {},open_spinor_chains=open_records,
        free_indices=free_names,free_shape=free_shape,
        external_spinors=deepcopy(ctx.spinors),normalization=normalization,
        internal_momenta=network['metadata'].get('internal_momenta',{}),
        routing_residuals=network['metadata'].get('routing_residuals',{}),
        reduction_conventions=ctx.conventions,formal_vector_components=deepcopy(ctx.vector_definitions),
        tensor_contraction=network)


def reduce_artifact(plan, payload, objects, *, progress=None, sink=None):
    from .spectator_projection import select, apply_hard_projection
    from .hard_tensor_reuse import HardTensorReuse
    entries=[];output={};jobs=[];reuse=HardTensorReuse(storage=sink)
    with algebra.AlgebraBackend(payload['algebra_backend']):
        # Inventory all independent ordered hard tensors before contracting any
        # LCDA combination. The low-level _reduce_network stays unchanged.
        for entry in payload['amplitudes']:
            gid=entry['graph_id'];network=objects[gid]['expression']
            if network!=entry['expression']:raise ValueError('Saved tensor objects disagree at '+gid)
            try:
                from .flavor_components import effective_plan
                branch_plan=effective_plan(plan,network)
                ctx=Context(branch_plan,[network],check_declared_momenta=False)
                lcda_context=ctx
                projection=select(branch_plan,network,ctx)
                if projection['applied']:
                    ctx=Context(branch_plan,[network],check_declared_momenta=False)
                    apply_hard_projection(ctx,projection)
                    ctx.conventions.update(approximations_applied=True,
                        spectator_light_cone_projection=projection['operation'],
                        projection_scope='hard kernel only; all LCDA bindings unchanged')
                jobs.append((network,projection,reuse.prepare(network,ctx,lcda_context)))
            except (ValueError,TypeError,KeyError) as exc:raise ValueError('Graph '+gid+': '+str(exc)) from exc
        for graph_index,(network,projection,job) in enumerate(jobs):
            gid=network['metadata']['graph_id']
            try:
                def component_progress(completed,total,component):
                    if progress is not None:
                        progress(graph_index,len(jobs),gid,completed,total,component)
                obj,record=reuse.reduce(job,progress=component_progress)
                record['spectator_projection']=projection
                if network['metadata'].get('pqcd_reduction'):
                    record['pqcd_reduction']=deepcopy(network['metadata']['pqcd_reduction'])
                if network['metadata'].get('flavor_component'):
                    record['flavor_component']=deepcopy(network['metadata']['flavor_component'])
            except (ValueError,TypeError,KeyError) as exc:raise ValueError('Graph '+gid+': '+str(exc)) from exc
            entry=dict(record,graph_id=gid,
                                expression=dict(representation='lcda_component_sum',component_ids=list(obj['lcda_components'])),
                                denominators=[expression(d) for d in obj['denominators']])
            if sink is None:
                entries.append(entry)
                output[gid]=obj
            else:
                sink.graph(gid,entry,obj,job)
                reuse.release(job)
    if progress is not None:
        progress(len(jobs),len(jobs),None,0,0,None)
    return dict(status='generated',representation='momentum_space_amplitudes',
                algebra_backend=payload['algebra_backend'],input_hashes=payload['input_hashes'],
                hard_tensor_reuse=reuse.summary(),amplitudes=entries),output
