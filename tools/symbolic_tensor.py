"""Symbolic Dirac cycles and exact fundamental color contractions for rule tensors.

This is a reduction of the same indexed network, with no topology-specific trace.
The unreduced finite-sum representation covers rules outside this reduction.
"""
from copy import deepcopy
from fractions import Fraction
from itertools import product, permutations
from .feynman_rules import get_rules
from .tensor_amplitude import factor,assemble,spin_cycles,pairing_sign


class Union:
    def __init__(self,items=()):self.parent={x:x for x in items}
    def root(self,x):
        self.parent.setdefault(x,x)
        if self.parent[x]!=x:self.parent[x]=self.root(self.parent[x])
        return self.parent[x]
    def join(self,a,b):self.parent[self.root(a)]=self.root(b)


def _nodes(tree,op):
    if not isinstance(tree,dict):return []
    result=[tree] if tree.get('op')==op else []
    for child in tree.get('args',[]):result+=_nodes(child,op)
    return result


def color_factor(network):
    """Exact SU(N=3) singlet contractions using the fundamental Fierz identity."""
    color=[k for k,v in network['indices'].items() if v=='fundamental']
    u=Union(color);adj=Union();generators=[];epsilons=[];structures=[]
    for item in network['factors']:
        expression=item['expression'];indices=item['indices']
        def idx(n):return indices[n['index']]
        if item['rule_id']=='four_gluon':raise ValueError('Four-gluon colour and Lorentz terms must be kept paired')
        for n in _nodes(expression,'StructureConstant'):structures.append(tuple(map(idx,n['args'])))
        for n in _nodes(expression,'ColorDelta'):u.join(*map(idx,n['args']))
        if item['rule_id']=='external_projector':u.join(indices['co'],indices['ci'])
        if item['rule_id']=='baryon_projector':epsilons.append([indices['c'+str(i)] for i in range(3)])
        for n in _nodes(expression,'AdjointDelta'):adj.join(*map(idx,n['args']))
        for n in _nodes(expression,'Generator'):generators.append(tuple(map(idx,n['args'])))
    if structures:
        # f^{abc}=-2i[Tr(Ta Tb Tc)-Tr(Tb Ta Tc)]. Expand only colour,
        # retaining its exact imaginary phase, then use fundamental Fierz.
        from symbolic.engine_api import scalar as sp
        total=0
        for choices in product((0,1),repeat=len(structures)):
            fs=[];coefficient=sp.Integer(1)
            for j,((a,b,c),swap) in enumerate(zip(structures,choices)):
                if swap:a,b=b,a
                coefficient*=2*sp.I if swap else -2*sp.I
                ix=['__f'+str(j)+'_'+str(i) for i in range(3)]
                for i,adjoint in enumerate((a,b,c)):
                    fs.append(dict(id='structure_'+str(j)+'_'+str(i),rule_id='colour_expansion',
                        indices=dict(a=adjoint,i=ix[i],j=ix[(i+1)%3]),
                        expression={'op':'Generator','args':[{'index':s} for s in ('a','i','j')]}))
            for item in network['factors']:
                f=deepcopy(item)
                def remove(n):
                    if not isinstance(n,dict):return n
                    if n.get('op')=='StructureConstant':return 1
                    return dict(n, args=[remove(a) for a in n['args']]) if 'args' in n else n
                f['expression']=remove(f['expression']);fs.append(f)
            indices=dict(network['indices'])
            indices.update({k:'fundamental' for f in fs if f['rule_id']=='colour_expansion' for k in (f['indices']['i'],f['indices']['j'])})
            child=color_factor(dict(network,factors=fs,indices=indices))
            if isinstance(child,Fraction):child=sp.Rational(child.numerator,child.denominator)
            total+=coefficient*child
        return sp.simplify(total)
    groups={}
    for a,i,j in generators:groups.setdefault(adj.root(a),[]).append((i,j))
    for entries in groups.values():
        if len(entries)!=2:raise ValueError('Unpaired adjoint generator index')
    pairs=list(groups.values())
    def reduce(index,union):
        if index==len(pairs):return Fraction(3**len({union.root(k) for k in color}))
        (i,j),(k,l)=pairs[index]
        a,b=deepcopy(union),deepcopy(union)
        a.join(i,l);a.join(j,k);b.join(i,j);b.join(k,l)
        return Fraction(1,2)*(reduce(index+1,a)-Fraction(1,3)*reduce(index+1,b))
    if len(epsilons)%2:raise ValueError('A colour singlet needs paired epsilon tensors')
    from .baryon_projector import epsilon
    def determinants(index,union):
        if index==len(epsilons):return reduce(0,union)
        a,b=epsilons[index:index+2];total=Fraction(0)
        for perm in permutations(range(3)):
            term=deepcopy(union)
            for i,j in enumerate(perm):term.join(a[i],b[j])
            total+=epsilon(perm)*determinants(index+2,term)
        return total
    return determinants(0,u)


def from_graph(graph,projectors):
    """Normalize existing indexed graphs to the generic factor network."""
    factors=[];word=[];barred=set();pairs=[]
    for vertex in graph['vertices']:
        rule=vertex['rule_id'];indices=dict(vertex['indices'])
        if rule=='external_projector':
            # Historical documents name projector slots conjugate to field slots.
            indices={k:indices[{'so':'si','si':'so','co':'ci','ci':'co'}[k]] for k in ('so','si','co','ci')}
        factors.append(factor(rule,vertex['id'],indices,vertex.get('bindings'),projector=projectors.get(vertex['id'])))
        bound=projectors.get(vertex['id'],{}).get('field_binding')
        order=tuple(s['field']=='bar_q' for s in bound['field_slots']) if bound else (True,False)
        for bar in order:
            key=(vertex['id'],bar);word.append(key)
            if bar:barred.add(key)
    for edge in graph['edges']:
        if edge.get('fermion_flow') in ('from_to','to_from'):
            forward=edge['fermion_flow']=='from_to'
            pairs.append(((edge['from'],forward),(edge['to'],not forward)))
        if edge['kind']=='internal':
            bindings=dict(edge['bindings'],momentum={'vector':edge['momentum']});bindings['i0']='epsilon'
            factors.append(factor(edge['rule_id'],edge['id'],edge['indices'],bindings))
    return assemble(factors,free_indices=graph.get('free_indices',{}),sign=pairing_sign(word,pairs,barred),metadata={'graph_id':graph['id']})


def stripped_phase(rule,scalar):
    """Extract scalar vertex/propagator phases, leaving numerator tensors aside."""
    def read(n):
        if isinstance(n,int):return scalar.Integer(n)
        op=n['op']
        if op=='Symbol':return scalar.I if n['name']=='I' else scalar.Symbol(n['name'])
        if op=='Times':
            out=scalar.S.One
            for a in n['args']:out*=read(a)
            return out
        # Tensor values and propagator denominators are contracted separately.
        return scalar.S.One
    return read(rule['expression'])


def normalization(graph,definitions,network):
    from symbolic.engine_api import scalar as sp
    rules=get_rules()['rules'];phase=sp.S.One
    for item in network['factors']:phase*=stripped_phase(rules[item['rule_id']],sp)
    phase=phase.subs({sp.Symbol('gs'):definitions.coupling})
    c=color_factor(network);c=sp.Rational(c.numerator,c.denominator)
    norm=sp.prod(definitions.expr.matrix(p['normalization']) for p in definitions.projectors)
    for p in definitions.projectors:
        if p.get('color') is not None:norm*=definitions.expr.read(p['color']['normalization'])
    ledger={'ordered_fermion_contraction':sp.Integer(network['sign']),'rule_phases_and_couplings':phase,
            'projector_normalizations':norm,'color_trace':c}
    return ledger,sp.simplify(sp.prod(ledger.values()))


def spin_trace(network,*,matrices,momenta,masses,epsilon):
    """Sum tensor Lorentz slots and trace graph-derived matrix cycles."""
    from symbolic.engine_api import scalar as sp,algebra
    identity=algebra.Identity() if callable(getattr(algebra,'UU',None)) else algebra.UU
    cycles=spin_cycles(network);by_id={f['id']:f for f in network['factors']}
    lorentz=Union(k for k,v in network['indices'].items() if v=='lorentz');metric_terms=[]
    for f in network['factors']:
        for n in _nodes(f['expression'],'Metric'):
            a,b=[f['indices'][v['index']] for v in n['args']];lorentz.join(a,b);metric_terms.append((a,b))
    labels=list(dict.fromkeys(lorentz.root(k) for k,v in network['indices'].items() if v=='lorentz'))
    free=list(network['free_indices']);summed=[k for k in labels if k not in free]
    metric=[1,-1,-1,-1]
    def vector(binding):return sum((sp.Rational(c)*momenta[k] for k,c in binding['vector'].items()),sp.zeros(4,1)).applyfunc(sp.expand)
    def matrix(f,assignment):
        rule=f['rule_id'];indices=f['indices']
        def gamma(slot):return algebra.GA(assignment[lorentz.root(indices[slot])])
        if rule=='external_projector':return matrices[f['id']]
        if rule=='quark_propagator':return algebra.QuarkNumerator(vector(f['bindings']['momentum']),masses[f['bindings']['mass']])
        if rule in ('quark_gluon','quark_photon','lepton_photon','vector_current'):return gamma('mu')
        if rule=='axial_current':return gamma('mu')*algebra.GA(5)
        if rule=='pseudoscalar_current':return algebra.GA(5)
        if rule=='scalar_current':return identity
        if rule=='tensor_current':return algebra.Sigma(assignment[indices['mu']],assignment[indices['nu']])
        raise ValueError('Use indexed representation for matrix rule '+rule)
    def component(free_values):
        base=dict(zip(free,free_values));total=sp.S.Zero
        for choice in product(range(4),repeat=len(summed)):
            assignment=dict(base,**dict(zip(summed,choice)));weight=1
            for a,b in metric_terms:weight*=metric[assignment[lorentz.root(a)]]
            term=sp.Integer(weight)
            for cycle in cycles:
                chain=identity
                for identifier in cycle:chain=chain*matrix(by_id[identifier],assignment)
                term*=algebra.DiracTrace(chain,form='raw')
            total+=term
        return sp.expand(total)
    if len(free)==1:raw=sp.ImmutableMatrix([component([mu]) for mu in range(4)])
    elif len(free)==2:raw=sp.ImmutableMatrix(4,4,lambda mu,nu:component([mu,nu]))
    elif not free:raw=component([])
    else:raise ValueError('Keep rank>2 amplitudes in the indexed representation')
    return raw,cycles
