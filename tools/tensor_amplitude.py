"""Rule-driven finite tensor contractions, independent of decay/channel names.

A network is an exact indexed momentum-space amplitude, not a graph template.
Index sums are kept unexpanded at construction. evaluate() contracts all of
its supplied tensors, useful for independent component checks before algebra.
"""
from collections import Counter
from copy import deepcopy
from functools import lru_cache
from itertools import product
import ast
import math

DIMENSIONS = {'spinor': 4, 'fundamental': 3, 'adjoint': 8, 'lorentz': 4}


def pairing_sign(word, pairs, barred):
    if len(word) != len(set(word)):
        raise ValueError('Duplicate fermion field slot')
    positions = {v:i for i,v in enumerate(word)}
    if Counter(v for pair in pairs for v in pair) != Counter(word):
        raise ValueError('Fermion contractions must cover every field exactly once')
    remaining = list(word); sign = 1
    for a,b in pairs:
        if (a in barred) == (b in barred):
            raise ValueError('A fermion contraction needs one barred field')
        if positions[a] > positions[b]: a,b=b,a
        sign *= (-1)**(remaining.index(b)-remaining.index(a)-1)
        if a in barred: sign *= -1
        remaining.remove(a);remaining.remove(b)
    return sign


def factor(rule_id, identifier, indices, bindings=None, *, projector=None, rule=None):
    from .feynman_rules import get_rules
    registry=get_rules()['rules']
    if rule is None:
        if rule_id not in registry: raise ValueError('Unknown Feynman rule: '+rule_id)
        rule=registry[rule_id]
    expected=set(rule['indices'])-set(rule.get('local_indices',[]))
    if set(indices)!=expected: raise ValueError('Wrong index slots for '+rule_id)
    bindings=deepcopy(bindings or {})
    if set(bindings)!=set(rule['bindings']): raise ValueError('Wrong bindings for '+rule_id)
    indices=dict(indices)
    for name in rule.get('local_indices',[]): indices[name]=identifier+'__'+name
    return dict(id=identifier,rule_id=rule_id,indices=indices,
                index_types={indices[k]:v for k,v in rule['indices'].items()},
                bindings=bindings,expression=deepcopy(rule['expression']),
                local_indices=[indices[k] for k in rule.get('local_indices',[])],
                **({'projector':deepcopy(projector)} if projector is not None else {}))


def custom_factor(identifier, indices, index_types, expression, bindings=None):
    return dict(id=identifier,rule_id='hamiltonian_tensor',indices=indices,
                index_types={indices[k]:index_types[k] for k in indices},
                expression=expression,bindings=bindings or {},local_indices=[])


def assemble(factors, *, free_indices=None, sign=1, metadata=None):
    """Validate all slots then form the finite Einstein sum of bound rules."""
    free_indices=free_indices or {};types={};counts=Counter();ids=set()
    for item in factors:
        if item['id'] in ids: raise ValueError('Duplicate tensor factor ID')
        ids.add(item['id'])
        # Local dummies are scoped to the single rule expression, not its ports.
        for index,kind in item['index_types'].items():
            if kind not in DIMENSIONS: raise ValueError('Unknown tensor index type')
            if index in types and types[index]!=kind:raise ValueError('Incompatible index types: '+index)
            types[index]=kind
        for index in item['indices'].values():
            if index not in item['local_indices']:counts[index]+=1
    for index,kind in free_indices.items():
        if types.get(index)!=kind:raise ValueError('Free tensor index type mismatch')
    for index,count in counts.items():
        if count != (1 if index in free_indices else 2):
            raise ValueError('Unpaired or multiply bound tensor index: '+index)
    if not set(free_indices)<=set(counts):raise ValueError('Missing free tensor index')
    return dict(schema='pqcd.tensor_amplitude.v1',factors=deepcopy(factors),sign=sign,
                indices=types,free_indices=dict(free_indices),
                summed_indices={k:DIMENSIONS[types[k]] for k in counts if k not in free_indices},
                expression=dict(op='FiniteEinsteinSum',product=[f['id'] for f in factors],
                                free=list(free_indices)),metadata=metadata or {})


@lru_cache(maxsize=1)
def component_tables():
    import numpy as np
    # Dirac representation; gamma5=i gamma0 gamma1 gamma2 gamma3.
    z=np.zeros((2,2),complex);eye=np.eye(2)
    pauli=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    gamma=[np.diag([1,1,-1,-1]).astype(complex)]
    gamma += [np.block([[z,s],[-s,z]]) for s in pauli]
    gamma=np.array(gamma);g5=1j*gamma[0]@gamma[1]@gamma[2]@gamma[3]
    generators=[]
    for a in range(3):
        for b in range(a+1,3):
            t=np.zeros((3,3),complex);t[a,b]=t[b,a]=.5;generators.append(t)
            t=np.zeros((3,3),complex);t[a,b]=-.5j;t[b,a]=.5j;generators.append(t)
    generators += [np.diag([1,-1,0])/2,np.diag([1,1,-2])/(2*math.sqrt(3))]
    generators=np.array(generators)
    structure=np.array([[[(-2j*np.trace((a@b-b@a)@c)).real for c in generators] for b in generators] for a in generators])
    return gamma,g5,generators,structure


def arithmetic(text, values):
    """Read short scalar data without eval, attribute access or executable calls."""
    if isinstance(text,(int,float,complex)):return text
    def read(n):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):return n.value
        if isinstance(n,ast.Name):
            if n.id=='I':return 1j
            if n.id in ('Pi','pi'):return math.pi
            if n.id not in values:raise ValueError('Missing scalar/vector input: '+n.id)
            return values[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.USub,ast.UAdd)):
            v=read(n.operand);return -v if isinstance(n.op,ast.USub) else v
        if isinstance(n,ast.BinOp):
            a,b=read(n.left),read(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
            if isinstance(n.op,ast.Pow):return a**b
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=='SP' and len(n.args)==2 and not n.keywords:
            a,b=map(read,n.args);return a[0]*b[0]-sum(a[i]*b[i] for i in range(1,4))
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and not n.keywords and len(n.args)==1:
            v=read(n.args[0])
            if n.func.id in ('Sqrt','sqrt'):return complex(v)**.5
            if n.func.id in ('Exp','exp'):
                import cmath
                return cmath.exp(v)
            if n.func.id=='conjugate':return complex(v).conjugate()
        raise ValueError('Unsupported scalar expression')
    if not isinstance(text,str) or len(text)>16000:raise ValueError('Invalid scalar binding')
    return read(ast.parse(text,mode='eval').body)


def projector_matrix(tree,values):
    import numpy as np
    gamma,g5,_,_=component_tables();metric=np.array([1,-1,-1,-1])
    def read(n):
        if isinstance(n,(int,float)):return n
        if isinstance(n,str):return arithmetic(n,values)
        op=n['op']
        if op=='ChargeConjugationMatrix':return 1j*gamma[2]@gamma[0]
        if op=='LCDAPlaceholder':return np.asarray(arithmetic(n['name'],values),complex)
        if op=='Symbol' and n['name']=='c' and 'c' not in values:return 1j*gamma[2]@gamma[0]
        if op=='Symbol':return arithmetic(n['name'],values)
        args=[read(a) for a in n.get('args',[])]
        if op=='Identity':return np.eye(4)
        if op=='Gamma5':return g5
        if op=='Slash':return np.einsum('m,m,mij->ij',args[0],metric,gamma)
        if op=='Gamma':return gamma[int(args[0])]
        if op=='Transpose':return np.swapaxes(args[0],-2,-1)
        if op=='Plus':return sum(args)
        if op=='Power':return args[0]**args[1]
        if op in ('Times','NCProduct'):
            out=args[0]
            for a in args[1:]:out=out@a if np.ndim(out)>=2 and np.ndim(a)>=2 else out*a
            return out
        if op in ('Sqrt','Exp'):
            import cmath
            return cmath.sqrt(args[0]) if op=='Sqrt' else cmath.exp(args[0])
        raise ValueError('Unsupported projector operation: '+op)
    return read(tree)


def _binding(value,values):
    import numpy as np
    if isinstance(value,dict) and 'vector' in value:
        return sum((float(c)*np.asarray(values[k],complex) for k,c in value['vector'].items()),np.zeros(4,complex))
    return arithmetic(value,values)


def evaluate(network, values, *, factor_overrides=None):
    """Contract a bound rule network with explicit 4D and SU(3) components.

    This is a fixed-input algebra check, not a pQCD convolution/integration.
    Optional overrides let tests independently specify arbitrary external tensors.
    """
    import numpy as np
    gamma,g5,generators,structure=component_tables();metric=[1,-1,-1,-1]
    values=dict(values)
    metadata=network.get('metadata',{})
    kin=metadata.get('external_kinematics',{})
    for state in kin.get('states',[]):
        for parton in state['partons']:
            if 'components' in parton and parton['momentum'] not in values:
                components=[arithmetic(x,values) for x in parton['components']]
                if kin.get('coordinates')=='light_cone':
                    order=kin.get('component_order',['plus','minus','x','y'])
                    c=dict(zip(order,components));components=[(c['plus']+c['minus'])/math.sqrt(2),c['x'],c['y'],(c['plus']-c['minus'])/math.sqrt(2)]
                values[parton['momentum']]=np.asarray(components,complex)
    for key,relation in metadata.get('external_momentum_relation',{}).items():
        if all(k in values for k in relation):
            actual=sum((float(c)*np.asarray(values[k],complex) for k,c in relation.items()),np.zeros(4,complex))
            if key in values and not np.allclose(values[key],actual):raise ValueError('External momentum conservation violated')
            values[key]=actual
    for state in metadata.get('external_kinematics',{}).get('states',[]):
        momenta=[p['momentum'] for p in state['partons']]
        if all(k in values for k in momenta):
            actual=sum((np.asarray(values[k],complex) for k in momenta),np.zeros(4,complex))
            key=state['momentum']
            if key in values and not np.allclose(values[key],actual):raise ValueError('Hadron momentum differs from its constituents')
            values[key]=actual
    overrides=factor_overrides or {};operands=[];labels={k:i for i,k in enumerate(network['indices'])}
    if len(labels)>52:raise ValueError('Component check exceeds NumPy index-label capacity')
    for f in network['factors']:
        names=list(dict.fromkeys(v for v in f['indices'].values() if v not in f['local_indices']))
        if f['id'] in overrides:
            tensor=np.asarray(overrides[f['id']],complex)
            shape=tuple(DIMENSIONS[network['indices'][n]] for n in names)
            if tensor.shape!=shape:raise ValueError('Wrong override tensor shape')
            operands.extend([tensor,[labels[k] for k in names]])
        else:
            bound={k:_binding(v,values) for k,v in f['bindings'].items() if k!='projector'}
            if f.get('projector') is not None:
                p=f['projector']
                norm=projector_matrix(p['normalization'],values) if isinstance(p['normalization'],dict) else arithmetic(p['normalization'],values)
                amplitude=projector_matrix(p['amplitude'],values) if 'amplitude' in p else 1
                if p.get('kind')=='baryon':
                    from .baryon_projector import spin_tensor
                    if p.get('matrix_element') and complex(values.get('nc',3)) != 3:
                        raise ValueError('Three-quark epsilon projectors require Nc=3')
                    matrix=spin_tensor(p,values)
                else:matrix=projector_matrix(p['matrix'],values)
                bound['projector']=norm*amplitude*matrix
                bound['projector']*=arithmetic(p.get('color_normalization',p.get('color',{}).get('normalization','1')),values)
            def entry(node,assignment):
                if isinstance(node,(int,float)):return node
                if 'index' in node:return assignment[f['indices'][node['index']]]
                if 'binding' in node:return bound[node['binding']]
                op=node['op']
                if op=='Symbol':return arithmetic(node['name'],values)
                a=[entry(x,assignment) for x in node.get('args',[])]
                if op=='Times':return math.prod(a)
                if op=='Plus':return sum(a)
                if op=='Power':return a[0]**a[1]
                if op=='Gamma':return gamma[tuple(a)]
                if op=='ChiralGamma':return (gamma[a[0]]@(np.eye(4)+a[3]*g5))[a[1],a[2]]* (metric[a[0]] if a[4] else 1)
                if op=='Gamma5':return g5[tuple(a)]
                if op=='AxialGamma':return (gamma[a[0]]@g5)[a[1],a[2]]
                if op=='Identity':return int(a[0]==a[1])
                if op=='Sigma':return (.5j*(gamma[a[0]]@gamma[a[1]]-gamma[a[1]]@gamma[a[0]]))[a[2],a[3]]
                if op=='SigmaGamma5':return (.5j*(gamma[a[0]]@gamma[a[1]]-gamma[a[1]]@gamma[a[0]])@g5)[a[2],a[3]]
                if op=='ChiralSigma':return (.5j*(gamma[a[0]]@gamma[a[1]]-gamma[a[1]]@gamma[a[0]])@(np.eye(4)+a[4]*g5))[a[2],a[3]]
                if op=='DipoleMatrix':
                    p,mu,so,si,chi=a
                    sigma=sum(metric[nu]*p[nu]*.5j*(gamma[nu]@gamma[mu]-gamma[mu]@gamma[nu]) for nu in range(4))
                    return (-2j*sigma@(np.eye(4)+chi*g5))[so,si]
                if op=='ExternalPolarization':
                    eps,mu,outgoing=a
                    return metric[mu]*(np.conjugate(eps[mu]) if outgoing else eps[mu])
                if op in ('ColorDelta','AdjointDelta'):return int(a[0]==a[1])
                if op=='Metric':return metric[a[0]] if a[0]==a[1] else 0
                if op=='Generator':return generators[tuple(a)]
                if op=='StructureConstant':return structure[tuple(a)]
                if op=='MomentumComponent':return a[0][a[1]]
                if op=='DiracNumerator':return (np.einsum('m,m,mij->ij',a[0],metric,gamma)+a[1]*np.eye(4))[a[2],a[3]]
                if op=='FeynmanDenominator':return 1/(sum(metric[i]*a[0][i]**2 for i in range(4))-a[1]**2+1j*a[2])
                if op=='ProjectorSpin':return a[0][tuple(a[1:])]
                if op=='ColorEpsilon':
                    from .baryon_projector import epsilon
                    return epsilon(a)
                if op=='BaryonProjector':
                    from .baryon_projector import epsilon
                    return a[0][a[1],a[2],a[3]]*epsilon(a[4:7])
                if op=='ExternalProjector':return a[0][a[1],a[2]]*int(a[3]==a[4])
                raise ValueError('No component implementation for '+op)
            # Keep separable spin/colour/scalar factors separate. Materializing
            # their outer products makes a three-quark graph needlessly large.
            # This distributes products only; it does not reduce any tensor sum.
            def separate(node):
                if isinstance(node,dict) and node.get('op')=='Times':
                    return [a for child in node['args'] for a in separate(child)]
                if isinstance(node,dict) and node.get('op') in ('ExternalProjector','BaryonProjector'):
                    a=node['args'];nspin=3 if node['op']=='BaryonProjector' else 2
                    return [dict(op='ProjectorSpin',args=a[:nspin+1]),
                            dict(op='ColorEpsilon' if nspin==3 else 'ColorDelta',args=a[nspin+1:])]
                return [node]
            def referenced(node):
                if not isinstance(node,dict):return set()
                if 'index' in node:return {f['indices'][node['index']]}
                return set().union(*(referenced(a) for a in node.get('args',[])))
            for expression in separate(f['expression']):
                used=referenced(expression)
                names=[v for v in dict.fromkeys(f['indices'].values()) if v in used]
                shape=tuple(DIMENSIONS[network['indices'][n]] for n in names)
                tensor=np.empty(shape,complex)
                for ix in np.ndindex(shape):tensor[ix]=entry(expression,dict(zip(names,ix)))
                operands.extend([tensor,[labels[k] for k in names]])
    operands.append([labels[k] for k in network['free_indices']])
    return network['sign']*arithmetic(metadata.get('graph_prefactor', '1'),values)*np.einsum(*operands,optimize=('greedy',1_000_000))


def spin_contractions(network):
    """Recover oriented matrix paths and cycles, with rank-three endpoints."""
    matrices=[(f['id'],f['indices']['so'],f['indices']['si']) for f in network['factors']
              if 'so' in f['indices'] and 'si' in f['indices']]
    row={r:(i,c) for i,r,c in matrices}; cols={c for _,_,c in matrices}
    if len(row)!=len(matrices) or len(cols)!=len(matrices):raise ValueError('Multiply connected spinor matrix ports')
    unused={i for i,_,_ in matrices}; cycles=[]; chains=[]
    def walk(start):
        current=start;path=[]
        while current in row:
            identifier,col=row[current]
            if identifier not in unused:
                if current!=start:raise ValueError('Invalid spinor matrix connection')
                break
            unused.remove(identifier);path.append(identifier);current=col
        return path,current
    for start in sorted(set(row)-cols):
        path,end=walk(start);chains.append(dict(start=start,end=end,matrices=path))
    while unused:
        first=min(unused);start=next(r for i,r,c in matrices if i==first)
        path,end=walk(start)
        if end!=start:raise ValueError('Unterminated fermion cycle')
        cycles.append(path)
    baryons=[dict(factor=f['id'],ports={k:v for k,v in f['indices'].items() if k.startswith('s')})
             for f in network['factors'] if f['rule_id']=='baryon_projector']
    endpoints={v for b in baryons for v in b['ports'].values()}
    if any(c[k] not in endpoints for c in chains for k in ('start','end')):
        raise ValueError('Open fermion chain needs external spinor ports')
    return dict(cycles=cycles,open_chains=chains,baryon_projectors=baryons)


def spin_cycles(network):
    result=spin_contractions(network)
    if result['open_chains']:raise ValueError('Open fermion chain needs external spinors; use spin_contractions')
    return result['cycles']
