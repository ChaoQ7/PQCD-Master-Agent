"""Selected PP standard-topology exchange, using stored CXZ endpoints.

Only the original indexed hard tensor is reused. The destination's physical
projectors, scalar inputs and weak/flavor weights are rebound to that tensor's
coordinate roles. This prescription is not a raw finite-soft-momentum identity.
"""
from collections import defaultdict
from copy import deepcopy
from itertools import permutations,product
import hashlib
import json
import re


def _lcda_names(plan):
    process=plan['task']['description']['process']
    names={'initial':process['initial'],**{v['id']:v['name'] for v in process['finals']}}
    return {s['state']:s.get('lcda',names[s['state']]) for s in plan['kinematics']['states']}


def _pseudoscalar(name,records):
    record=records.get(name)
    if record is None:
        from .common import LCDA_LIBRARY
        path=LCDA_LIBRARY/'FLAVOR_MIXING.cq'
        mixing=json.loads(path.read_text()) if path.is_file() else {}
        components=mixing.get('physical_states',{}).get(name,{}).get('components',[])
        if components:
            return all(_pseudoscalar(mixing['basis_states'][v['basis']]['projector'],records) for v in components)
        return False
    terms=[t for k,v in record.items() if k.startswith('twist-') and isinstance(v,list) for t in v]
    return ('meson' in record.get('type','') and 'heavy' not in record.get('type','')
            and bool(terms) and all(isinstance(t,str) and 'GA(5)' in t for t in terms))


def _edge_key(e,names=None):
    names=names or {}
    a=(names.get(e['source'],e['source']),e['source_port'])
    b=(names.get(e['target'],e['target']),e['target_port'])
    if e['kind']=='boson':a,b=sorted((a,b))
    return a,b,e['kind']


def _from_cxz(topology,documents):
    from diagram_engine import documents as expected_documents
    # The graph JSON supplies particle and operator annotations omitted from
    # the drawing format. Connectivity is read from the CXZ, after consistency
    # validation, not inferred from a graph label or a propagator formula.
    if documents is None:documents=list(expected_documents(topology))
    if documents!=list(expected_documents(topology)):
        raise ValueError('pQCD reduction: CXZ endpoints disagree with graph annotations')
    result=deepcopy(topology)
    for graph,doc in zip(result['graphs'],documents):
        graph['endpoint_document']=deepcopy(doc)
        annotations={(_edge_key(e)[0],_edge_key(e)[1]):e for e in graph['edges']}
        edges=[]
        for rule in doc['rules']:
            if rule['status']!='active':continue
            a,ap=rule['lhs'].rsplit('__',1);b,bp=rule['rhs'].rsplit('__',1)
            old=annotations.get(((a,ap),(b,bp))) or annotations.get(((b,bp),(a,ap)))
            if old is None:raise ValueError('pQCD reduction: unannotated CXZ line')
            e=dict(source=a,target=b,source_port=ap,target_port=bp,kind=old['kind'])
            edges.append(dict(old,**e))
        graph['edges']=edges
    return result


def _operator_key(d):
    # Keep the actual Dirac/color structure and Wilson/CKM choice. A light
    # flavor label and its electric-charge weight may differ across branches;
    # the destination coefficient is retained explicitly when applying reuse.
    return json.dumps(dict(ports=[{k:v for k,v in p.items() if k!='field'} for p in d['ports']],
        dirac=d.get('dirac'),color=d.get('color'),kind=d.get('kind'),
        coefficient={k:v for k,v in d.get('coefficient',{}).items() if k!='operator_weight'}),sort_keys=True)


def _standard(graph,definition):
    strong=[v for v in graph['nodes'].values() if v['kind'] not in ('external','operator')]
    return (len(definition.get('ports',[]))==4 and len(strong)==2
        and all(v['kind']=='quark_gluon' for v in strong)
        and graph.get('gs_power')==2 and graph.get('e_power',0)==0)


def _matching(source,target,finals,plan):
    from .hard_approximations import propagator_mass
    ext={n:n for n,v in source['nodes'].items() if v['kind']=='external'}
    for n in ext:
        for a,b in (finals,finals[::-1]):
            if n.startswith(a+'_'):ext[n]=b+n[len(a):];break
    for a,b in ext.items():
        x,y=source['nodes'][a],target['nodes'].get(b,{})
        if (x.get('flow'),x.get('incoming'))!=(y.get('flow'),y.get('incoming')):return None
        if x.get('incoming') and x.get('particle')!=y.get('particle'):return None
    groups=defaultdict(list);other=defaultdict(list)
    for n,v in source['nodes'].items():
        if v['kind']!='external':groups[v['kind']].append(n)
    for n,v in target['nodes'].items():
        if v['kind']!='external':other[v['kind']].append(n)
    if {k:len(v) for k,v in groups.items()}!={k:len(v) for k,v in other.items()}:return None
    choices=[[dict(zip(nodes,p)) for p in permutations(other[k])] for k,nodes in groups.items()]
    target_edges={_edge_key(e):e for e in target['edges']}
    for maps in product(*choices):
        names=dict(ext)
        for m in maps:names.update(m)
        if {_edge_key(e,names) for e in source['edges']}!=set(target_edges):continue
        masses={e['id']:propagator_mass(plan,target_edges[_edge_key(e,names)]['field']) for e in source['edges']
                if e['kind']=='fermion' and source['nodes'][e['source']]['kind']!='external'
                and source['nodes'][e['target']]['kind']!='external'}
        return dict(node_permutation=names,internal_mass_bindings=masses)
    return None


def analyze_exchange(plan,topology,records,config,*,documents=None):
    from .pqcd_reduction import _orientation
    result=dict(schema='pqcd.pp_exchange_reduction.v1',**config,
        prescription='pp_standard_topology_exchange',applicable=False,aliases={},pairs=[],
        graph_count=len(topology['graphs']),symmetry_factor=1,
        connectivity_source='CXZ active endpoint rules plus frozen particle/operator annotations',
        convention='Reuse the original-role indexed hard tensor, rebind destination physical inputs, retain every labeled graph and its own weak/flavor weight; no extra multiplicity.',
        source='Explicitly selected standard PP topology prescription used by the supplied general program; not an identity of arbitrary unreduced finite-x1 graphs')
    states=plan['kinematics']['states'];initial=[v for v in states if v['state']=='initial'];final=[v for v in states if v['state']!='initial']
    lcda_names=_lcda_names(plan)
    if (len(initial)!=1 or len(final)!=2 or len(initial[0]['partons'])!=2
        or not any(str(p['constituent']).removeprefix('anti_')=='b' for p in initial[0]['partons'])
        or any(len(v['partons'])!=2 or not _pseudoscalar(lcda_names[v['state']],records) for v in final)):
        result['reason']='Requires a two-parton b meson and two two-parton pseudoscalar projectors';return result
    topology=_from_cxz(topology,documents);finals=[v['state'] for v in final]
    definitions={v['id']:v for v in topology['operator_definitions']};sources=defaultdict(list);targets=[]
    for graph in topology['graphs']:
        d=definitions[graph['operator']]
        if not _standard(graph,d):continue
        orientation=_orientation(graph,finals)
        if orientation==0:sources[_operator_key(d)].append(graph)
        elif orientation==1:targets.append(graph)
    for target in targets:
        candidates=[]
        for source in sources[_operator_key(definitions[target['operator']])]:
            match=_matching(source,target,finals,plan)
            if match:candidates.append((source,match))
        if not candidates:
            # A distinct physical PP channel may contain only one allowed
            # flavor ordering. Its standard original-role representative is
            # the full external-role permutation of this saved CXZ graph.
            # This is a coordinate representative, not a new Wick graph or an
            # invented reference amplitude.
            graph=deepcopy(target)
            def swap_node(n):
                for a,b in (finals,finals[::-1]):
                    if n.startswith(a+'_'):return b+n[len(a):]
                return n
            graph['nodes']={swap_node(n):dict(v,id=swap_node(n),state=(dict(zip(finals,finals[::-1])).get(v.get('state'),v.get('state'))))
                            if v['kind']=='external' else v for n,v in graph['nodes'].items()}
            graph['edges']=[dict(e,source=swap_node(e['source']),target=swap_node(e['target'])) for e in graph['edges']]
            doc=graph['endpoint_document']
            for state in doc['states']:
                state['id']=dict(zip(finals,finals[::-1])).get(state['id'],state['id'])
                state['components']={k:[swap_node(p.split('__',1)[0])+'__'+p.split('__',1)[1] for p in v] for k,v in state['components'].items()}
            for rule in doc['rules']:
                for side in ('lhs','rhs'):
                    node,port=rule[side].rsplit('__',1);rule[side]=swap_node(node)+'__'+port
            match=_matching(graph,target,finals,plan)
            if match is None:raise ValueError('Cannot bind a full PP endpoint permutation at '+target['id'])
            result['aliases'][target['id']]=target['id']
            result['pairs'].append(dict(source_graph_id=target['id'],exchange_graph_id=target['id'],
                state_permutation=dict(zip(finals,finals[::-1])),source_orientation=0,
                equivalent_source_candidates=[],source_kind='cxz_coordinate_representative',
                representative_graph=graph,**match))
            continue
        # Multiple physical flavor branches can carry the same standard
        # tensor. Rebinding replaces all their physical inputs; no coefficient
        # or result is fitted to choose between equivalent representatives.
        source,match=sorted(candidates,key=lambda pair:pair[0]['id'])[0]
        result['aliases'][target['id']]=source['id']
        result['pairs'].append(dict(source_graph_id=source['id'],exchange_graph_id=target['id'],
            state_permutation=dict(zip(finals,finals[::-1])),source_orientation=0,
            equivalent_source_candidates=[v[0]['id'] for v in candidates],**match))
    result.update(applicable=True,reason='PP projectors with endpoint-matched standard exchange topologies',
                  reused_graph_count=len(result['aliases']),
                  unmatched_exchange_graphs=[g['id'] for g in targets if g['id'] not in result['aliases']])
    return result


def _rename(value,mapping):
    # Projector metadata also contains prose and references. Replace identifier
    # tokens simultaneously; never parse those descriptions as executable data.
    if isinstance(value,str):return re.sub(r'\b[A-Za-z_][A-Za-z_0-9]*\b',lambda m:mapping.get(m[0],m[0]),value)
    if isinstance(value,list):return [_rename(v,mapping) for v in value]
    if isinstance(value,dict):return {k:_rename(v,mapping) for k,v in value.items()}
    return value


def _axis(state,kin):
    order=kin.get('component_order',['plus','minus','x','y'])
    vectors={v['id']:v for v in kin.get('vectors',[])}
    reference=vectors.get(state.get('lcda_symbols',{}).get('n'))
    if reference and reference.get('coordinates',kin['coordinates'])=='light_cone':
        slots=dict(zip(reference.get('component_order',order),reference['components']))
        for axis,other in (('plus','minus'),('minus','plus')):
            if str(slots[axis])!='0' and str(slots[other])=='0':return axis
    if kin['coordinates']=='light_cone':
        for axis,other in (('plus','minus'),('minus','plus')):
            if all(str(p.get('components',[])[order.index(other)])=='0' for p in state['partons'] if 'components' in p):
                if any('components' in p and str(p['components'][order.index(axis)])!='0' for p in state['partons']):return axis
    raise ValueError('PP exchange requires a declared light-front direction for '+state['state'])


def role_plan(plan,source,target,pair):
    from .convolution_measure import from_plan,independent_charts
    kin=deepcopy(target['metadata']['external_kinematics']);source_kin=source['metadata']['external_kinematics']
    source_states={v['state']:v for v in source_kin['states']};target_states={v['state']:v for v in kin['states']}
    source_measure={v['state']:v for v in from_plan(dict(plan,kinematics=source_kin))['states']}
    target_measure={v['state']:v for v in from_plan(dict(plan,kinematics=kin))['states']}
    mapping={};new_states=[];physical={}
    for sid,old in source_states.items():
        physical_sid=pair['state_permutation'].get(sid,sid);dest=target_states[physical_sid]
        if sid=='initial':new_states.append(deepcopy(old));continue
        for a,b in zip(independent_charts(target_measure[physical_sid]),independent_charts(source_measure[sid])):
            mapping[a['fraction']]=b['fraction']
            mapping.update(zip(a['transverse_components'],b['transverse_components']))
        mapping[dest['momentum']]=old['momentum']
        mapping.update({a['momentum']:b['momentum'] for a,b in zip(dest['partons'],old['partons'])})
        physical[sid]=physical_sid
    for sid,old in source_states.items():
        if sid=='initial':continue
        physical_sid=physical[sid];dest=target_states[physical_sid]
        state=_rename(deepcopy(dest),mapping);state['state']=sid
        state['lcda_symbols']=deepcopy(dest.get('lcda_symbols',{}))
        for name in ('p','n','v'):
            if name in old.get('lcda_symbols',{}):state['lcda_symbols'][name]=old['lcda_symbols'][name]
        if _axis(old,source_kin)!=_axis(dest,kin):
            order=kin.get('component_order',['plus','minus','x','y'])
            for part in state['partons']:
                if 'components' not in part:continue
                if kin['coordinates']=='light_cone':
                    a,b=order.index('plus'),order.index('minus');part['components'][a],part['components'][b]=part['components'][b],part['components'][a]
                else:part['components'][3]='-('+str(part['components'][3])+')'
        new_states.append(state)
    kin['states']=new_states
    process=deepcopy(plan['task']['description']['process']);names={v['id']:v['name'] for v in process['finals']}
    for state in process['finals']:state['name']=names[physical[state['id']]]
    task=deepcopy(plan['task']);task['description']['process']=process
    return dict(plan,kinematics=kin,task=task),physical


def apply_exchange(stages,report,*,projector_factory):
    if projector_factory is None:raise ValueError('PP exchange needs the amplitude tool library-projector binder')
    pairs={v['exchange_graph_id']:v for v in report['pairs']};cache={}
    snapshots={stage:{n['metadata']['graph_id']:n for n in stages[stage]} for stage in ('symbolic','expanded')}
    for target_id,source_id in report['aliases'].items():
        pair=pairs[target_id]
        target=snapshots['expanded'][target_id]
        source=_coordinate_representative(snapshots['expanded'][source_id],pair) if pair.get('representative_graph') else snapshots['expanded'][source_id]
        key=json.dumps([source['metadata']['external_kinematics'],target['metadata']['external_kinematics'],pair['state_permutation']],sort_keys=True)
        if key not in cache:cache[key]=projector_factory(source,target,pair)
        rebound=cache[key]
        stages['projectors'].update(rebound['projectors'])
        for stage in ('symbolic','expanded'):
            original=snapshots[stage][target_id]
            copied=(_coordinate_representative(snapshots[stage][source_id],pair) if pair.get('representative_graph')
                    else deepcopy(snapshots[stage][source_id]))
            weak=next(f for f in original['factors'] if f['id']=='weak_coefficient')
            for i,factor in enumerate(copied['factors']):
                if factor['id']=='weak_coefficient':copied['factors'][i]=deepcopy(weak)
                elif factor['rule_id']=='quark_propagator':factor['bindings']['mass']=pair['internal_mass_bindings'][factor['id']]
                elif factor['rule_id']=='external_projector' and factor['projector']['state']!='initial':
                    sid=factor['projector']['state'];item=rebound[stage][sid]
                    factor['bindings']['projector']=item['key'];factor['projector']=deepcopy(item['projector'])
            m=copied['metadata'];before=original['metadata']
            for field in ('graph_id','flavor_component','graph_prefactor','coefficient','operator','hamiltonian','matrix_element'):
                if field in before:m[field]=deepcopy(before[field])
            m['external_kinematics']=deepcopy(rebound['kinematics']);m['pqcd_role_process']=deepcopy(rebound['process'])
            m['pqcd_reduction']=dict(enabled=True,applied=True,exchange_topologies=True,
                prescription=report['prescription'],source_graph_id=source_id,exchange_graph_id=target_id,
                scope='Original hard tensor with destination physical projectors and coefficients rebound to coordinate roles',
                physical_state_by_role=rebound['physical_state_by_role'],role_bindings=True,
                original_internal_momenta=deepcopy(before['internal_momenta']),
                original_routing='Kept for provenance; standard original-role hard routing is selected by strategy',
                phase_space_factor_included=False,extra_multiplicity=1)
            if pair.get('representative_graph'):
                m['pqcd_reduction'].update(source_kind=pair['source_kind'],representative_graph=deepcopy(pair['representative_graph']))
            snapshots[stage][target_id]=copied
    for stage in ('symbolic','expanded'):stages[stage]=[snapshots[stage][n['metadata']['graph_id']] for n in stages[stage]]
    stages['pqcd_reduction']=deepcopy(report)
    return stages


def _coordinate_representative(network,pair):
    """Permute a saved tensor's external roles; never rebuild its hard factors."""
    n=deepcopy(network);kin=n['metadata']['external_kinematics'];states={s['state']:s for s in kin['states']}
    roles=pair['state_permutation'];momenta={};endpoints={}
    for a,b in roles.items():
        for i,(p,q) in enumerate(zip(states[a]['partons'],states[b]['partons'])):
            momenta[p['momentum']]=q['momentum'];endpoints[a+'_p'+str(i)]=b+'_p'+str(i)
    def route(value):return {momenta.get(k,k):v for k,v in value.items()}
    def endpoint(value):
        node,sep,port=value.partition('|');return endpoints.get(node,node)+sep+port
    for f in n['factors']:
        for binding in f.get('bindings',{}).values():
            if isinstance(binding,dict) and 'vector' in binding:binding['vector']=route(binding['vector'])
        if f['rule_id']=='external_projector' and f['projector']['state'] in roles:
            sid=roles[f['projector']['state']];f['projector']['state']=sid;f['id']='projector_'+sid
    m=n['metadata']
    m['internal_momenta']={k:route(v) for k,v in m['internal_momenta'].items()}
    m['external_momentum_relation']={momenta.get(k,k):route(v) for k,v in m.get('external_momentum_relation',{}).items()}
    m['fermion_word']=[endpoint(v) for v in m['fermion_word']]
    m['fermion_pairs']=[tuple(endpoint(v) for v in p) for p in m['fermion_pairs']]
    m['barred_fields']=[endpoint(v) for v in m['barred_fields']]
    return n
