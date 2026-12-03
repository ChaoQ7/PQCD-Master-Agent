"""Bind stored endpoint graphs to generic rule tensors and library projectors."""
import ast
from collections import defaultdict
from copy import deepcopy
from pathlib import Path
import hashlib
import json
import re
import yaml
from .tensor_amplitude import factor,custom_factor,assemble,pairing_sign


def _index(name):return {'index':name}
def _op(name,*args):return {'op':name,'args':list(args)}


def load(path):
    stages = load_stages(path)
    return stages['expanded'], stages['input_hashes']


def load_stages(path, strategy=None):
    from .common import HERE,LCDA_LIBRARY
    from .feynman_rules import four_fermion_vertex
    from symbolic.lcda_cq import compile_expression,read_records,term_group
    from utils.io_utils import sha256
    # The plugin modules resolve frozen Hamiltonian data; no graph enumeration.
    import sys
    plugin=HERE.parent
    if str(plugin) not in sys.path:sys.path.insert(0,str(plugin))
    from diagram_engine import documents
    from interaction_library import diagram_definitions
    path=Path(path);directory=path.parent
    manifest_path=path.with_suffix('.inputs.json')
    manifest=json.loads(manifest_path.read_text())
    if manifest.get('schema')!='pqcd.planned_topologies_manifest.v1':raise ValueError('Unexpected planned graph manifest')
    def sibling(name):
        if not isinstance(name,str) or Path(name).name!=name or name in ('.','..'):raise ValueError('Invalid graph companion reference')
        return directory/name
    top_path=sibling(manifest['topologies']);plan_path=sibling(manifest['plan'])
    snapshot_path=sibling(manifest['interaction'])
    for source,key in [(path,'graph_sha256'),(top_path,'topologies_sha256'),(plan_path,'plan_sha256'),(snapshot_path,'interaction_sha256')]:
        if sha256(source)!=manifest.get(key):raise ValueError('Stored graph input hash mismatch: '+source.name)
    topology=json.loads(top_path.read_text());plan=yaml.safe_load(plan_path.read_text());resolved=json.loads(snapshot_path.read_text())
    if topology['operator_definitions']!=diagram_definitions(resolved):raise ValueError('Graph operators disagree with Hamiltonian snapshot')
    docs=list(yaml.safe_load_all(path.read_text()))
    if docs!=list(documents(topology)):raise ValueError('CXZ endpoints disagree with graph annotations')
    records=[];sources=[path,manifest_path,top_path,plan_path,snapshot_path]
    for source in sorted(LCDA_LIBRARY.glob('LCDA*.cq')):
        records.extend(read_records(source));sources.append(source)
    if (LCDA_LIBRARY/'FLAVOR_MIXING.cq').is_file():sources.append(LCDA_LIBRARY/'FLAVOR_MIXING.cq')
    all_records={r['name']:r for r in records}
    if topology.get('flavor_components'):
        snapshots={b['id']:b['resolved'] for b in resolved['components']}
        combined=dict(symbolic=[],expanded=[],projectors={},measure=None,input_hashes={})
        for branch in topology['flavor_components']:
            cid=branch['id']
            branch_top=dict(topology,states=branch['states_definition'],external_partons=branch['external_partons'],
                graphs=[g for g in topology['graphs'] if g['flavor_component']==cid],
                operator_definitions=[d for d in topology['operator_definitions'] if d['id'].startswith(cid+'_')])
            if not branch_top['graphs']:continue
            branch_plan=dict(plan,kinematics=deepcopy(branch['kinematics']))
            bound=_build_stages(branch_plan,branch_top,snapshots[cid],all_records,sources,directory)
            info={k:deepcopy(v) for k,v in branch.items() if k not in ('external_partons','states_definition','kinematics')}
            for stage in ('symbolic','expanded'):
                for network in bound[stage]:
                    network['metadata']['flavor_component']=info
                    network['metadata']['graph_prefactor']=branch['coefficient']
                    for factor in network['factors']:
                        if factor.get('rule_id') in ('external_projector','baryon_projector'):
                            factor['bindings']['projector']=cid+'__'+factor['bindings']['projector']
                            tree=factor['projector']['matrix']
                            if tree.get('op')=='LCDAPlaceholder':tree['name']=cid+'__'+tree['name']
                    combined[stage].append(network)
            combined['projectors'].update({cid+'__'+k:v for k,v in bound['projectors'].items()})
            combined['input_hashes'].update(bound['input_hashes'])
            if combined['measure'] is None:combined['measure']=bound['measure']
        result=combined
    else:
        result=_build_stages(plan,topology,resolved,all_records,sources,directory)
    if strategy is not None:
        from .strategy import load_strategy
        from .pqcd_reduction import analyze, apply, write_report
        strategy_path=Path(strategy)
        selected=load_strategy(strategy_path)
        report=analyze(plan,topology,all_records,selected.get('pqcd_reduction'),documents=docs)
        def projector_factory(source,target,pair):
            return _exchange_projectors(plan,source,target,pair,topology,all_records,sources,directory)
        result=apply(result,report,projector_factory=projector_factory)
        result['pqcd_reduction']=report
        result['input_hashes'][str(strategy_path.resolve())]=sha256(strategy_path)
        # Standard workflow stores the same standalone reduction report.
        if strategy_path.parent/'exec' == directory:
            write_report(strategy_path.parent,report=deepcopy(report))
    return result


def _exchange_projectors(plan,source,target,pair,topology,records,sources,directory):
    """Bind destination physical LCDAs to source roles, without a hard graph."""
    from .pqcd_exchange import role_plan
    from .lcda_stages import symbolic_projectors
    role,physical=role_plan(plan,source,target,pair)
    branch=next((v for v in topology.get('flavor_components',[])
                 if v['id']==source['metadata'].get('flavor_component',{}).get('id')),None)
    original_parts=(branch or topology)['external_partons']
    kin={v['state']:v for v in role['kinematics']['states']}
    parts=[]
    for state in kin.values():
        before=[p for p in original_parts if p['state']==state['state']]
        for old,new in zip(before,state['partons']):
            parts.append(dict(old,particle=new['constituent'],field=new['constituent'].removeprefix('anti_'),momentum=new['momentum']))
    from .pqcd_exchange import _lcda_names
    role_lcda_names=_lcda_names(role)
    states=[dict(v,lcda=role_lcda_names[v['id']]) for v in topology['states']]
    # No diagram or tensor is generated here: this is the existing library
    # projector binder with an empty hard-graph collection.
    bound=_build_stages(role,dict(states=states,external_partons=parts,graphs=[],operator_definitions=[]),
                        {'terms':[]},records,sources,directory)
    tag=hashlib.sha256(json.dumps(role['kinematics'],sort_keys=True).encode()).hexdigest()[:12]
    original={f['projector']['state']:f['projector'] for f in target['factors'] if f['rule_id']=='external_projector'}
    projectors=bound['projectors']
    for sid,p in projectors.items():
        if sid=='initial':continue
        aliases={alias:alias+'_pqcd_'+tag for alias in p['distribution_arguments']}
        from .pqcd_exchange import _rename
        p.update(_rename(p,aliases))
        p['distribution_arguments']={aliases.get(name,name):arguments for name,arguments in p['distribution_arguments'].items()}
        target_aliases=original[physical[sid]]['symbol_aliases']
        p['pqcd_distribution_origins']={alias:target_aliases[name] for name,alias in p['symbol_aliases'].items()
                                        if alias in p['distribution_arguments'] and name in target_aliases}
        p['pqcd_physical_state']=physical[sid]
    raw=symbolic_projectors(projectors)
    result=dict(symbolic={},expanded={},projectors={},kinematics=role['kinematics'],
                process=role['task']['description']['process'],physical_state_by_role=physical)
    for sid in physical:
        key='pqcd_'+tag+'__'+sid
        for stage,items in (('symbolic',raw),('expanded',projectors)):
            p=deepcopy(items[sid])
            if stage=='symbolic':p['matrix']['name']='M_'+key
            result[stage][sid]=dict(key=key,projector=p)
        result['projectors'][key]=deepcopy(projectors[sid])
    return result


def _build_stages(plan,topology,resolved,all_records,sources,directory):
    from .feynman_rules import four_fermion_vertex
    from symbolic.lcda_cq import compile_expression
    from .lcda_context import selected_term_groups
    from utils.io_utils import sha256
    states={s['id']:s for s in topology['states']}
    from .convolution_measure import from_plan
    measure = from_plan(plan)
    measure_states = {s['state']: s for s in measure['states']}
    from .lcda_stages import symbolic_projectors,expand_network,validate_pair
    from . import lcda_binding
    from .pair_angle import fix_projector_angle, reduced_pair
    projectors={}; selections={}; bindings={}; selected_records={}
    for sid,state in states.items():
        if state.get('kind')=='photon':continue
        if state['lcda'] in all_records:rec=deepcopy(all_records[state['lcda']])
        else:
            # Flavor mixtures are library definitions too, not separate
            # process executors. Resolve their explicitly selected component.
            from .plan_input import resolve_plan
            selected=resolve_plan(plan,directory,persist=False)
            rec=deepcopy(next(s['projector'] for s in selected['states'] if s['id']==sid))
            if rec.get('normalization','').find('flavor_weight')>=0:
                mix=next(s['mixing_selection'] for s in selected['states'] if s['id']==sid)
                rec['normalization']=rec['normalization'].replace('flavor_weight','('+str(mix['selected']['weight'])+')')
        parts=[p for p in topology['external_partons'] if p['state']==sid]
        # The CQ tensor slots, rather than the physical name/type, select the
        # contraction. Paired indexed terms carry three spinor slots.
        groups=selected_term_groups(rec,plan['calculation']['twists'],state=sid)
        selected_terms=[term for key in groups for term in rec[key]]
        baryon=any(isinstance(t,dict) for t in selected_terms)
        if not baryon and (len(parts)!=2 or sorted(p['flow'] for p in parts)!=['in','out']):raise ValueError('LCDA record requires two conjugate fermion slots')
        if baryon:
            if len(parts)!=3 or len({p['flow'] for p in parts})!=1:raise ValueError('Baryon CQ requires three equally directed fermion ports')
            if rec['state'] != ('initial' if sid=='initial' else 'final'):raise ValueError('CQ baryon ket/bra role differs from plan')
            if any(p['particle'].startswith('anti_') != ('antibaryon' in rec['type']) for p in parts):raise ValueError('CQ baryon/antibaryon differs from declared constituents')
        kin=next(k for k in plan['kinematics']['states'] if k['state']==sid)
        aliases={'p':kin['momentum'],'n':'n_'+sid,'v':'v_'+sid}
        aliases.update(kin.get('lcda_symbols',{}))
        # Distinct wave functions belong to distinct external momenta.
        terms=selected_terms
        if rec.get('p_wave_polarizations') and reduced_pair(plan):
            terms=fix_projector_angle(terms)
        if not terms:raise ValueError('No selected LCDA twist terms for '+sid)
        if baryon:
            from .baryon_projector import compile_terms,matrix_element_definition
            element_definition,color_normalization=matrix_element_definition(rec)
            from symbolic.lcda_cq import expression_tree
            for term in terms:
                for text in term.values():
                    for node in ast.walk(expression_tree(text)):
                        if isinstance(node,ast.Name) and node.id.islower() and node.id not in ('alpha','beta','gamma','c','nc'):
                            aliases[node.id] = kin['momentum'] if node.id.startswith('p_') and not re.search(r'_\d+$',node.id) else node.id+'_'+sid
        else:
            for term in terms:
                for name in re.findall(r'\b(?:phi|psi)_[a-z0-9_]+\b',term):aliases.setdefault(name,name+'_'+sid)
            # Matrix-valued CQ aliases are definitions, never scalar placeholders.
            for name in rec.get('definitions',{}):aliases.setdefault(name,name+'_'+sid)
        from .yaml_adapter import rename
        if not baryon:
            bindings[sid]=lcda_binding.bind(rec,parts,measure_states[sid])
            selected_records[sid]=rec
        selections[sid]=(terms,aliases)
        projectors[sid]=dict(normalization=rename(rec['normalization'],aliases),color_normalization=rec.get('color',{}).get('normalization','1'),
                             source=rec['source'],state=sid,lcda=rec['name'],symbol_aliases=aliases,
                             twists=groups,
                             momentum_arguments=measure_states[sid]['matrix_arguments'],
                             distribution_arguments={alias:measure_states[sid]['matrix_arguments'] for name,alias in aliases.items() if name.startswith(('phi_','psi_'))})
        if not baryon:
            arguments=bindings[sid]['momentum_arguments']
            projectors[sid].update(**lcda_binding.definitions(rec,bindings[sid]),
                momentum_arguments=arguments,
                distribution_arguments={alias:arguments for name,alias in aliases.items() if name.startswith(('phi_','psi_'))},cq_terms=terms,
                matrix_definitions={aliases.get(name,name):compile_expression(text,aliases) for name,text in rec.get('definitions',{}).items()},
                cq_twist_labels=[key for key in groups for _ in rec[key]])
            if 'p_wave_polarizations' in rec:
                projectors[sid]['p_wave_polarizations'] = rec['p_wave_polarizations']
        if baryon:
            selected=groups
            projectors[sid].update(kind='baryon',
                matrix=dict(op='BaryonLCDA',terms=compile_terms(rec,selected,aliases),stage='expanded'),
                slot_binding=[dict(slot=slot,parton=p['id'],constituent=p['particle'],momentum=p['momentum']) for slot,p in zip(('alpha','beta','gamma'),parts)],
                matrix_element=element_definition,
                color_normalization=color_normalization,
                color_convention='Q_CQ = a * epsilon_abc * W_open^abc; W_open^abc = epsilon^abc * Q_CQ / (6*a), SU(3)',
                color_restoration_status='derived_from_matrix_element_definition',
                symbol_aliases=aliases,
                distribution_arguments={alias:measure_states[sid]['matrix_arguments'] for name,alias in aliases.items() if re.match(r'(psi_|phi_|[vatspt]\d+$|[vatspt]_[a-z]+_\d+$)',name)})
    raw_projectors=symbolic_projectors(projectors)
    opdefs={d['id']:d for d in topology['operator_definitions']}
    terms={t['record']['name']:t['record'] for t in resolved['terms']}
    networks=[]
    for graph in topology['graphs']:
        definition=opdefs[graph['operator']]
        weak=definition if definition.get('kind')=='bilinear' or definition.get('kind','').startswith('dipole_') else four_fermion_vertex(terms[definition['operator_name']],definition['flavor_bindings'])
        network=bind_graph(graph,topology['external_partons'],states,raw_projectors,weak,definition,plan)
        network['metadata']['lcda_stage']='symbolic'
        from .symbolic_tensor import color_factor
        if any(f['rule_id']=='four_gluon' for f in network['factors']):
            network['metadata'].update(contracted_color_factor=None,color_zero=None,
                color_reduction='retained as indexed colour-Lorentz tensor')
        else:
            color=color_factor(network)
            network['metadata']['contracted_color_factor']=str(color)
            network['metadata']['color_zero']=color==0
        networks.append(network)
    # Only after the raw amplitudes exist do we insert concrete CQ matrices.
    for sid,(terms,aliases) in selections.items():
        if projectors[sid].get('kind')=='baryon':continue
        trees=[lcda_binding.matrix(compile_expression(t,aliases),selected_records[sid],bindings[sid]) for t in terms]
        projectors[sid]['matrix']=trees[0] if len(trees)==1 else _op('Plus',*trees)
    expanded=[expand_network(n,projectors) for n in networks]
    validate_pair(networks,expanded)
    return dict(symbolic=networks,expanded=expanded,projectors=projectors,measure=measure,
                input_hashes={str(p.resolve()):sha256(p) for p in sources})


def bind_graph(graph,externals,states,projectors,weak,definition,plan):
    from core_architecture.graph_enumerator import solve_internal_momenta
    from .hard_approximations import propagator_mass
    weak_nodes=[n for n,v in graph['nodes'].items() if v['kind']=='operator']
    if len(weak_nodes)!=1:raise ValueError('This graph manifest declares one Hamiltonian insertion')
    weak_node=weak_nodes[0]
    external={p['id']:p for p in externals};vertices=defaultdict(dict);factors=[];routes=[]
    # A local current carries the difference of the specified external momenta.
    # Only a decay matrix element with no external source has zero transfer.
    last=externals[-1];last_sign=1 if last['incoming'] else -1
    transfer=definition.get('external_transfer',False)
    relation={} if transfer else {p['momentum']:str(-(1 if p['incoming'] else -1)*last_sign) for p in externals[:-1]}
    injection={p['momentum']:str(-1 if p['incoming'] else 1) for p in externals} if transfer else {}
    def external_vector(p):return relation if not transfer and p['id']==last['id'] else {p['momentum']:'1'}
    fermion_pairs=[];fields=[];barred=set()
    for node,record in graph['nodes'].items():
        if node in external:continue
        ports=([p['id'] for p in definition['ports'] if p.get('kind','fermion')=='fermion'] if record['kind']=='operator'
               else ['out','in'] if record['kind'] in ('quark_gluon','quark_photon') else [])
        for port in ports:
            key=node+'|'+port;fields.append(key)
            if (record['kind']=='operator' and next(p for p in definition['ports'] if p['id']==port)['flow']=='out') or port=='out':barred.add(key)
    for state in states:
        state_parts=[p for p in externals if p['state']==state and p['kind']=='fermion']
        bound=projectors.get(state,{}).get('field_binding')
        ordered=([external[s['parton']] for s in bound['field_slots']] if bound else
                 sorted(state_parts,key=lambda p:p['flow']!='out'))
        for p in ordered:
            key=p['id']+'|external';fields.append(key)
            if p['flow']=='out':barred.add(key)
    baryon_slots={p['parton']:'s'+str(i) for q in projectors.values() if q.get('kind')=='baryon' for i,p in enumerate(q['slot_binding'])}
    def slots(node,port,edge,side):
        if node in external:return external[node]['state'],baryon_slots.get(node,('so' if external[node]['flow']=='out' else 'si'))
        if node==weak_node:return node,port+'_s'
        return node,'so' if port=='out' else 'si'
    boson_ports={}
    for edge in graph['edges']:
        eid=edge['id'];a,b=edge['source'],edge['target'];ap,bp=edge['source_port'],edge['target_port']
        route=dict(id=eid,**{'from':a,'to':b})
        is_external=a in external or b in external
        if edge['kind']=='boson':
            for node,port,side in [(a,ap,'a'),(b,bp,'b')]:
                boson_ports[node,port]=dict(mu='mu_'+eid+('' if is_external else '_'+side))
                if edge['field']=='gluon':boson_ports[node,port]['a']='a_'+eid+('' if is_external else '_'+side)
            if is_external:
                p=external[a] if a in external else external[b]
                sign=1 if (a in external)==p['incoming'] else -1
                route['momentum']={k:str(sign*int(v)) for k,v in external_vector(p).items()}
                mu=boson_ports[p['id'],'external']['mu']
                factors.append(custom_factor('polarization_'+p['state'],dict(mu=mu),dict(mu='lorentz'),
                    _op('ExternalPolarization',{'binding':'polarization'},_index('mu'),int(not p['incoming'])),
                    {'polarization':'epsilon_'+p['state']}))
            else:
                ix=dict(mu=boson_ports[a,ap]['mu'],nu=boson_ports[b,bp]['mu'])
                if edge['field']=='gluon':ix.update(a=boson_ports[a,ap]['a'],b=boson_ports[b,bp]['a'])
                bindings=dict(momentum={'vector':{}},i0='epsilon')
                if edge['field']=='gluon':bindings['mass']='0'
                factors.append(factor(edge['field']+'_propagator',eid,ix,bindings))
        else:
            fermion_pairs.append((a+'|'+ap,b+'|'+bp))
            prop_indices={}
            for node,port,side in [(a,ap,'a'),(b,bp,'b')]:
                owner,slot=slots(node,port,edge,side)
                spin='s_'+eid+('' if is_external else '_'+side);color='c_'+eid+('' if is_external else '_'+side)
                vertices[owner][slot]=spin
                cslot=slot[:-1]+'c' if owner==weak_node else ('c'+slot[1:] if slot in ('s0','s1','s2') else ('co' if slot=='so' else 'ci'))
                vertices[owner][cslot]=color
                if not is_external:
                    prop_indices['si' if side=='a' else 'so']=spin;prop_indices['ci' if side=='a' else 'co']=color
            if is_external:
                p=external[a] if a in external else external[b]
                sign=1 if (a in external)==p['incoming'] else -1
                route['momentum']={k:str(sign*int(v)) for k,v in external_vector(p).items()}
            else:
                factors.append(factor('quark_propagator',eid,prop_indices,dict(momentum={'vector':{}},mass=propagator_mass(plan,edge['field']),i0='epsilon')))
        routes.append(route)
    # Only internal vertices impose routing; the external relation supplies global conservation.
    internal=[dict(id=n,injection=injection if n==weak_node else {}) for n in graph['nodes'] if n not in external]
    residuals=solve_internal_momenta(internal,routes)
    by_edge={e['id']:e for e in routes}
    for f in factors:
        if f['id'] in by_edge:f['bindings']['momentum']={'vector':by_edge[f['id']]['momentum']}
    for sid,p in projectors.items():factors.append(factor('baryon_projector' if p.get('kind')=='baryon' else 'external_projector','projector_'+sid,vertices[sid],{'projector':sid},projector=p))
    def incoming(node,port):
        edge=next(e for e in graph['edges'] if (e['source'],e['source_port'])==(node,port) or (e['target'],e['target_port'])==(node,port))
        sign=-1 if edge['source']==node else 1
        return {'vector':{k:str(sign*int(v)) for k,v in by_edge[edge['id']]['momentum'].items()}}
    for node,record in graph['nodes'].items():
        kind=record['kind']
        if kind in ('quark_gluon','quark_photon'):
            ix=dict(vertices[node],**boson_ports[node,'g'])
            bindings={} if kind=='quark_gluon' else {'charge':{'u':'2/3','c':'2/3','d':'-1/3','s':'-1/3','b':'-1/3'}[record['field']]}
            factors.append(factor(kind,node,ix,bindings))
        elif kind in ('three_gluon','four_gluon'):
            ix={};count=3 if kind=='three_gluon' else 4
            for i in range(count):
                p=boson_ports[node,'g'+str(i)];ix[('mu','nu','rho','sigma')[i]]=p['mu'];ix['abcd'[i]]=p['a']
            bindings={key:incoming(node,'g'+str(i)) for i,key in enumerate(('p','q','r'))} if count==3 else {}
            factors.append(factor(kind,node,ix,bindings))
    weak_indices=vertices[weak_node];colors=[]
    dipole=definition.get('kind','').startswith('dipole_')
    bilinear=definition.get('kind')=='bilinear';free_indices={}
    if bilinear:
        rule=definition['rule'];ix=dict(so=weak_indices['f1_s'],si=weak_indices['f2_s'],
                                       co=weak_indices['f1_c'],ci=weak_indices['f2_c'])
        for slot,kind in rule['indices'].items():
            if slot not in ix:
                ix[slot]='current_'+slot;free_indices[ix[slot]]=kind
        factors.append(factor(definition['rule_id'],'current',ix,rule=rule))
    if dipole:
        ix=dict(so=weak_indices['f1_s'],si=weak_indices['f2_s'],mu=boson_ports[weak_node,'g1']['mu'])
        bindings=dict(chirality=str(definition['chirality']))
        if definition['kind']=='dipole_derivative':bindings['momentum']=incoming(weak_node,'g1')
        else:ix['nu']=boson_ports[weak_node,'g2']['mu']
        factors.append(factor(definition['kind'],'weak_chain_0',ix,bindings))
    for i,chain in enumerate(weak.get('chains',[])):
        so='f'+str(2*i+1)+'_s';si='f'+str(2*i+2)+'_s'
        factors.append(custom_factor('weak_chain_'+str(i),dict(mu='weak_mu',so=weak_indices[so],si=weak_indices[si]),dict(mu='lorentz',so='spinor',si='spinor'),
            _op('ChiralGamma',_index('mu'),_index('so'),_index('si'),chain['chirality'],int(chain['index_position']=='lower'))))
    for label in sorted(set(definition['color'])) if not (dipole or bilinear) else []:
        ports=[weak_indices['f'+str(i+1)+'_c'] for i,c in enumerate(definition['color']) if c==label]
        if len(ports)!=2:raise ValueError('Weak color label must occur twice')
        factors.append(custom_factor('weak_color_'+label,dict(a=ports[0],b=ports[1]),dict(a='fundamental',b='fundamental'),_op('ColorDelta',_index('a'),_index('b'))))
    if dipole:
        ix=dict(co=weak_indices['f1_c'],ci=weak_indices['f2_c']);types=dict(co='fundamental',ci='fundamental')
        if definition['boson']=='photon':expr=_op('ColorDelta',_index('co'),_index('ci'))
        elif definition['kind']=='dipole_derivative':
            ix['a']=boson_ports[weak_node,'g1']['a'];types['a']='adjoint';expr=_op('Generator',_index('a'),_index('co'),_index('ci'))
        else:
            ix.update(a='weak_contact_adjoint',b=boson_ports[weak_node,'g1']['a'],c=boson_ports[weak_node,'g2']['a']);types.update(a='adjoint',b='adjoint',c='adjoint')
            expr=_op('Times',_op('StructureConstant',_index('a'),_index('b'),_index('c')),_op('Generator',_index('a'),_index('co'),_index('ci')))
        cf=custom_factor('weak_color',ix,types,expr)
        if definition['kind']=='dipole_contact':cf['local_indices']=['weak_contact_adjoint']
        factors.append(cf)
    from interaction_library import bind_coefficient_flavor
    coeff=weak['coefficient']
    strings=[bind_coefficient_flavor(coeff[k],definition['flavor_bindings']) for k in ('factor','ckm','wilson')]
    weight=definition['operator_scalar'] if dipole else '1' if bilinear else weak['operator_weight']
    if not (dipole or bilinear) and weight!='1':
        charge={'u':'2/3','c':'2/3','d':'-1/3','s':'-1/3','b':'-1/3'}[definition['flavor_bindings']['f']]
        weight='(3/2)*('+charge+')'
    if definition.get('kind')=='dipole_contact':weight='('+weight+')*2*gs'
    from .matrix_element import declaration
    element=declaration(plan)
    scalar='*'.join('('+v+')' for v in [element['insertion_factor'],
        *(strings if element['coefficient_policy']=='library' else []),weight])
    factors.append(custom_factor('weak_coefficient',{}, {},{'binding':'value'},{'value':scalar}))
    sign=pairing_sign(fields,fermion_pairs,barred)
    # Re-labelling identical strong vertices is removed by step one; tree expansion
    # and Wick multiplicity cancel their vertex factorial. Never multiply by its
    # diagnostic labeled_contractions count again.
    return assemble(factors,free_indices=free_indices,sign=sign,metadata=dict(graph_id=graph['id'],operator=definition['operator_name'],
        hamiltonian=definition['hamiltonian_name'],internal_momenta={e['id']:e['momentum'] for e in routes if e['from'] not in external and e['to'] not in external},
        routing_residuals=residuals,external_momentum_relation={} if transfer else {last['momentum']:relation},
        source_momentum_injection=injection,
        coupling_orders=dict(gs=graph.get('gs_power'),e=graph.get('e_power')),
        fermion_word=fields,fermion_pairs=fermion_pairs,barred_fields=sorted(barred),coefficient=scalar,
        matrix_element=element,
        normalization='LCDA factors, rule phases, Hamiltonian insertion and Wick sign each once',
        external_kinematics=deepcopy(plan['kinematics'])))
