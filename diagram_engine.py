"""Plan-driven, topology-only fermion/QCD graph enumeration and rendering.

No amplitude signs, colour contractions or Dirac traces are inferred here.
Endpoint annotations are bound to tensor amplitudes by the second tool.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
from html import escape
import hashlib
import json
import re
import yaml

ID = re.compile(r'^[A-Za-z][A-Za-z0-9_]*$')


def identifier(value):
    if not isinstance(value, str) or not ID.fullmatch(value):
        raise ValueError(f'Expected an identifier, got {value!r}')
    return value


def parse_plan(text, resolved=None):
    if len(text) > 1024 * 1024:
        raise ValueError('Plan exceeds 1 MiB')
    plan = yaml.safe_load(text)
    if not isinstance(plan, dict):
        raise ValueError('Plan must be a YAML mapping')
    from tools.flavor_components import has_components, expand
    if has_components(plan):
        snapshots={b['id']:b['resolved'] for b in resolved['components']} if resolved else {}
        first=None
        for branch in expand(plan):
            parsed=parse_plan(yaml.safe_dump(branch['plan']),snapshots.get(branch['id']))
            if first is None:first=parsed
        return (plan,*first[1:])
    process = plan['task']['description']['process']
    states = [{'id': 'initial', 'name': process['initial']}, *process['finals']]
    ids = [identifier(s['id']) for s in states]
    if len(set(ids)) != len(ids) or len(ids) < 2:
        raise ValueError('Require one initial state and distinct final state IDs')
    kin = plan['kinematics']['states']
    if len(kin) != len(ids) or {s['state'] for s in kin} != set(ids):
        raise ValueError('Kinematics must bind every initial/final state exactly once')
    externals = []
    momenta = set()
    for state in states:
        if not isinstance(state['name'], str) or not state['name']:
            raise ValueError('Every state needs a nonempty physical name')
        data = next(k for k in kin if k['state'] == state['id'])
        aliases=data.get('lcda_symbols',{})
        if not isinstance(aliases,dict) or any(not isinstance(k,str) or not ID.fullmatch(k) or
                not isinstance(v,str) or not ID.fullmatch(v) for k,v in aliases.items()):
            raise ValueError('lcda_symbols maps CQ identifiers to task identifiers: '+state['id'])
        elementary=len(data.get('partons',[]))==1 and data['partons'][0].get('constituent')=='photon'
        state['kind']='photon' if elementary else 'hadron'
        state['lcda'] = '' if elementary else data.get('lcda', state['name'])
        if not isinstance(state['lcda'], str):
            raise ValueError('LCDA reference must be a string')
        if not data['partons']:
            raise ValueError('Every external state needs explicit partons')
        for i, parton in enumerate(data['partons']):
            constituent = parton['constituent']
            if not isinstance(constituent, str):
                raise ValueError('Constituent must be explicit, e.g. anti_b')
            anti = constituent.startswith('anti_')
            flavor = identifier(constituent[5:] if anti else constituent)
            if flavor == 'gluon':
                raise ValueError('External gluons require a separate bosonic external-state adapter')
            if flavor=='photon' and (not elementary or anti):
                raise ValueError('A photon is a single elementary external state, not an LCDA constituent')
            momentum = identifier(parton['momentum'])
            if momentum in momenta:
                raise ValueError('Parton momentum IDs must be distinct')
            momenta.add(momentum)
            incoming = state['id'] == 'initial'
            externals.append(dict(id=f"{state['id']}_p{i}", state=state['id'], field=flavor,
                                  kind='boson' if elementary else 'fermion', flow='none' if elementary else 'out' if incoming != anti else 'in',
                                  particle=constituent, momentum=momentum, incoming=incoming))
    calc = plan['calculation']
    if not isinstance(calc.get('gs_power'), int) or isinstance(calc['gs_power'], bool) or calc['gs_power'] < 0:
        raise ValueError('Declare nonnegative integer calculation.gs_power')
    if calc.get('loops') != 0:
        raise ValueError('This enumerator handles tree graphs; declare loops: 0')
    interaction = plan['interaction']
    if interaction.get('kind') not in ('operator', 'hamiltonian'):
        raise ValueError('interaction.kind must be operator or hamiltonian')
    from interaction_library import resolve, diagram_definitions
    resolved_interaction = resolved if resolved is not None else resolve(interaction, kin)
    definitions = diagram_definitions(resolved_interaction)
    interaction = dict(interaction, names=[d['id'] for d in definitions])
    if not isinstance(definitions, list) or not definitions:
        raise ValueError('Selected library interaction has no resolved endpoint definition')
    names = interaction['names']
    if not isinstance(names, list) or not names or len(set(names)) != len(names):
        raise ValueError('interaction.names must contain distinct selected operator IDs')
    declared = set()
    for op in definitions:
        oid = identifier(op['id'])
        if oid in declared:
            raise ValueError('Duplicate operator ID')
        declared.add(oid)
        ports = op['ports']
        fermions=[p for p in ports if p.get('kind','fermion')=='fermion']
        if not isinstance(ports, list) or not fermions or len(fermions) % 2:
            raise ValueError('Local fermion operators need a nonempty even number of ports')
        slots = [identifier(p['id']) for p in ports]
        if len(slots) != len(set(slots)):
            raise ValueError('Operator port IDs must be unique')
        for p in ports:
            identifier(p['field'])
            if p['flow'] not in (('in','out') if p.get('kind','fermion')=='fermion' else ('none',)):
                raise ValueError('Operator ports require flow: in/out')
        if Counter(p['flow'] for p in fermions)['in'] != len(fermions)//2:
            raise ValueError('Require balanced fermion flow at each operator')
        if not op.get('dirac') or not op.get('color'):
            raise ValueError('Declare operator Dirac and colour conventions; topology generation does not evaluate them')
    if not set(names) <= declared:
        raise ValueError('Selected operator lacks an explicit definition')

    return plan, states, externals, [op for op in definitions if op['id'] in names]


from topology_vertices import vertex_ports,vertex_sets


def matchings(ports, budget, reached=None):
    """Enumerate connected trees outward from the complete weak vertex.

    Every accepted edge adds one previously unreached node. This excludes
    disconnected components and cycles during search, including for weak
    operators with their own gluon/photon ports. In any rooted tree an edge
    leaving the reached component must lead to a new node, so no tree is lost.
    """
    budget[0] += 1
    if budget[0] > 2000000:
        raise ValueError('Enumeration resource limit reached; no complete graph set has been written')
    if not ports:
        yield []
        return
    reached = frozenset({'weak'}) if reached is None else reached
    def compatible(a, b):
        return (b['node'] not in reached and a['field'] == b['field']
                and a['kind'] == b['kind']
                and (a['kind'] == 'boson' or a['flow'] != b['flow']))
    frontier = [(j, [i for i,b in enumerate(ports) if compatible(a,b)])
                for j,a in enumerate(ports) if a['node'] in reached]
    if not frontier:
        return
    # Most constrained exposed port first; deterministic tie-breaking avoids
    # enumerating different traversal orders of the same labeled contraction.
    j, candidates = min(frontier, key=lambda item: (len(item[1]), item[0]))
    a = ports[j]
    for i in candidates:
        b = ports[i]
        remaining = [p for k,p in enumerate(ports) if k not in (i,j)]
        for tail in matchings(remaining, budget, reached | {b['node']}):
            yield [(a, b), *tail]


def connected(nodes, pairs):
    adj = defaultdict(set)
    for a, b in pairs:
        adj[a['node']].add(b['node']); adj[b['node']].add(a['node'])
    seen, todo = set(), [next(iter(nodes))]
    while todo:
        n = todo.pop()
        if n not in seen:
            seen.add(n); todo.extend(adj[n]-seen)
    return len(seen) == len(nodes)


def canonical(nodes, pairs):
    strong = sorted(n for n in nodes if n.startswith('QCD'))
    best = None
    for perm in permutations(strong):
        if any((nodes[a]['kind'],nodes[a].get('field'))!=(nodes[b]['kind'],nodes[b].get('field')) for a,b in zip(strong,perm)):
            continue
        rename = dict(zip(strong, perm))
        edges = []
        for a, b in pairs:
            ends = sorted((rename.get(p['node'], p['node']),
                           'g' if nodes[p['node']]['kind'] in ('three_gluon','four_gluon') or
                           nodes[p['node']].get('bose_contact') and p['kind']=='boson' else p['slot']) for p in (a,b))
            edges.append((a['field'], *ends))
        value = json.dumps(sorted(edges))
        best = value if best is None or value < best else best
    return best


def enumerate_plan(text, resolved=None, *, allow_empty=False):
    from tools.flavor_components import has_components, expand, resolve_interaction
    plan=yaml.safe_load(text)
    if not has_components(plan):return _enumerate_single(text,resolved,allow_empty=allow_empty)
    resolved=resolved or resolve_interaction(plan)
    snapshots={b['id']:b['resolved'] for b in resolved['components']}
    branches=[];graphs=[];operators=[];evidence=[]
    for branch in expand(plan):
        value=_enumerate_single(yaml.safe_dump(branch['plan']),snapshots[branch['id']],allow_empty=True)
        prefix=branch['id']+'_'
        for op in value['operator_definitions']:op['id']=prefix+op['id']
        info={k:v for k,v in branch.items() if k!='plan'}
        info.update(states_definition=value['states'],external_partons=value['external_partons'],
                    kinematics=branch['plan']['kinematics'])
        for graph in value['graphs']:
            graph['id']=prefix+graph['id'];graph['operator']=prefix+graph['operator']
            graph['nodes']['weak']['rule_id']=graph['operator']
            graph['flavor_component']=branch['id']
        info['graph_count']=len(value['graphs'])
        branches.append(info);graphs.extend(value['graphs']);operators.extend(value['operator_definitions'])
        evidence.extend(dict(row,operator=prefix+row['operator'],flavor_component=branch['id']) for row in value['enumeration'])
    if not graphs and not allow_empty:raise ValueError('No connected tree graph in any declared flavor component')
    return dict(schema='pqcd.planned_topologies.v1',states=branches[0]['states_definition'],
        external_partons=branches[0]['external_partons'],operator_definitions=operators,graphs=graphs,
        flavor_components=branches,enumeration=evidence,plan_sha256=hashlib.sha256(text.encode()).hexdigest(),
        qualification='Flavor components expanded coherently; weights are recorded, not applied by topology enumeration. Colour and Dirac projection remain unevaluated.')


def qed_vertex_count(external_photons, operator):
    return external_photons-sum(port['field']=='photon' for port in operator['ports'])


def _enumerate_single(text, resolved=None, *, allow_empty=False):
    plan, states, external, operators = parse_plan(text, resolved)
    power = plan['calculation']['gs_power']
    all_graphs, evidence, budget = [], [], [0]
    for op in operators:
        search_start = budget[0]
        flavors = sorted({p['field'] for p in external+op['ports'] if p.get('kind','fermion')=='fermion'})
        strong_power=power-op.get('gs_power',0)
        photon_count=sum(p['field']=='photon' for p in external)
        qed_power=qed_vertex_count(photon_count,op)
        groups, rejected, candidates = {}, Counter(), 0
        for vertices in vertex_sets(strong_power,qed_power,flavors) if strong_power>=0 and qed_power>=0 else ():
            nodes = {p['id']: dict(p, kind='external') for p in external}
            nodes['weak'] = dict(kind='operator', rule_id=op['id'],bose_contact=op.get('kind')=='dipole_contact')
            ports = [dict(node=p['id'], slot='external', **{k:p[k] for k in ('field','kind','flow')}) for p in external]
            ports += [dict(node='weak', slot=p['id'], field=p['field'], kind=p.get('kind','fermion'), flow=p['flow']) for p in op['ports']]
            for i, (kind,flavor) in enumerate(vertices):
                node=f'QCD{i}'; nodes[node]=dict(kind=kind,field=flavor)
                ports.extend(vertex_ports(kind,node,flavor))
            for pairs in matchings(ports,budget):
                candidates += 1
                if not connected(nodes,pairs):
                    rejected['disconnected'] += 1; continue
                if len(pairs)-len(nodes)+1 != 0:
                    rejected['loop_order'] += 1; continue
                key=canonical(nodes,pairs)
                if key in groups:
                    groups[key]['labeled_contractions'] += 1; continue
                edges=[]
                for a,b in pairs:
                    if a['kind']=='fermion' and a['flow']=='in': a,b=b,a
                    edges.append(dict(id=f'e{len(edges)}',field=a['field'],kind=a['kind'],
                                      source=a['node'],target=b['node'],source_port=a['slot'],target_port=b['slot']))
                groups[key]=dict(id=f"{op['id']}_g{len(groups)+1:03}",operator=op['id'],nodes=nodes,edges=edges,labeled_contractions=1,
                    gs_power=power,e_power=qed_power+op.get('e_power',0))
        all_graphs.extend(groups.values())
        evidence.append(dict(operator=op['id'],candidate_matchings=candidates,rejected=dict(rejected),unique_graphs=len(groups),
                             search_calls=budget[0]-search_start,search_method='weak_rooted_tree'))
    if not all_graphs and not allow_empty:
        raise ValueError('No connected tree graphs match the declared states, operator ports and gs order')
    return dict(schema='pqcd.planned_topologies.v1',states=states,external_partons=external,
                operator_definitions=operators,graphs=all_graphs,enumeration=evidence,
                plan_sha256=hashlib.sha256(text.encode()).hexdigest(),
                qualification='Topological candidates only. Colour zeros, Wick signs, symmetry factors, momentum routing and amplitude projection have not been evaluated. Not a legacy amplitude input.')


def documents(result):
    components={b['id']:b for b in result.get('flavor_components',[])}
    for graph in result['graphs']:
        branch=components.get(graph.get('flavor_component'),{})
        external={p['id']:p for p in branch.get('external_partons',result['external_partons'])}
        state_docs=[]
        for s in branch.get('states_definition',result['states']):
            comp=defaultdict(list)
            for p in external.values():
                if p['state']==s['id']: comp['B' if p['kind']=='boson' else 'F' if p['flow']=='out' else 'ΔF'].append(p['id']+'__external')
            state_docs.append(dict(id=s['id'],components=dict(comp),structure='explicit ordered parton endpoints',lcda=s['lcda']))
        vertices=[]
        for nid,node in graph['nodes'].items():
            if node['kind']=='external':continue
            comp=defaultdict(lambda:dict(ports=[]))
            for e in graph['edges']:
                for side in ('source','target'):
                    if e[side]==nid:
                        category='B' if e['kind']=='boson' else 'F' if side=='source' else 'ΔF'
                        comp[category]['ports'].append(nid+'__'+e[side+'_port'])
            vertices.append(dict(id=nid,components=dict(comp),rule_id=node.get('rule_id',node['kind']),coupling=1 if nid=='weak' else 'e' if node['kind']=='quark_photon' else 'g_s'))
        yield dict(states=state_docs,vertices=vertices,rules=[dict(lhs=e['source']+'__'+e['source_port'],rhs=e['target']+'__'+e['target_port'],status='active') for e in graph['edges']])


def render(result, directory, pdf=None):
    """Write all graph instances into one vector PDF, eight per page."""
    if pdf is None:
        from matplotlib.backends.backend_pdf import PdfPages
        with PdfPages(directory / 'feynman.pdf') as pages:
            for i in range(0, len(result['graphs']), 8):
                render(dict(result, graphs=result['graphs'][i:i+8]), directory, pages)
        return
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, Circle
    graphs=result['graphs']; components={b['id']:b for b in result.get('flavor_components',[])}
    columns=min(2,len(graphs)); rows=(len(graphs)+columns-1)//columns
    fig,axes=plt.subplots(rows,columns,figsize=(8*columns,4.8*rows),squeeze=False)
    for ax,g in zip(axes.flat,graphs):
        branch=components.get(g.get('flavor_component'),{})
        ext={p['id']:p for p in branch.get('external_partons',result['external_partons'])}
        pos={}; labels=[]
        for side in (True,False):
            states=[s for s in branch.get('states_definition',result['states']) if (s['id']=='initial')==side]
            pts=[p for s in states for p in ext.values() if p['state']==s['id']]
            for i,p in enumerate(pts):pos[p['id']]=np.array([0. if side else 1., 1-(i+1)/(len(pts)+1)])
            for s in states:
                ys=[pos[p['id']][1] for p in pts if p['state']==s['id']]
                labels.append((-.07 if side else 1.09,sum(ys)/len(ys),s['name']))
        pos['weak']=np.array([.51,.53])
        strong=[n for n in g['nodes'] if n.startswith('QCD')]
        for i,n in enumerate(strong):pos[n]=np.array([.3+.4*i/max(1,len(strong)-1),.28])
        # Relax internal points with the external endpoints held fixed.
        for _ in range(250):
            delta={n:np.zeros(2) for n in strong}
            for n in strong:
                for e in g['edges']:
                    if n in (e['source'],e['target']):
                        other=e['target'] if e['source']==n else e['source']
                        delta[n]+=.08*(pos[other]-pos[n])
                for m in pos:
                    if m!=n:
                        v=pos[n]-pos[m]; delta[n]+=.0008*v/(np.dot(v,v)+.003)**1.5
            for n in strong:pos[n]=np.clip(pos[n]+delta[n], [.13,.08],[.87,.92])
        for e in g['edges']:
            a,b=pos[e['source']],pos[e['target']]
            if e['kind']=='boson':
                t=np.linspace(0,1,250);v=b-a;normal=np.array([-v[1],v[0]])/(np.linalg.norm(v)+1e-9)
                phase=16*np.pi*t
                xy=a[None,:]+t[:,None]*v+.014*np.sin(phase)[:,None]*normal
                if e['field']=='gluon':xy+=.008*np.sin(phase)[:,None]*v/(np.linalg.norm(v)+1e-9)
                ax.plot(xy[:,0],xy[:,1],color='#b86415' if e['field']=='photon' else '#2757a0',lw=1.4)
                p=next((ext[n] for n in (e['source'],e['target']) if n in ext),None)
                if p:ax.text(* (pos[p['id']]+np.array([0,.035])),p['field'],ha='center',fontsize=10)
            else:
                ax.plot([a[0],b[0]],[a[1],b[1]],color='#23344a',lw=1.3)
                ax.add_patch(FancyArrowPatch(a+.45*(b-a),a+.57*(b-a),arrowstyle='-|>',mutation_scale=12,color='#23344a'))
                p=next((ext[n] for n in (e['source'],e['target']) if n in ext),None)
                if p:
                    pt=pos[p['id']]; label=('anti-' if p['particle'].startswith('anti_') else '')+p['field']
                    ax.text(pt[0],pt[1]+.035,label,ha='center',fontsize=10)
        for n in strong:ax.add_patch(Circle(pos[n],.008,color='#2757a0'))
        ax.add_patch(Circle(pos['weak'],.014,color='#23344a'))
        ax.text(* (pos['weak']+np.array([0,.045])),g['operator'],ha='center',fontsize=10)
        for x,y,label in labels:ax.text(x,y,label,ha='center',va='center',rotation=90,fontsize=11)
        ax.set_title(g['id'],fontsize=12);ax.set_xlim(-.15,1.18);ax.set_ylim(0,1);ax.axis('off')
    for ax in list(axes.flat)[len(graphs):]:ax.axis('off')
    fig.suptitle('Plan-defined connected tree topologies (before colour/Dirac projection)',fontsize=14)
    fig.tight_layout(rect=(0,0,1,.97))
    pdf.savefig(fig, facecolor='white')
    plt.close(fig)


def write(text,directory,resolved=None):
    result=enumerate_plan(text,resolved)
    directory=Path(directory)
    if directory.exists() and any(directory.iterdir()):
        raise ValueError('拒绝覆盖已有图生成产物')
    directory.mkdir(parents=True,exist_ok=True)
    (directory/'plan.yaml').write_text(text,encoding='utf-8')
    (directory/'topologies.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    (directory/'feynman.cxz').write_text(yaml.safe_dump_all(list(documents(result)),allow_unicode=True,sort_keys=False),encoding='utf-8')
    (directory/'feynman.inputs.json').write_text(json.dumps(dict(schema='pqcd.planned_topologies_manifest.v1',graph_schema='pqcd.planned_endpoints.v1',topologies='topologies.json',plan='plan.yaml',amplitude_compatible=False),indent=2),encoding='utf-8')
    if resolved is None:
        from tools.flavor_components import resolve_interaction
        plan=yaml.safe_load(text)
        resolved=resolve_interaction(plan)
    (directory/'selected.interaction.json').write_text(json.dumps(resolved,ensure_ascii=False,indent=2),encoding='utf-8')
    manifest_path=directory/'feynman.inputs.json'
    manifest=json.loads(manifest_path.read_text())
    manifest.update(interaction='selected.interaction.json',amplitude_compatible=True,amplitude_representation='momentum_space_tensor_amplitudes')
    for file,key in [('feynman.cxz','graph_sha256'),('topologies.json','topologies_sha256'),('plan.yaml','plan_sha256'),('selected.interaction.json','interaction_sha256')]:
        manifest[key]=hashlib.sha256((directory/file).read_bytes()).hexdigest()
    manifest_path.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    render(json.loads((directory/'topologies.json').read_text()),directory)
    return dict(status='ok', method='plan_defined_tree_enumeration',graph_count=len(result['graphs']),
                artifacts={k:str((directory/v).resolve()) for k,v in dict(plan='plan.yaml',feynman='feynman.cxz',topologies='topologies.json',inputs='feynman.inputs.json',pdf='feynman.pdf').items()},
                enumeration=result['enumeration'],amplitude_compatible=True,qualification=result['qualification'])
