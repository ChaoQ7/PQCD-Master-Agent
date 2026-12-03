"""Resolve the existing interaction kind/names contract into frozen operator data."""
from pathlib import Path
from copy import deepcopy
from collections import Counter
import hashlib
import itertools
import json
import re

ROOT=Path(__file__).resolve().parent/'library'
TOKEN=re.compile(r'([a-z]+)bar\[(alpha|beta)\]\((GA(?:_lower)?\[mu\]\*\(1[+-]GA\[5\]\))\)([a-z]+)\[(alpha|beta)\]')


def bind_coefficient_flavor(expression, bindings):
    """Replace the library's CKM flavor placeholder, retaining its conjugation."""
    q = bindings.get('q','q')
    return re.sub(r'\bV([uct])q\b',lambda match:'V'+match[1]+q,expression)

def load(path,sources):
    raw=path.read_bytes();sources[str(path)]=hashlib.sha256(raw).hexdigest()
    return json.loads(raw)

def unique(rows):
    result={}
    for row in rows:
        if row['name'] in result:raise ValueError('Duplicate library name: '+row['name'])
        result[row['name']]=row
    return result

def resolve(interaction,kinematics):
    if set(interaction)-{'kind','names','bindings'}:
        raise ValueError('interaction only accepts kind, names and optional bindings; definitions belong in the library')
    kind=interaction.get('kind');names=interaction.get('names')
    if kind not in ('operator','hamiltonian') or not isinstance(names,list) or not names or len(set(names))!=len(names):
        raise ValueError('interaction requires kind: operator/hamiltonian and distinct names')
    bindings=interaction.get('bindings',{})
    if not isinstance(bindings,dict) or any(not isinstance(k,str) or not k.isidentifier() or
            not isinstance(v,str) or not v.isidentifier() for k,v in bindings.items()):
        raise ValueError('interaction.bindings maps library field symbols to explicit flavors')
    from tools.feynman_rules import get_rules
    rules=get_rules()['rules']
    sources={};folder=ROOT/'hamiltonian'
    ops=unique(load(folder/'Hamiltonian.txt',sources)+load(folder/'Hamiltonian_hc.txt',sources))
    catalog=unique(load(folder/'Hamiltonian_catalog.txt',sources));terms=[]
    for name in names:
        if kind=='hamiltonian':
            if name not in catalog:raise ValueError('Unknown Hamiltonian: '+name)
            h=catalog[name];file=folder/h['operator_file']
            if file.parent!=folder or file.name not in ('Hamiltonian.txt','Hamiltonian_hc.txt'):raise ValueError('Invalid operator file reference')
            local=unique(load(file,sources));bound=deepcopy(h['bindings'])
            for k,v in bindings.items():
                if k in bound and bound[k]!=v:raise ValueError('Conflicting Hamiltonian flavor binding: '+k)
                bound[k]=v
            for op in h['operators']:
                if op not in local:raise ValueError('Missing catalog operator: '+op)
                terms.append(dict(hamiltonian=name,record=deepcopy(local[op]),bindings=bound))
        elif name in ops:
            terms.append(dict(hamiltonian=None,record=deepcopy(ops[name]),bindings=deepcopy(bindings)))
        elif name.endswith('_current') and name in rules:
            rule=rules[name]
            slots=rule['indices']
            if rule['kind']!='vertex' or any(slots.get(k)!=v for k,v in
                    dict(si='spinor',so='spinor',ci='fundamental',co='fundamental').items()):
                raise ValueError('Current rule needs ordered si/so and ci/co endpoint slots: '+name)
            bound=_current_flavors(kinematics,bindings)
            terms.append(dict(hamiltonian=None,record=dict(name=name,definition=rule),
                              bindings=bound,current_rule=True))
        else:raise ValueError('Unknown operator: '+name)
    return dict(schema='pqcd.resolved_interaction.v1',kind=kind,names=names,terms=terms,sources=sources)


def _current_flavors(kinematics,bindings):
    """Infer field flow, including antiquarks, without selecting a decay channel."""
    balance=Counter()
    for state in kinematics:
        for p in state['partons']:
            name=p['constituent'];anti=name.startswith('anti_')
            flavor=name.removeprefix('anti_')
            if flavor in ('photon','gluon'):continue
            balance[flavor]+=1 if (state['state']=='initial') != anti else -1
    if 'q_in' in bindings or 'q_out' in bindings:
        if not {'q_in','q_out'}<=bindings.keys():
            raise ValueError('Bind both current fields: interaction.bindings.q_in and q_out')
        expected=Counter({k:v for k,v in balance.items() if v})
        expected[bindings['q_out']]+=1;expected[bindings['q_in']]-=1
        if any(expected.values()):raise ValueError('Current flavor binding disagrees with external fermion flow: '+str(dict(balance)))
        return deepcopy(bindings)
    incoming=[k for k,v in balance.items() if v==1]
    outgoing=[k for k,v in balance.items() if v==-1]
    if len(incoming)==len(outgoing)==1 and sum(abs(v) for v in balance.values())==2:
        return dict(bindings,q_in=incoming[0],q_out=outgoing[0])
    raise ValueError('Current field flow is not unique; specify interaction.bindings: {q_in: flavor, q_out: flavor}. External imbalance: '+str(dict(balance)))

def diagram_definitions(resolved):
    if resolved.get('schema')=='pqcd.resolved_interaction_components.v1':
        result=[]
        for branch in resolved['components']:
            for definition in diagram_definitions(branch['resolved']):
                result.append(dict(definition,id=branch['id']+'_'+definition['id']))
        return result
    definitions=[]
    for ti,term in enumerate(resolved['terms']):
        if term.get('current_rule'):
            op=term['record'];rule=op['definition'];bound=term['bindings']
            definitions.append(dict(id=f't{ti}_{op["name"]}',kind='bilinear',rule_id=op['name'],
                rule=deepcopy(rule),ports=[dict(id='f1',field=bound['q_out'],flow='out'),
                    dict(id='f2',field=bound['q_in'],flow='in')],
                dirac=[rule['expression']],color=['alpha','alpha'],operator_name=op['name'],
                hamiltonian_name=None,flavor_bindings=deepcopy(bound),
                coefficient=dict(factor='1',ckm='1',wilson='1'),source='built-in indexed rule',
                external_transfer=True))
            continue
        if term.get('legacy'):
            raise ValueError('Saved current snapshot lacks field-flow bindings; prepare again from its original YAML')
        op=term['record'];text=op['operator'];matches=list(TOKEN.finditer(text))
        if op['type'] in ('electromagnetic_dipole','chromomagnetic_dipole'):
            from operator_vertices import dipole_definitions
            for variant in dipole_definitions(op,term['bindings']):
                suffix='_contact' if variant['kind']=='dipole_contact' else ''
                definitions.append(dict(id=f't{ti}_{op["name"]}'+suffix,**variant,
                    operator_name=op['name'],hamiltonian_name=term['hamiltonian'],
                    flavor_bindings=deepcopy(term['bindings']),
                    coefficient={k:op[k] for k in ('factor','ckm','wilson')},source=op['source']))
            continue
        if not matches:
            raise ValueError('Cannot parse ordered fermion chains in library operator '+op['name']+': '+text)
        if any(x in text for x in ['Sigma[','F_lower[','G_lower[']):raise ValueError('Bosonic vertex adapter missing')
        residue=TOKEN.sub('',text)
        residue=residue.replace('sum[f in {u,d,s,c,b}]','').replace('(3/2)*e[f]*','')
        if re.sub(r'[()\s]','',residue):
            raise ValueError('Unparsed operator expression in '+op['name'])
        q=term['bindings'].get('q')
        if re.search(r'\bq(?:bar)?\[',text) and not q:
            raise ValueError('Library operator '+op['name']+' needs interaction.bindings.q')
        flavors=['u','d','s','c','b'] if 'sum[f in {u,d,s,c,b}]' in text else [None]
        for flavor in flavors:
            ports=[];colors=[]
            for m in matches:
                for field,bar,color in [(m[1],True,m[2]),(m[4],False,m[5])]:
                    field={'f':flavor,**term['bindings']}.get(field,field)
                    if field is None:raise ValueError('Unbound operator field')
                    ports.append(dict(id='f'+str(len(ports)+1),field=field,flow='out' if bar else 'in'))
                    colors.append(color)
            oid=f't{ti}_{op["name"]}'+('_'+flavor if flavor else '')
            definitions.append(dict(id=oid,ports=ports,dirac=[m[3] for m in matches],color=colors,
                operator_name=op['name'],hamiltonian_name=term['hamiltonian'],flavor_bindings=dict(q=q,**({'f':flavor} if flavor else {})),
                coefficient=dict(factor=op['factor'],ckm=op['ckm'],wilson=op['wilson'],operator_weight=('3/2*e_f' if '3/2' in text else '1')),
                source=op['source']))
    return definitions
