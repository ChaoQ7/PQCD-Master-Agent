"""Select a complete Hamiltonian by net flavor and external process class."""
from collections import Counter
from copy import deepcopy
import hashlib
import json
from pathlib import Path

from .particle_catalog import lookup

ROOT=Path(__file__).resolve().parents[1]
CATALOG=ROOT/'library/hamiltonian/Hamiltonian_catalog.txt'
QUARKS={'u','d','s','c','b','t'}


def _net(parts):
    result=Counter()
    for value in parts:
        anti=value.startswith('anti_');f=value.removeprefix('anti_')
        if f in QUARKS:result[f]+=-1 if anti else 1
    return {f:n for f,n in sorted(result.items()) if n}


def particle_flavor(particle):
    parts=particle.get('constituents')
    if parts is not None:return _net(parts)
    rows=particle.get('flavor_components') or []
    if not rows:raise ValueError('No registered composition for '+particle['name'])
    signatures=[_net(row[1:]) for row in rows]
    if any(s!=signatures[0] for s in signatures):
        raise ValueError('Flavor components do not share a unique net flavor: '+particle['name'])
    return signatures[0]


def flavor_change(process):
    """N_f(final)-N_f(initial), with N_f=n_quark-n_antiquark."""
    result=Counter()
    for particle,sign in [(process['initial'],-1),*((p,1) for p in process['finals'])]:
        for f,n in particle_flavor(particle).items():result[f]+=sign*n
    return {f:n for f,n in sorted(result.items()) if n}


def process_class(process):
    finals=process['finals'];kinds=[];leptons=[];neutrinos=[]
    for p in finals:
        row=lookup(p['name']);kind=(row or {}).get('kind','hadron');kinds.append(kind)
        if kind=='charged_lepton':leptons+=p['constituents']
        if kind=='neutrino':neutrinos+=p['constituents']
    if leptons and neutrinos:
        if len(leptons)!=1 or len(neutrinos)!=1:raise ValueError('Unregistered charged-current lepton multiplicity')
        lepton=leptons[0];neutrino=neutrinos[0];anti=lepton.startswith('anti_')
        f=lepton.removeprefix('anti_')
        if neutrino!=('nu_'+f if anti else 'anti_nu_'+f):raise ValueError('Lepton and neutrino flavors or charge-conjugation directions do not match')
        return 'charged_current_leptonic',1 if anti else -1
    if leptons:
        if len(leptons)!=2 or sorted(leptons)!=sorted([leptons[0].removeprefix('anti_'),'anti_'+leptons[0].removeprefix('anti_')]):
            raise ValueError('Charged-lepton pair must be a flavor-matched particle/antiparticle pair')
        return 'charged_lepton_pair',None
    if neutrinos:
        if len(neutrinos)!=2 or sorted(neutrinos)!=sorted([neutrinos[0].removeprefix('anti_'),'anti_'+neutrinos[0].removeprefix('anti_')]):
            raise ValueError('Neutrino pair must be flavor matched')
        return 'neutrino_pair',None
    if 'photon' in kinds:
        if kinds.count('photon')!=1:raise ValueError('No registered two-photon Hamiltonian category')
        return 'radiative',None
    return 'nonleptonic',None


def select(process, explicit=None):
    change=flavor_change(process);category,lepton_sign=process_class(process)
    rows=json.loads(CATALOG.read_text(encoding='utf-8'))
    candidates=[]
    for row in rows:
        condition=row.get('selection',{})
        if condition.get('flavor_change')!=change or condition.get('process_class')!=category:continue
        if 'charged_lepton_sign' in condition and condition['charged_lepton_sign']!=lepton_sign:continue
        if explicit:
            if row['name']!=explicit:continue
        elif not condition.get('automatic',False):continue
        candidates.append(row)
    if len(candidates)!=1:
        raise ValueError('Hamiltonian selection is '+('ambiguous' if candidates else 'unavailable')+
                         ': flavor_change='+str(change)+', process_class='+category+
                         (', explicit='+explicit if explicit else '')+'; matches='+str([r['name'] for r in candidates]))
    row=candidates[0]
    return dict(schema='pqcd.flavor-selection.v1',flavor_change=change,process_class=category,
                hamiltonian=row['name'],operators=deepcopy(row['operators']),bindings=deepcopy(row['bindings']),
                weak_parameter_profiles=deepcopy(row['weak_parameters']),
                condition=deepcopy(row['selection']),catalog_sha256=hashlib.sha256(CATALOG.read_bytes()).hexdigest(),
                selection='explicit_validated' if explicit else 'unique_automatic_match')


def catalog():
    return [dict(name=r['name'],**deepcopy(r['selection']),operators=deepcopy(r['operators']))
            for r in json.loads(CATALOG.read_text(encoding='utf-8'))]
