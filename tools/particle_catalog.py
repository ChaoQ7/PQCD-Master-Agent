"""Standard physical identities, separate from wave-function model labels."""
from copy import deepcopy
import json
from pathlib import Path
import re
import unicodedata

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'resources/planning/particles.json'
STANDARD_NAMES=ROOT/'resources/planning/PARTICLES.md'


def key(value):
    text=str(value)
    text=re.sub(r'\\(?:overline|bar)\s*\{\s*([A-Za-z]+)\s*\}',r'\1bar',text)
    text=re.sub(r'([A-Za-z])\u0304',r'\1bar',text)
    text=unicodedata.normalize('NFKC',text).translate(str.maketrans({'π':'pi','ρ':'rho','γ':'photon','−':'-','–':'-','Λ':'Lambda'}))
    text=text.strip().lower().replace('$','')
    text=re.sub(r'[_\s{}^]','',text)
    for old,new in [('minus','-'),('plus','+'),('zero','0')]:text=text.replace(old,new)
    for stem in ('bs','b','k','d','ds'):
        text=text.replace('anti-'+stem,stem+'bar').replace('anti'+stem,stem+'bar')
    for stem in ('b','bs','k','d'):
        text=text.replace(stem+'0bar',stem+'bar0')
    return text


def records():
    data=json.loads(DATA.read_text(encoding='utf-8'))
    if data.get('schema')!='pqcd.particles.v1':raise ValueError('Invalid standard particle catalog')
    return data['particles']


def lookup(name):
    wanted=key(name)
    found=[r for r in records() if wanted in {key(r['name']),*(key(a) for a in r.get('aliases',[]))}]
    if len(found)>1:raise ValueError('Ambiguous standard particle alias: '+str(name))
    return deepcopy(found[0]) if found else None


def match_pattern():
    names=set()
    for row in records():
        for name in [row['name'],*row.get('aliases',[])]:
            name=unicodedata.normalize('NFKC',name)
            names.add(name)
            # Conventional TeX/subscript notation does not create another identity.
            names.add(name.replace('0','_0'))
    options='|'.join(re.escape(n)+(r'(?![A-Za-z0-9_])' if n[-1] not in '+-' else '')
                     for n in sorted(names,key=lambda n:(-len(n),n)))
    return re.compile(r'(?<![A-Za-z0-9_])('+options+r')\s*(\([^()]*\))?',re.I)


def catalog():
    return dict(schema='pqcd.particles.v1',standard_names_file=str(STANDARD_NAMES),particles=records(),
                rule='Use the standard physical name. Constituents, net flavor and model candidates are program data, not model input.')
