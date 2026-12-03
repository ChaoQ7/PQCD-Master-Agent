"""Host-owned physical task selections, separate from LCDA model identifiers.

The host creates these records from user answers.  A generated plan is only a
candidate implementation and must not silently replace the selected particles.
The particle-name aliases below identify individual common particles, never a
whitelist of allowed transitions.  Other particles need explicit constituents.
"""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
import ast
import math
import re
import unicodedata

import sympy as sp


from .particle_catalog import lookup as particle_record, key as particle_key, match_pattern


def _normal_text(text):
    text = str(text)
    text = re.sub(r'\\(?:overline|bar)\s*\{\s*([A-Za-z]+)\s*\}', r'\1bar', text)
    text = re.sub(r'([A-Za-z])\u0304', r'\1bar', text)
    text = unicodedata.normalize('NFKC', text)
    text = text.translate(str.maketrans({'−':'-', '–':'-', 'π':'pi', 'ρ':'rho', 'Λ':'Lambda', 'γ':'photon', '→':'->', '⟶':'->'}))
    text = re.sub(r'\\(?:to|rightarrow)\b', '->', text)
    return text


def _name_key(name):
    return particle_key(_normal_text(name))


def _flavor(value):
    if not isinstance(value,str): raise ValueError('task contract constituents must be explicit particle identifiers')
    value = _normal_text(value).strip().lower()
    value = re.sub(r'^(?:bar\s*|anti[-\s])([a-z]+)$',r'anti_\1',value)
    value = re.sub(r'^([a-z]+)bar$',r'anti_\1',value)
    if not re.fullmatch(r'(?:anti_)?[a-z][a-z0-9_]*',value):
        raise ValueError('Invalid task contract constituent: '+value)
    return value


def _composition(text):
    text=_normal_text(text).strip().replace('+',' ').replace(',',' ')
    text=re.sub(r'\b反\s*([a-z])',r'anti_\1',text)
    pattern=r'(?<![A-Za-z0-9_])(?:anti_[a-z][a-z0-9_]*|[a-z]+bar|[udscbt]|photon)(?![A-Za-z0-9_])'
    tokens=re.findall(pattern,text.lower())
    if not tokens or re.sub(pattern,'',text.lower()).strip():return None
    try:return [_flavor(t) for t in tokens]
    except ValueError:return None


def _coefficient(value):
    """Exact, non-evaluating scalar grammar shared with flavor-component inputs."""
    def read(node):
        if isinstance(node,ast.Constant) and type(node.value) in (int,float):
            if not math.isfinite(node.value):raise ValueError('Nonfinite flavor coefficient')
            return sp.Rational(str(node.value))
        if isinstance(node,ast.Name) and not node.id.startswith('_'):
            return {'I':sp.I,'Pi':sp.pi}.get(node.id,sp.Symbol(node.id))
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.UAdd,ast.USub)):
            return read(node.operand)*(-1 if isinstance(node.op,ast.USub) else 1)
        if isinstance(node,ast.BinOp):
            first,second=read(node.left),read(node.right)
            if isinstance(node.op,ast.Add):return first+second
            if isinstance(node.op,ast.Sub):return first-second
            if isinstance(node.op,ast.Mult):return first*second
            if isinstance(node.op,ast.Div):return first/second
            if isinstance(node.op,ast.Pow):return first**second
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and len(node.args)==1 and not node.keywords:
            function={'Sqrt':sp.sqrt,'sqrt':sp.sqrt,'Sin':sp.sin,'sin':sp.sin,
                      'Cos':sp.cos,'cos':sp.cos,'conjugate':sp.conjugate}.get(node.func.id)
            if function:return function(read(node.args[0]))
        raise ValueError('Unsupported flavor coefficient arithmetic: '+str(value))
    try:result=read(ast.parse(str(value),mode='eval').body)
    except SyntaxError as error:raise ValueError('Invalid flavor coefficient: '+str(value)) from error
    if result.has(sp.zoo,sp.nan,sp.oo,-sp.oo):raise ValueError('Nonfinite flavor coefficient')
    return result


def _components(rows):
    result={}
    for row in rows:
        key=tuple(sorted(_flavor(f) for f in row[1:]))
        result[key]=result.get(key,sp.S.Zero)+_coefficient(row[0])
    return {key:sp.simplify(value) for key,value in result.items() if sp.simplify(value)!=0}


def _same_components(first,second):
    return set(first)==set(second) and all(sp.simplify(first[k]-second[k])==0 for k in first)


def normalize_particle(value):
    """Normalize an identified particle; return None when its identity is ambiguous."""
    if isinstance(value,str):
        text=_normal_text(value).strip()
        match=re.fullmatch(r'(.+?)\s*\(([^()]*)\)\s*',text)
        value={'name':match.group(1).strip(),'constituents':_composition(match.group(2))} if match else {'name':text}
    if not isinstance(value,dict):return None
    allowed={'id','name','constituents','flavor_components'}
    if set(value)-allowed:raise ValueError('task contract particle has unknown fields: '+', '.join(sorted(set(value)-allowed)))
    name=value.get('name')
    if not isinstance(name,str) or not name.strip():return None
    known=particle_record(_normal_text(name))
    parts=value.get('constituents')
    rows=value.get('flavor_components')
    if parts is None and rows is None:
        if known is None:return None
        parts=deepcopy(known.get('constituents'))
        rows=deepcopy(known.get('flavor_components'))
    result={'name':known['name'] if known else name.strip()}
    known_rows=known.get('flavor_components',[[1,*known.get('constituents',[])]]) if known else None
    if parts is not None:
        if not isinstance(parts,list) or not parts:raise ValueError('task contract constituents must be a nonempty list')
        parts=[_flavor(x) for x in parts]
        if known is not None and not _same_components(_components([[1,*parts]]),_components(known_rows)):
            raise ValueError('Task particle '+name+' disagrees with its explicit constituents: '+repr(parts))
        result['constituents']=parts
    if rows is not None:
        if parts is not None:raise ValueError('task contract must use constituents or flavor_components, not both')
        if not isinstance(rows,list) or not rows:raise ValueError('task contract flavor_components must be a nonempty row list')
        result['flavor_components']=[]
        for row in rows:
            if not isinstance(row,list) or len(row)<2:raise ValueError('task contract flavor row is [coefficient, flavor_1, ...]')
            result['flavor_components'].append([row[0],*[_flavor(f) for f in row[1:]]])
        if known is not None and not _same_components(_components(result['flavor_components']),
                                                    _components(known_rows)):
            raise ValueError('Task particle '+name+' disagrees with its explicit flavor components')
    if 'id' in value:result['id']=value['id']
    return result


def normalize_process(value):
    """Normalize {initial, finals} with explicit identities; no channel assumptions."""
    if not isinstance(value,dict) or set(value)-{'initial','finals'}:return None
    initial=normalize_particle(value.get('initial'))
    finals=value.get('finals')
    if initial is None or not isinstance(finals,list) or not finals:return None
    normalized=[];ids=[]
    for i,row in enumerate(finals,1):
        part=normalize_particle(row)
        if part is None:return None
        sid=part.get('id','final'+str(i))
        if not isinstance(sid,str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',sid) or sid=='initial':
            raise ValueError('Invalid final-state task contract ID: '+repr(sid))
        part['id']=sid;normalized.append(part);ids.append(sid)
    if len(ids)!=len(set(ids)):raise ValueError('Duplicate final-state task contract IDs')
    return {'initial':initial,'finals':normalized}


_PARTICLE_PATTERN = match_pattern()


def parse_process_answer(answer):
    """Read an unambiguous process answer, including trailing task descriptions.

    Missing charges, multiple physical final particles, or unrecognized labels
    return None.  The host must ask for the missing identity, never adopt a plan
    generated later as evidence of what the user selected.
    """
    if isinstance(answer,dict):return normalize_process(answer)
    if not isinstance(answer,str):return None
    if answer.lstrip().startswith('{'):
        import json
        try:return normalize_process(json.loads(answer))
        except (ValueError,TypeError):return None
    text=_normal_text(answer)
    # A terminal choice may put both compositions after the process, e.g.
    # B- -> K- (initial anti_u b, final s anti_u).  That is a global process
    # annotation, not a constituent list belonging only to the adjacent K-.
    labelled={};process_annotations=set()
    label_pattern=re.compile(
        r'(?:价夸克\s*)?(初态|初始(?:态)?|末态|最终(?:态)?|initial|final)'
        r'(?=\s|[:=]|anti_|[udscbt](?:\s|\+|$))\s*'
        r'(?:(?:的\s*)?(?:价夸克|组成|组分|部分子)\s*)?[:=]?\s*',re.I)
    for annotation in re.findall(r'\(([^()]*)\)',text):
        labels=list(label_pattern.finditer(annotation))
        if not labels:
            # A choice can put both flavor lists in one trailing annotation:
            # B- -> K- (anti_u b -> anti_u s). Check each list against its
            # own hadron instead of treating the whole annotation as K's list.
            flavor_text=re.split(r'[,;]\s*(?:即|对应|跃迁|corresponding\b|transition\b|which\b|where\b|with\b)',
                                 annotation,maxsplit=1,flags=re.I)[0]
            sides=re.split(r'\s*(?:->|\bto\b|到|至)\s*',flavor_text,flags=re.I)
            if len(sides)==2:
                parts=[_composition(side) for side in sides]
                if all(parts):
                    for role,values in zip(('initial','final'),parts):
                        if role in labelled and Counter(labelled[role])!=Counter(values):
                            raise ValueError('Task process has conflicting '+role+' constituent annotations')
                        labelled[role]=values
                    process_annotations.add(annotation)
        for i,label in enumerate(labels):
            role='initial' if label.group(1).lower() in {'初态','初始','初始态','initial'} else 'final'
            segment=annotation[label.end():labels[i+1].start() if i+1<len(labels) else len(annotation)]
            bracket=re.search(r'(?:constituents|价夸克|组[成分])\s*[:=]?\s*\[([^\[\]]+)\]',segment,re.I)
            segment=(bracket[1].replace('"','').replace("'",'') if bracket else
                     re.split(r'[,;]',segment,maxsplit=1)[0]).strip()
            parts=_composition(segment)
            if parts is None:
                # Library identifiers following initial/final are not flavor
                # declarations. The charged hadron labels remain authoritative.
                if re.fullmatch(r'[A-Z][A-Za-z0-9_]*',segment):continue
                raise ValueError('Task process '+role+' annotation has no explicit constituent list: '+segment)
            if role in labelled and Counter(labelled[role])!=Counter(parts):
                raise ValueError('Task process has conflicting '+role+' constituent annotations')
            labelled[role]=parts

    def apply_labels(process):
        if process is None:return None
        if 'final' in labelled and len(process['finals'])!=1:return None
        for role,parts in labelled.items():
            particle=process['initial'] if role=='initial' else process['finals'][0]
            if 'constituents' in particle and Counter(particle['constituents'])!=Counter(parts):
                raise ValueError('Task particle '+particle['name']+
                    ' disagrees with its explicit constituents: '+repr(parts))
            particle['constituents']=parts
        return normalize_process(process)

    split=re.split(r'\s*(?:->|\bto\b|到|至)\s*',text,maxsplit=1,flags=re.I)
    if len(split)!=2:return None
    # Stop at task prose. A later m_B+m_pi expression is not another external
    # particle B+; scanning the whole request used to erase explicit channels.
    right_text=split[1];depth=0
    for i,character in enumerate(right_text):
        if character=='(':depth+=1
        elif character==')':depth=max(0,depth-1)
        elif depth==0 and (character in '的，,。；;\n' or
                          right_text.startswith(('形状因子','衰变振幅','分支比','直接CP'),i)):
            if character in '，,':
                remainder=right_text[i+1:].lstrip();following=_PARTICLE_PATTERN.match(remainder)
                if following and not remainder[following.end():].startswith('>'):continue
            right_text=right_text[:i];break
    # Unknown named states are allowed when the user supplies their actual
    # constituents. This is identity parsing, not a process registry.
    def explicit_side(value):
        found=[]
        for match in re.finditer(r'([A-Za-z][A-Za-z0-9_+\-]*)\s*\(([^()]*)\)',value):
            parts=_composition(match.group(2))
            if parts:found.append({'name':match.group(1),'constituents':parts})
        return found
    left_explicit,right_explicit=explicit_side(split[0]),explicit_side(right_text)
    if left_explicit and right_explicit:
        return apply_labels(normalize_process({'initial':left_explicit[0],
            'finals':[dict(value,id='final'+str(i)) for i,value in enumerate(right_explicit,1)]})) if len(left_explicit)==1 else None
    left=list(_PARTICLE_PATTERN.finditer(split[0]));right=list(_PARTICLE_PATTERN.finditer(right_text))
    if len(left)!=1 or not right:return None
    cursor=0
    for match in right:
        if right_text[cursor:match.start()].strip(' +,，\t'):
            return None  # Never silently omit an unknown final particle.
        cursor=match.end()
    tail=right_text[cursor:].strip()
    if tail and not re.match(r'(?i)^(?:for\b|at\b|with\b|using\b|form[ -]?factors?\b|BR\b|CPV\b|q\s*\^?2\b)',tail):
        return None
    def particle(match):
        item={'name':match.group(1).strip()}
        if match.group(2):
            annotation=match.group(2)[1:-1]
            parts=_composition(annotation)
            if parts:item['constituents']=parts
            elif label_pattern.search(annotation) or annotation in process_annotations:
                pass  # The role-labelled lists are checked against both states.
            elif re.search(r'(?<![A-Za-z0-9_])(?:anti_[a-z]+|[a-z]+bar|[udscbt]|photon)(?![A-Za-z0-9_])',annotation,re.I):
                return None  # Do not silently discard a malformed flavor list.
            # Pure prose after an otherwise known name does not change its
            # identity; normalize_particle still refuses an unknown name.
        return normalize_particle(item)
    first=particle(left[0]);finals=[particle(match) for match in right]
    if first is None or any(p is None for p in finals):return None
    return apply_labels(normalize_process({'initial':first,'finals':[dict(p,id='final'+str(i)) for i,p in enumerate(finals,1)]}))


def normalize_observable(name):
    text=_normal_text(name).lower().replace('₊','+').replace('₀','0')
    text=re.sub(r'[_\s{}^$]','',text)
    if text in {'f+','fplus'}:return 'Fplus'
    if text in {'f0','fzero'}:return 'F0'
    if text in {'ft','ftensor'}:return 'FT'
    return str(name).strip()


def _actual_components(state):
    rows=state.get('flavor_components')
    if rows is None:return _components([[1,*[p['constituent'] for p in state['partons']]]])
    return _components(rows)


def _points(value):
    if value is None:return None
    values=value if isinstance(value,list) else [value]
    if not values or any(type(x) not in (int,float) or not math.isfinite(x) for x in values):
        raise ValueError('task contract q2_points_GeV2 must contain finite numbers')
    return values


def validate_contract(plan,strategy,contract):
    """Reject changes to host-frozen physical selections, independent of LCDA names."""
    if contract is None:return []
    if not isinstance(contract,dict):raise ValueError('task_contract must be a mapping owned by the host')
    checks=[]
    if 'process' in contract:
        process=normalize_process(contract['process'])
        if process is None:raise ValueError('task_contract.process has no unambiguous physical identities')
        actual={s['state']:s for s in plan['kinematics']['states']}
        expected={'initial':process['initial'],**{s['id']:s for s in process['finals']}}
        if set(actual)!=set(expected):raise ValueError('plan.kinematics.states: process differs from the confirmed task contract')
        for sid,particle in expected.items():
            supports=_actual_components(actual[sid])
            wanted=(_components([[1,*particle['constituents']]]) if 'constituents' in particle else
                    _components(particle['flavor_components']))
            if not _same_components(supports,wanted):
                raise ValueError('plan.kinematics.states.'+sid+'.partons: actual constituents '+
                    repr({k:str(v) for k,v in supports.items()})+' differ from confirmed '+particle['name']+' '+repr({k:str(v) for k,v in wanted.items()}))
        checks.append(dict(kind='task.process',status='pass',location='plan.kinematics.states',detail='actual constituents match the host-frozen physical process'))
    if 'observables' in contract:
        wanted={normalize_observable(x) for x in contract['observables']}
        found={normalize_observable(name) for d in strategy.get('matrix_element_definitions') or [] for name in d.get('observables',{})}
        if wanted!=found:
            raise ValueError('strategy.matrix_element_definitions[].observables: targets differ from confirmed task; expected '+repr(sorted(wanted))+', got '+repr(sorted(found)))
        checks.append(dict(kind='task.observables',status='pass',location='strategy.matrix_element_definitions[].observables',detail='requested observables match the host-frozen task'))
    wanted=_points(contract.get('q2_points_GeV2'))
    if wanted is not None:
        if len(wanted)!=1:
            raise ValueError('task_contract.q2_points_GeV2: a single run computes one point; expand a scan into separate runs with separately frozen points')
        numerical=plan.get('output',{}).get('numeric_parameters',{})
        provided=numerical.get('q2_points_GeV2')
        if provided is None:provided=numerical.get('q2_GeV2',numerical.get('q2'))
        if provided is None:provided=numerical.get('symbols',{}).get('q2',numerical.get('symbols',{}).get('q2_GeV2'))
        if provided is None:provided=plan.get('kinematics',{}).get('constraints',{}).get('q2')
        if isinstance(provided,str):
            # A symbolic task declaration must be evaluated using the actual
            # bound parameters. A self-consistent symbolic constraint is not
            # evidence that it describes the point the user selected.
            from .convolution_coordinates import scalar
            from .planning_kinematics import numeric_symbols
            expression=scalar(provided.replace('^','**'))
            bindings=numeric_symbols(plan)[0]
            for _ in range(len(bindings)+1):
                updated=expression.subs(bindings,simultaneous=True)
                if updated==expression:break
                expression=updated
            if expression.free_symbols:
                raise ValueError('plan.kinematics.constraints.q2: cannot verify the confirmed numerical point; unresolved symbols '+
                                 ', '.join(sorted(map(str,expression.free_symbols))))
            try:provided=float(expression)
            except (TypeError,ValueError,OverflowError) as error:
                raise ValueError('plan.kinematics.constraints.q2: expected a finite real point') from error
        if type(provided) in (int,float) or isinstance(provided,list):
            got=_points(provided)
            if len(got)!=len(wanted) or any(abs(a-b)>1e-10*max(1,abs(a),abs(b)) for a,b in zip(got,wanted)):
                raise ValueError('plan.output.numeric_parameters.q2_GeV2: point differs from the confirmed task')
        elif provided is None:
            raise ValueError('plan.output.numeric_parameters.q2_GeV2: missing confirmed numerical point')
        else:
            raise ValueError('plan.output.numeric_parameters.q2_GeV2: invalid confirmed numerical point')
        checks.append(dict(kind='task.q2',status='pass',location='plan.output.numeric_parameters',detail='numerical point declaration matches the host-frozen task; actual invariants still require validation'))
    if 'interaction' in contract:
        expected=contract['interaction'];actual=plan.get('interaction',{})
        if isinstance(expected,list):expected={'names':expected}
        if not isinstance(expected,dict):raise ValueError('task_contract.interaction must be a mapping or name list')
        for key,value in expected.items():
            if key=='names':
                same=set(value)==set(actual.get(key,[]))
            else:same=value==actual.get(key)
            if not same:raise ValueError('plan.interaction.'+key+': differs from confirmed task')
    return checks
