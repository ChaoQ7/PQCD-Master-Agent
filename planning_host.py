"""Host-owned task facts and canonical structured drafts for the standalone UI.

Only real user messages/answers supply task facts. A model's draft, review or
description is never evidence that the user selected a different physical task.
"""
from copy import deepcopy
import json
import math
from pathlib import Path
import re

import yaml


def observables(text):
    value = str(text).replace('₊', 'plus').replace('₀', '0').replace('＋', 'plus')
    pair_pattern=r'(?<![A-Za-z0-9_])F_(?:perp_T|parallel_T|0_T_prime|0_prime|t_prime|0_T|perp|parallel|0|t)(?![A-Za-z0-9_])'
    pair=list(dict.fromkeys(re.findall(pair_pattern,value)))
    value=re.sub(pair_pattern,' ',value)
    patterns = [('Fplus', r'(?i)(?<![A-Za-z])f[_\s]*(?:plus|\+)'),
                ('F0', r'(?i)(?<![A-Za-z])f[_\s]*(?:zero|0)(?![A-Za-z0-9_])'),
                ('FT', r'(?i)(?<![A-Za-z])f[_\s]*t(?![A-Za-z0-9_])')]
    return [name for name, pattern in patterns if re.search(pattern, value)]+pair


def redundant_strategy_question(question, choices=None, setting=None):
    """Block obsolete strategy choices, keeping actual physical inputs askable."""
    if setting in {'process','q2','engine','algebra_backend'}:return None
    text=str(question);options=choices or []
    combined=text+' '+ ' '.join(options)
    if re.search(r'坐标系|坐标约定|坐标顺序|分量顺序|(?:采用|使用|选择).{0,6}光锥(?:坐标)?|初态静止系|初态.{0,8}参考系',text):
        return 'calculation_reduction 固定使用光锥坐标 [plus, minus, x, y] 和初态静止系，不再询问这些约定。'
    if re.search(r'(?i)\bgs_power\b|g_?s\s*(?:的幂|幂次)',text):
        return '硬散射耦合阶次由用户指定的圈数、实际算符和连通图确定。'
    if re.search(r'分[子母].{0,10}横动量|(?:u[、,，/]d[、,，/]s|轻夸克).{0,10}质量|m_b.{0,10}(?:M_initial|初态质量)',text):
        return '硬核默认分子横动量取零、分母保留，u/d/s 质量取零，初态含 b 时用初强子质量替换硬核 m_b。'
    if re.search(r'(?i)p\s*qcd.{0,12}约化|标准(?:交换)?拓扑约化',text):
        return 'pQCD 两个约化开关固定开启，实际适用性由既有图判据判断，不再询问开关。'
    if re.search(r'交付(?:范围|模式)|仅解析|只生成程序|只要程序|解析.*(?:还是|或).*数值|数值.*(?:还是|或).*解析',combined):
        return '独立版固定完成五步并交付全部中间产物和数值结果，不再询问交付模式。'
    # Choosing the actual insertion or the physical meaning of a two-pion
    # state is different from choosing coefficients within a fixed definition.
    if re.search(r'相互作用|哪(?:个|种|些).*流|选择.*流',text):
        return None
    if re.search(r'哈密顿量|非轻子|衰变振幅|S/P|电荷|初末态|线形|硬核|传播子|(?i:GS|BW|Bugg|LASS)|N_pair|Nππ',combined):
        return None
    if re.search(r'S\s*波',combined) and re.search(r'P\s*波',combined):
        return None
    form_factor=bool(re.search(r'形状因子|(?i:form[ -]?factors?)',text) or observables(text))
    named_options=bool(options) and all(observables(value) for value in options)
    if (form_factor and re.search(r'哪|选择|选取|组合|全部|全套|哪些|确认|定义|归一化|抽取|提取方式|方法',text)
            or setting=='observables' and (form_factor or named_options)):
        return '形状因子定义和抽取方式已内置；按计划初末态及所选流计算对应完整组，不再询问组合。用户主动指定子集时沿用真实选择。'
    return None


def q2_points(text, *, answer=False):
    value = str(text).replace('²', '2').replace('^', '')
    number = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
    sequence = number+r'(?:\s*[,，、]\s*'+number+r')*'
    match = re.search(r'(?i)q\s*2\s*(?:=|为|取|是|：|:)\s*\[?\s*('+sequence+r')', value)
    if match:
        # A range without explicit points/step is not a single-point task.
        if re.match(r'\s*(?:到|至|~|…|–|-)\s*'+number, value[match.end():]): return None
        return [float(x) for x in re.findall(number,match.group(1))]
    if answer and re.fullmatch(r'\s*\[?\s*'+sequence+r'\s*\]?\s*(?:GeV2)?\s*', value, re.I):
        return [float(x) for x in re.findall(number,re.sub(r'(?i)GeV2','',value))]
    return None


def pair_mass_GeV(text, *, answer=False):
    """Read a single positive mass from the user's text, independent of q²."""
    value = re.sub(r'\\[()\[\]]|\$', '', str(text))
    value = re.sub(r'\\(?:mathrm|text)\{GeV\}', 'GeV', value, flags=re.I)
    value = value.replace(r'\omega','ω').replace(r'\,',' ').replace('−','-')
    number = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
    label = r'(?:ω|\bomega\b|双介子不变质量)'
    unit = r'GeV(?![A-Za-z]|\s*(?:[²³23]|\^))'
    separator = r'(?:=|取|为|：|:)'
    range_tail = r'\s*(?:到|至|~|～|–|—|-)\s*'+number
    named = re.finditer(label+r'\s*'+separator+r'\s*('+number+r')(?![\d.eE])',value,re.I)
    values = {float(match[1]) for match in named
              if not re.match(r'\s*GeV\s*(?:[²³23]|\^)|'+range_tail,value[match.end():],re.I)}
    if answer:
        if re.search(number+range_tail,value):
            return None
        bare = re.fullmatch(r'\s*(?:'+label+r'\s*)?'+separator+r'?\s*('+number+r')\s*(?:'+unit+r')?\s*',value,re.I)
        if bare:
            values.add(float(bare[1]))
        measurements = re.findall(r'(?<![A-Za-z0-9_.+\-])('+number+r')\s*'+unit,value,re.I)
        values.update(map(float,measurements))
    if len(values)==1:
        mass = next(iter(values))
        if math.isfinite(mass) and mass>0:
            return mass
    return None


def mass_facts(text):
    """Only explicit external-mass choices, never a draft's approximations."""
    value = str(text).replace('π','pi').replace('²','2').replace('^','')
    facts = {}
    if re.search(r'(?:不采用|不用|不要|拒绝).{0,6}(?:LO\s*)?大反冲',value):
        facts['kinematics_scheme']='custom'
    for clause in re.split(r'[。；;，,\n]',value):
        if re.search(r'(?:不(?:要)?|不能|不可|无需|拒绝).{0,12}忽略[^。；;\n]{0,35}(?:外态|末态|m_?(?:pi|K|P)|(?:pi|K).{0,6}质量)',clause):
            facts['massless_states'] = []
        elif re.search(r'忽略(?:两个|两种)末态(?:粒子|强子|介子)?的?质量',clause):
            facts['massless_states'] = ['final1','final2']
        elif re.search(r'忽略[^。；;\n]{0,35}(?:外态|末态|m_?(?:pi|K|P)|(?:pi|K).{0,6}质量)',clause):
            facts['massless_states'] = ['final1']
        elif re.search(r'保留[^。；;\n]{0,20}(?:末态|外态|pi|K)[^。；;\n]{0,10}(?:完整)?质量',clause):
            facts['massless_states'] = []
    if re.search(r'(?:采用|选择|使用|按).{0,8}完整质量|(?:采用|选择|使用).{0,8}其他近似',value):
        facts['kinematics_scheme']='custom'
    number = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
    overrides = {}
    for sid, pattern in [('initial',r'(?:m_B|mB|初态质量)'),('final1',r'(?:m_pi|mpi|m_K|mK|末态质量)')]:
        match = re.search(pattern+r'\s*(?:=|为|：|:)\s*('+number+r')',value)
        if match: overrides[sid] = float(match.group(1))
    if overrides: facts['mass_overrides'] = overrides
    hard = {}
    if re.search(r'分子[^。；;\n]{0,20}(?:横动量[^。；;\n]{0,14}(?:为零|取零|置零|=0)|k_?T\s*=\s*0)|k_?T\s*=\s*0\s*于分子',value,re.I):hard['numerator_transverse_zero']=True
    if re.search(r'分母[^。；;\n]{0,12}保留[^。；;\n]{0,10}横动量',value):hard['denominator_transverse_retained']=True
    if re.search(r'分子\s*x_?B\s*=\s*0|(?:分子[^。；;\n]{0,16})?初态小分数\s*(?:取零|为零|置零|=\s*0)',value,re.I):hard['numerator_initial_fraction_zero']=True
    if re.search(r'm_b\s*(?:=|取|取为|设为)\s*(?:m_B|M)\b',value):hard['heavy_mass_equal_hadron']=True
    flavors=re.findall(r'(?<![A-Za-z])m_([udsc])\s*=\s*0',value)
    if flavors:hard['massless_quark_flavors']=sorted(set(flavors))
    if hard:facts['hard_approximations']=hard
    return facts


def apply_kinematics_defaults(contract):
    """Apply the user's default to matching declared valence structures.

    This fills planning choices only; it derives no amplitudes and never
    changes explicit overrides, multi-hadron states or unknown representations.
    """
    process=contract.get('process') or {}
    initial=process.get('initial',{}).get('constituents',[])
    finals=process.get('finals',[])
    if len(initial)!=2 or len(finals)!=1:return contract
    final=finals[0];parts=final.get('constituents',[])
    from tools.particle_catalog import lookup
    if (lookup(final['name']) or {}).get('daughters'):return contract
    flavors=lambda items:[name.removeprefix('anti_') for name in items]
    heavy=[name for name in flavors(initial) if name in {'b','c'}]
    if len(heavy)!=1 or len(parts)!=2 or not set(flavors(parts))<={'u','d','s'}:return contract
    if contract.get('kinematics_scheme')=='custom':return contract
    if 'massless_states' in contract and final['id'] not in contract['massless_states']:return contract
    policy=json.loads((Path(__file__).resolve().parent/'resources/planning/kinematics_defaults.json').read_text())
    if policy['scheme']!='large_recoil':return contract
    selected=policy['two_valence_heavy_to_light']
    contract.setdefault('kinematics_scheme','large_recoil')
    contract.setdefault('kinematics_source',policy['source'])
    if selected['massless_final_kinematics']:contract.setdefault('massless_states',[final['id']])
    hard=contract.setdefault('hard_approximations',{})
    for name in ('numerator_transverse_zero','numerator_initial_fraction_zero',
                 'denominator_transverse_retained','heavy_mass_equal_hadron'):
        hard.setdefault(name,selected[name])
    if selected['light_quark_masses']=='zero':
        hard.setdefault('massless_quark_flavors',sorted(set(flavors(initial+parts))&{'u','d','s'}))
    return contract


def _answer_facts(question, answer, setting, saved=None):
    """Host-saved structured facts survive later wording/parser changes."""
    if isinstance(saved,dict) and saved:
        facts=deepcopy(saved)
        if 'process' in facts:
            from tools.task_contract import normalize_process
            process=normalize_process(facts['process'])
            if process is None:raise ValueError('Invalid saved physical process')
            facts['process']=process
        return facts
    return fact_from_answer(question,answer,setting)


def fact_from_answer(question, answer, setting=None):
    from tools.task_contract import parse_process_answer
    question = str(question)
    kind = setting
    if kind is None:
        if ('通道' in question or '初末态' in question) and ('B' in question or '→' in question): kind='process'
        elif '形状因子' in question and ('哪些' in question or '哪个' in question or '组合' in question): kind='observables'
        elif re.search(r'(?i)q\s*(?:²|\^?2)', question): kind='q2'
    if kind in {'process','observables','q2'} and re.search(r'由你选择|你来选|授权.*选择|自行选择|由.*决定',str(answer)):
        return {'delegations':{kind:True}}
    if kind == 'process':
        process = parse_process_answer(answer)
        return {'process': process} if process else {}
    if kind == 'observables':
        found = observables(answer)
        # Non-P→P targets are explicit identifiers too: do not make the
        # product depend on three hard-coded form-factor names.
        text=str(answer).strip()
        if text.startswith('['):
            try:
                values=json.loads(text)
                if isinstance(values,list) and values and all(isinstance(x,str) and x.strip() for x in values):found=values
            except (ValueError,TypeError):pass
        elif not found:
            values=re.split(r'[,，、;；]|\s+和\s+|\s+and\s+',text)
            values=[x.strip() for x in values if x.strip()]
            if values and all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_+\-]*',x) for x in values):found=values
        return {'observables': found} if found else {}
    if kind == 'q2':
        points = q2_points(answer, answer=True)
        return {'q2_points_GeV2': points} if points is not None else {}
    if kind == 'calculation_type':
        return {key:value for key,value in interaction_facts(answer).items() if key=='calculation_kind'}
    if kind == 'partial_wave':
        wave = partial_wave(answer)
        return {'partial_wave':wave} if wave else {}
    if kind == 'pair_mass':
        mass = pair_mass_GeV(answer,answer=True)
        return {'mass_overrides':{'final1':mass}} if mass is not None else {}
    # A short acceptance refers to the physical approximation the user saw in
    # this question. A refusal cannot authorize the question's proposed choice.
    denied = bool(re.search(r'不采用|不同意|不要|不按|拒绝|否|\bno\b',str(answer),re.I))
    accepted = not denied and bool(re.search(r'采用|同意|上述|按此|可以|确认|yes', str(answer), re.I))
    if kind=='approximations' and denied:
        return dict(mass_facts(str(answer)),kinematics_scheme='custom')
    return mass_facts(str(answer)+(('；'+question) if accepted else ''))


def setting_choice(text, field):
    """Read an affirmative selection, excluding explicitly refused options."""
    patterns = ({'native':r'C\+\+|\bnative\b|\bcpp\b','sympy':r'\bsympy\b'} if field=='engine'
                else {'general':r'\bgeneral\b','helicity':r'\bhelicity\b'})
    choices=set()
    for clause in re.split(r'[，,。；;\n]',str(text)):
        for name,pattern in patterns.items():
            for match in re.finditer(pattern,clause,re.I):
                prefix=clause[max(0,match.start()-14):match.start()]
                if re.search(r'(?:不要|不用|不选|不使用|拒绝|排除|not|no)\s*$',prefix,re.I):continue
                choices.add(name)
    return next(iter(choices)) if len(choices)==1 else None


def is_task_instruction(text):
    value=str(text)
    if re.search(r'不要(?:再)?计算|不计算|先不算|暂停|停止|取消',value):return False
    if re.search(r'上次|刚刚|之前|为什么|为何|哪里错|检查记录|看看.*结果',value):
        return bool(re.search(r'现在计算|开始计算|重新计算|改算',value))
    return True


def same_process(first, second):
    """Reconfirming constituent order does not start a different task."""
    from tools.task_contract import normalize_process
    def canonical(value):
        result=normalize_process(value)
        if result is None:return None
        for particle in [result['initial'],*result['finals']]:
            if 'constituents' in particle:particle['constituents']=sorted(particle['constituents'])
            if 'flavor_components' in particle:
                particle['flavor_components']=sorted([[str(row[0]),*sorted(row[1:])]
                    for row in particle['flavor_components']])
        result['finals']=sorted(result['finals'],key=lambda row:row['id'])
        return result
    return canonical(first)==canonical(second)


def interaction_facts(text):
    """Only human text can authorize a restricted operator contribution."""
    value=str(text);facts={}
    explicit=list(dict.fromkeys(re.findall(r'(?<![A-Za-z0-9_])(?:H_[A-Za-z0-9_]+|O(?:[1-9][0-9]*[A-Za-z0-9_]*|_[A-Za-z0-9_]+))(?![A-Za-z0-9_])',value)))
    if explicit:facts['interaction_request']=explicit
    if re.search(r'形状因子|form[ _-]?factor',value,re.I):facts['calculation_kind']='form_factor'
    elif re.search(r'非轻子|辐射|半轻子|衰变|\bBR\b|\bCPV\b|branching|decay|amplitude|振幅',value,re.I):facts['calculation_kind']='decay'
    return facts


def partial_wave(text):
    found = {wave.upper() for wave in re.findall(r'(?<![A-Za-z0-9_])([SPD])\s*(?:[- ]?wave|波)',str(text),re.I)}
    return next(iter(found)) if len(found)==1 else None


def charged_pion_pair(process):
    return bool(process and [p['name'] for p in process['finals']] == ['pi+', 'pi-'])


def reduced_pair_projector(contract):
    finals = (contract.get('process') or {}).get('finals',[])
    if contract.get('calculation_kind')=='form_factor' and len(finals)==1:
        from tools.particle_catalog import lookup
        return (lookup(finals[0]['name']) or {}).get('reduced_form_factor_lcda')
    return None


def result_only_followup(text):
    """Recognize a request to re-display the saved results as moduli."""
    return re.fullmatch(
        r'\s*(?:请\s*)?(?:我(?:只|想)?要|只?给(?:我)?看?|只?显示|只?输出)?\s*'
        r'(?:形状因子的?)?\s*(?:绝对值|模长|模值|模结果)\s*(?:结果|就行|就好)?[。！!？?\s]*',
        text,
    ) is not None


def contract_from_messages(messages, *, include_result_format=False):
    """Rebuild from trusted turns, including historical ask_user tool replies."""
    from tools.task_contract import parse_process_answer
    contract = {}; calls = {}; names = {}
    for message in messages:
        role = message.get('role')
        if role == 'user':
            text = str(message.get('content') or '')
            if not is_task_instruction(text):continue
            # A clearly new computation begins a new task; previous engine/mode
            # preferences are held separately by the session.
            process = parse_process_answer(text)
            facts = interaction_facts(text)
            kind = facts.get('calculation_kind')
            if process is None and re.search(r'→|⟶|->|\\(?:to|rightarrow)\b',text):
                contract = {}
            if process and kind and contract.get('calculation_kind') not in (None,kind):
                contract = {}
            if process:
                if contract.get('process') is not None and not same_process(contract['process'],process): contract = {}
                contract['process'] = process
            if include_result_format:
                # This affects presentation and is excluded from the frozen physics contract.
                for clause in re.split(r'[。；;，,\n]', text):
                    if re.search(r'逐点|被积函数|积分(?:前|时|中)|(?:不要|不需要|不想|无需)\s*(?:看|给|报|显示|输出)?\s*(?:实部|虚部|复数)', clause):
                        continue
                    if re.search(r'(?:不|别|无需)(?:要|用)?\s*(?:给|报|输出|显示)?\s*(?:绝对值|取模|模长|模值)', clause):
                        contract.pop('result_format', None)
                    elif re.search(r'绝对值|取模|模长|模值|模结果', clause):
                        contract['result_format'] = 'modulus'
                    elif re.search(r'(?:给|报|显示|看|输出|保留).{0,10}(?:实部|虚部|复数)', clause):
                        contract.pop('result_format', None)
            found = observables(text)
            if found: contract['observables'] = found
            contract.update(facts)
            wave = partial_wave(text)
            if wave and charged_pion_pair(contract.get('process')):
                contract['partial_wave'] = wave
            points = q2_points(text)
            if points is not None: contract['q2_points_GeV2'] = points
            masses = mass_facts(text)
            if charged_pion_pair(contract.get('process')) or any(
                    final['name']=='pipi_charged_P' for final in (contract.get('process') or {}).get('finals',[])):
                mass = pair_mass_GeV(text)
                if mass is not None:
                    masses.setdefault('mass_overrides',{})['final1'] = mass
            for key,value in masses.items():
                if key in {'mass_overrides','hard_approximations'}: contract.setdefault(key,{}).update(value)
                else: contract[key] = value
        if role == 'assistant':
            for call in message.get('tool_calls') or []:
                fn = call.get('function') or {}
                names[call.get('id')]=fn.get('name')
                if fn.get('name') == 'ask_user':
                    try: calls[call['id']] = json.loads(fn.get('arguments') or '{}')
                    except (TypeError, ValueError): pass
        if role == 'tool':
            try: result = json.loads(message.get('content') or '{}')
            except (TypeError, ValueError): continue
            if result.get('status')=='delegated_selection' and names.get(message.get('tool_call_id'))=='select_delegated':
                for key,value in result.get('confirmed_facts',{}).items():
                    field={'q2_points_GeV2':'q2'}.get(key,key)
                    if (contract.get('delegations') or {}).get(field): contract[key]=value
                continue
            call_id = message.get('tool_call_id')
            args = calls.get(call_id,{})
            # Older versions saved some genuine pair-mass answers as pending
            # normalization. Recover only a recorded ask_user reply.
            recover_mass = (result.get('status')=='answer_needs_normalization'
                            and names.get(call_id)=='ask_user' and args.get('setting')=='pair_mass'
                            and result.get('setting')=='pair_mass')
            if (result.get('status')!='answered' and not recover_mass) or result.get('reused_confirmed_answer'):
                continue
            facts = _answer_facts(result.get('question', args.get('question','')),
                            result.get('answer',''), args.get('setting',result.get('setting')),
                            None if recover_mass else result.get('confirmed_facts'))
            if facts.get('process') is not None and contract.get('process') is not None and not same_process(contract['process'],facts['process']): contract = {}
            for key,value in facts.items():
                if key in {'mass_overrides','delegations','hard_approximations'}:contract.setdefault(key,{}).update(value)
                else:contract[key]=value
            if 'calculation_kind' not in facts and args.get('setting',result.get('setting')) in (None,'process'):
                contract.update(interaction_facts(result.get('answer','')))
    process = contract.get('process')
    if (contract.get('calculation_kind')=='form_factor' and charged_pion_pair(process)
            and contract.get('partial_wave')=='P' and process['initial']['name'] in ('B0','Bbar0')):
        first = process['finals'][0]
        from tools.task_contract import normalize_particle
        process['finals'] = [dict(normalize_particle('pipi_charged_P'),id=first['id'])]
    if process and len(process['finals'])==1:
        from tools.particle_catalog import lookup
        wave = (lookup(process['finals'][0]['name']) or {}).get('partial_wave')
        if wave:
            contract['partial_wave'] = wave
    return apply_kinematics_defaults(contract)


def canonical_drafts(args, directory=None, *, task_contract=None):
    """Only plan is drafted by AI; the strategy tool owns both policy branches."""
    if set(args)&{'strategy','strategy_yaml','plan_yaml'}:
        raise ValueError('只提交结构化 plan；strategy 由策略约化工具生成，不能由 AI 提交。')
    if directory is not None:
        if 'plan' in args:raise ValueError('运行只读取已通过独立审查的保存草稿，不能重新提交 plan。')
        drafts={}
        for name in ('plan','strategy'):
            path=directory/(name+'.draft.yaml')
            if not path.is_file():raise ValueError('缺少已保存的 '+name+'；请先提交 plan。')
            drafts[name+'_yaml']=path.read_text(encoding='utf-8')
        selection_path=directory/'flavor-selection.json'
        if not selection_path.is_file():raise ValueError('旧草稿尚无自动味道选择记录；请重新提交标准名称计划。')
        drafts['flavor_selection']=json.loads(selection_path.read_text(encoding='utf-8'))
        from tools.physical_plan import sources
        if drafts['flavor_selection'].get('sources')!=sources():raise ValueError('粒子或哈密顿量选择程序已更新；请重新保存计划。')
        drafts['calculation_reduction']=drafts['flavor_selection'].get('calculation_reduction')
        policy=directory/'strategy-reduction.json'
        if not policy.is_file():raise ValueError('旧草稿尚未经策略约化工具生成；请重新提交 plan 并送审。')
        drafts['strategy_reduction']=json.loads(policy.read_text(encoding='utf-8'))
        from tools.strategy_reduction import source_hashes
        if drafts['strategy_reduction'].get('sources')!=source_hashes():
            raise ValueError('策略约化程序已更新；请重新提交 plan 并送审。')
        return drafts
    public_plan=deepcopy(args.get('plan'))
    if not isinstance(public_plan,dict):raise ValueError('plan 必须是结构化 object')
    json.dumps(public_plan,allow_nan=False)
    from tools.physical_plan import compile_plan,omit_redundant_lcda_symbols
    plan,flavor_selection=compile_plan(public_plan,task_contract)
    if omit_redundant_lcda_symbols(public_plan,plan):
        plan,flavor_selection=compile_plan(public_plan,task_contract)
    model_plan_yaml=yaml.safe_dump(public_plan,allow_unicode=True,sort_keys=False)
    from tools.strategy_reduction import build
    reduction=build(plan,task_contract=task_contract)
    strategy=reduction['strategy']
    documents={'plan':plan,'strategy':strategy}
    return {**{name+'_yaml':yaml.safe_dump(value,allow_unicode=True,sort_keys=False)
               for name,value in documents.items()},'strategy_reduction':reduction,
            'model_plan_yaml':model_plan_yaml,'flavor_selection':flavor_selection,
            'calculation_reduction':flavor_selection['calculation_reduction']}


def compact_context(context):
    """Keep selected records and templates; bulky manuals are read on demand."""
    if not isinstance(context, dict): return context
    keep = ('status','catalog','selected_projectors','selected_numerical_models',
            'operator_names','feynman_rules','computation_options','kaon_charge_state_rules')
    result = {key:deepcopy(context[key]) for key in keep if key in context}
    builtins = (context.get('feynman_rules') or {}).get('rules') or {}
    result['operator_names'] = sorted(set(context.get('operator_names',[])) | set(builtins))
    result['builtin_operator_note'] = 'vector_current 等纯双线性流由 feynman_rules.rules 内置；不在 Hamiltonian.txt 文件中，不需要搜索一个不存在的算符文件。'
    text=context.get('plan_template')
    if text:result['plan_template']=yaml.safe_load(text)
    from tools.strategy_reduction import catalog
    result['strategy_reduction']=catalog()
    from tools.particle_catalog import catalog as particle_catalog
    from tools.flavor_selection import catalog as flavor_catalog
    result['particle_catalog']=particle_catalog()
    result['hamiltonian_flavor_catalog']=flavor_catalog()
    from tools.calculation_reduction import catalog as calculation_catalog
    result['calculation_reduction']=calculation_catalog()
    from tools.physical_parameters import mass_values
    result['physical_mass_sources'] = mass_values({'numerical_models':context.get('selected_numerical_models',[])})
    result['planning_tools'] = {
        'construct_plan':'可选按已冻结条件填 plan；策略由 strategy_reduction 程序生成。',
        'calculation_reduction':'补入固定坐标、初态静止系、可推导的四矢量与硬核默认近似，按圈数和实际连通图确定 gs_power。',
        'strategy_reduction':'根据原计划初末态和流选择固定定义/抽取方式；pQCD两个约化开关固定打开，适用性由现有图判据决定。',
        'resolve_process':'只读：从已确认的标准初末态展开组分、净味道变化及唯一哈密顿量，不产生计算。',
        'solve_kinematics':'返回符号运动学关系，数值仅在numeric_check回代；规划分量保留质量和q²符号。',
        'lookup_library':'按名称取得本次选中记录；已有 selected_projectors/models 时直接使用。',
        'search_reference':'在规范或源码中定位关键词，避免逐段扫描大文件。',
        'save_plan_draft':'只提交 plan object；宿主调用策略约化工具，生成两份 YAML 并检查送审。',
        'run_calculation':'执行已冻结的通过检查和审查的草稿，无需再提交 YAML。'}
    result['references'] = ['references/planner-tool-interface.md','references/matrix-element-decomposition.md',
                            'references/form-factor-recipes.md','references/evolution-policy.md']
    return result
