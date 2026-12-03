"""Interactive model/tool loop; physics uses the current plugin bridge."""
from __future__ import annotations
from datetime import datetime, timezone
import hashlib
import importlib
import json
import re
from pathlib import Path
import shutil
import subprocess
import uuid
from calculation_pipeline import CalculationPipeline
import spec_check
from planning_host import (canonical_drafts, charged_pion_pair, compact_context, contract_from_messages,
                           fact_from_answer, is_task_instruction, reduced_pair_projector,
                           result_only_followup, same_process, setting_choice)
from tools.planning_tool_schema import tool_schemas

ROOT = Path(__file__).resolve().parent
ENGINES, BACKENDS = ('native', 'sympy'), ('general', 'helicity')
QUESTION_SETTINGS = ('process','calculation_type','partial_wave','pair_mass','observables','q2','approximations','engine','algebra_backend')
STAGES = ('X-diagram', 'X-amplitude', 'X-simplify', 'X-resummation', 'X-numerical')
REFERENCE_SUFFIXES = ('.md', '.yaml', '.yml', '.json', '.cq', '.txt', '.py')
REFERENCE_BASES = ('skills/pqcd-master', '.')
DECISIONS = ('pass', 'revise', 'needs_human')


class ReviewGateError(ValueError):
    """Workflow guidance (review not passed); safe to hand back to the model."""
REVIEW_ITEMS = tuple(range(1, 7))

# The binder contract handed to the independent reviewer: these are executable
# rules in tools/lcda_binding.py, so a finding that contradicts them is a false
# positive. Keeping them in the payload stops the reviewer from inventing
# requirements and pushing them back to the user.
BINDER_RULES = [
    'partons 的书写顺序无关：绑定器按 permutations(parts) 以 external_parton 与味道匹配库场槽，再按 field_fractions 解分数归属。',
    '库记录带 charge_conjugation 且所选态与记录取向不同时自动共轭：槽位对调、分数 x 不变、乘 C 矩阵；'
    'state_phase.value 为空时依次回退 neutral_eigenvalue（中性）或 charged_pair_phase（荷电），仅两者皆空才报错。',
    '通用条目的 q1/q2 占位符由 parton 味道自动填充：π⁻ = d + 反 u 即 q2=d、q1=u，不需要 plan 指定。',
    'reference_vectors 可由唯一光锥方向或显式合法 n/v 对绑定；显式对须满足 n²=v²=0、n·v=1 及方向条件。',
    'convolution.independents 的 independent_parton 必须引用真实 parton 动量 id；fraction 与该线在对应总动量分量上的比例一致，横向分量就是声明的两个坐标名。',
    'g_s / α_s 由数值阶段的 AlphaS(t) 提供，不需要在 numeric_parameters 里绑定；plan 未给它数值不算缺陷。',
    'm_b、m_pi、m0_pi、f_pi 等质量与模型参数由库 numerical model 提供，plan 不必重复声明。',
    'q=p−p′ 时 (p,p′,q) 线性相关，不能当三个独立基；基底的实际秩由共享检查器验证。',
    '数值任务的必要运动学符号必须有实际来源；无法核对不能作为通过。解析任务可保留明确条件。',
    '标准 P→P 的 Fplus/F0/FT 是纯双线性流矩阵元的分解系数；请求这些形状因子本身不要求用户再选择是否含GF/CKM/Wilson，完整弱衰变振幅是另一物理目标。',
    'hard_approximations.apply 将LCDA函数及其参数当不透明因子保护；numerator:x1=0只作用硬核分子，不会把phi_B(x1)改成phi_B(0)、不会删除dx1积分，也不产生delta函数。代码依据tools/hard_approximations.py:_protect/apply与tools/apply_sudakov/assembly.py。',
    '保留物理(mB+mP)于FT定义而在硬核忽略mP²，是用户可明确选择的大反冲近似；不能仅凭这两者不同断言FT归一化错误。应以实际物理分解和符号映射证明为准。',

]


def sha256_text(text):
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def declared_states(plan):
    """State names the plan actually asks the library for, in declaration order."""
    process = (((plan or {}).get('task') or {}).get('description') or {}).get('process') or {}
    names = [process.get('initial')] + [item.get('name') for item in process.get('finals') or []]
    for state in (((plan or {}).get('kinematics') or {}).get('states') or []):
        names.append(state.get('lcda'))
    result = []
    for name in names:
        if isinstance(name, str) and name and name not in result:
            result.append(name)
    return result


def _trim_projector(record):
    """Only the fields a reviewer can check against the plan; no behaviour changes."""
    keep = {key: record[key] for key in ('name', 'type', 'state', 'normalization', 'source') if key in record}
    keep['twists'] = {key: record[key] for key in record if str(key).startswith('twist-')}
    convention = record.get('field_convention') or {}
    keep['field_convention'] = {key: convention[key] for key in
                                ('fields', 'physical_state', 'selection_status', 'definition_status') if key in convention}
    fractions = record.get('momentum_fractions') or {}
    keep['momentum_fractions'] = {key: fractions[key] for key in
                                  ('variables', 'field_fractions', 'domain', 'fourier') if key in fractions}
    if 'reference_vectors' in record:
        keep['reference_vectors'] = record['reference_vectors']
    conjugation = record.get('charge_conjugation') or {}
    keep['charge_conjugation'] = {key: conjugation[key] for key in
                                  ('operation', 'state_phase', 'field_permutation', 'momentum_map') if key in conjugation}
    return keep


def _trim_model(record):
    return {'name': record.get('name'), 'parameters': record.get('parameters') or {},
            'distributions': record.get('distributions') or {},
            'argument_convention': {key: (record.get('argument_convention') or {}).get(key)
                                    for key in ('field_fractions', 'charge_conjugation_same_slots')}}


def parse_review(text):
    """Strict JSON from AI B; a blocking finding always forbids pass."""
    if not isinstance(text, str) or not text.strip():
        raise ValueError('独立审查没有返回内容')
    body = re.sub(r'^```(?:json)?\s*|\s*```$', '', text.strip(), flags=re.MULTILINE)
    start, end = body.find('{'), body.rfind('}')
    if start < 0 or end < start:
        raise ValueError('独立审查输出不是 JSON 对象')
    review = json.loads(body[start:end + 1])
    decision = review.get('decision')
    if decision not in DECISIONS:
        raise ValueError('独立审查 decision 必须为 pass/revise/needs_human：' + str(decision))
    findings = []
    for item in review.get('findings') or []:
        if not isinstance(item, dict):
            continue
        findings.append({'location': str(item.get('location') or 'unspecified'),
                         'quote': str(item.get('quote') or ''),
                         'reason': str(item.get('reason') or ''),
                         'blocking': bool(item.get('blocking'))})
    checks = [item for item in (review.get('checks') or []) if isinstance(item, dict)]
    blocking = [item for item in findings if item['blocking']]
    if blocking and decision == 'pass':
        decision = 'revise'
        findings.append({'location': 'review.decision',
                         'reason': '审查输出自相矛盾：存在 blocking 项却给出 pass；按 revise 处理',
                         'blocking': True})
    return {'decision': decision, 'summary': str(review.get('summary') or ''),
            'findings': findings, 'checks': checks, 'blocking': blocking}


def locate(document, location):
    """True/False when the path is in the submitted YAML; None when not checkable here."""
    root, _, rest = str(location).partition('.')
    node = {'plan': document.get('plan'), 'strategy': document.get('strategy')}.get(root)
    if node is None: return None
    for part in re.findall(r'[^.\[\]]+|\[\d+\]', rest):
        if part.startswith('['):
            index = int(part[1:-1])
            if not isinstance(node, list) or index >= len(node): return False
            node = node[index]
        else:
            if not isinstance(node, dict) or part not in node: return False
            node = node[part]
    return True


def review_markdown(review, plan_sha, strategy_sha, identity):
    lines = ['# 独立审查（AI B）', '',
             '- 决定：`' + review['decision'] + '`',
             '- 审查模型：`' + identity + '`',
             '- plan sha256：`' + plan_sha + '`',
             '- strategy sha256：`' + strategy_sha + '`',
             '- 摘要：' + (review['summary'] or '（空）'), '', '## Findings', '']
    if not review['findings']:
        lines.append('（无）')
    for item in review['findings']:
        lines.append(f"- [{'blocking' if item['blocking'] else 'note'}] `{item['location']}` — {item['reason']}" +
                     (f"\n  > {item.get('quote')}" if item.get('quote') else ''))
    lines += ['', '## Checks', '']
    if not review['checks']:
        lines.append('（无）')
    for item in review['checks']:
        lines.append('- `' + str(item.get('object', '')) + '`：' + str(item.get('conclusion', '')) +
                     '（证据：' + str(item.get('evidence', '')) + '）')
    return '\n'.join(lines) + '\n'

def read_reference(relative_path, start_line=1, line_count=400):
    """Read project files for planning; skills paths stay backward compatible.

    Only files inside the package are served; secrets and binary files are
    refused. Large records are returned in bounded line ranges."""
    text_path = str(relative_path)
    root = ROOT.resolve()
    path = None
    for base in REFERENCE_BASES:
        candidate = (root / base / text_path).resolve()
        if candidate.is_relative_to(root) and candidate.is_file():
            path = candidate
            break
    if path is None:
        raise ValueError('找不到该文件：' + text_path + '（可读 skills/…、examples/…、library/… 与根目录模板）')
    parts = path.relative_to(root).parts
    if any(part.startswith('.') for part in parts):
        raise ValueError('不读取隐藏文件或密钥配置')
    if path.suffix.lower() not in REFERENCE_SUFFIXES:
        raise ValueError('只允许读取 ' + '/'.join(REFERENCE_SUFFIXES) + ' 文件')
    lines = path.read_text(encoding='utf-8').splitlines()
    start = max(1, int(start_line or 1))
    count = max(1, min(400, int(line_count or 400)))
    chunk = lines[start-1:start-1+count]
    return dict(status='ok', path=str(path.relative_to(root)), total_lines=len(lines),
                start_line=start, returned_lines=len(chunk),
                truncated=(start - 1 + len(chunk)) < len(lines), text='\n'.join(chunk))

def schema(name, description, properties=None, required=()):
    return {'type': 'function', 'function': {'name': name, 'description': description,
        'parameters': {'type': 'object', 'properties': properties or {}, 'required': list(required), 'additionalProperties': False}}}

S = {'type': 'string'}
RUN = {'run_id': S}
CHOICES = {'engine': {'type': 'string', 'enum': list(ENGINES)},
           'algebra_backend': {'type': 'string', 'enum': list(BACKENDS)}}
DRAFT_SCHEMAS = tool_schemas()
from tools.physical_plan import public_schema
DRAFT_SCHEMAS['plan']=public_schema()
TOOL_SCHEMAS = [
    schema('ask_user', '每次只问一个缺失输入。process 用于初末态，calculation_type 用于计算类型，partial_wave 用于双介子分波，pair_mass 用于双介子不变质量。形状因子定义和抽取方式由程序确定。', {'question': S, 'choices': {'type': 'array', 'items': S}, 'setting': {'type': 'string', 'enum': list(QUESTION_SETTINGS)}}, ('question',)),
    schema('pqcd_doctor', '检查环境，不开始衰变计算。'),
    schema('resolve_process', '返回已确认的初末态和计算类型，并报告仍缺的双介子分波或质量。衰变振幅自动匹配哈密顿量。'),
    schema('pqcd_context', '读取当前 YAML 模板、实际库和接口。', {'states': {'type': 'array', 'items': S}, 'two_meson': {'type': 'boolean'}}),
    schema('read_reference', '标准粒子名先查 resources/planning/PARTICLES.md；公开物理模板为根目录 plan_template.yaml，不含味道或相互作用字段。按需读取计算规范和实际库；strategy由程序生成。examples/是内部旧格式的文档/回归输入，不能原样作为公开新计划。',
           {'relative_path': S, 'start_line': {'type': 'integer', 'minimum': 1}, 'line_count': {'type': 'integer', 'minimum': 1, 'maximum': 400}}, ('relative_path',)),
    schema('lookup_library', '按精确库名读取选定投影和数值模型；已有 context 选中记录时直接使用，不扫描整个 CQ 文件。', {'states': {'type':'array','items':S}}, ('states',)),
    schema('search_reference', '在指定规范或源码内搜索关键词，返回所在行及相邻片段。', {'relative_path':S,'query':S,'max_matches':{'type':'integer','minimum':1,'maximum':20}}, ('relative_path','query')),
    schema('construct_plan', '按已确认的标准粒子名自动选择 LCDA 并构造赝标跃迁计划。不适用时使用通用 plan。', {'representation':{'type':'string','enum':['pseudoscalar_current']},'direction':{'type':'string','enum':['plus','minus']},'twists':{'type':'array','items':{'anyOf':[{'type':'integer'},{'type':'string'}]}},'integration':{'type':'object','additionalProperties':True}}, ('representation','twists')),
    schema('calculation_reduction', '只读预览 calculation 约化：补入固定坐标、初态静止系、派生四矢量和硬核默认近似，按圈数、算符及连通图推导 gs_power。返回内部计划与依据。保存草稿时自动调用。', {'plan':DRAFT_SCHEMAS['plan']}, ('plan',)),
    schema('strategy_reduction', '只读预览策略约化工具：根据原计划的初末态和流生成内置形状因子定义和抽取规则；pQCD约化始终打开，图匹配由既有约化程序执行。正式保存草稿时宿主自动调用同一工具。', {'plan':DRAFT_SCHEMAS['plan']}, ('plan',)),
    schema('select_delegated', '仅在用户真实回答明确授权AI选择某项后，登记该项选择并说明依据；不得覆盖已经给定的任务。', {'process':{'type':'object','additionalProperties':True},'observables':{'type':'array','items':S},'q2_points_GeV2':{'type':'array','items':{'type':'number'}},'reason':S}, ('reason',)),
    schema('solve_kinematics', '返回符号光锥分量及恒等式；数字质量只作为参数绑定，numeric_check仅做数值回代。计划使用initial_components/final_components里的表达式，不复制numeric_check的小数分量。', {'initial_mass':{'anyOf':[{'type':'number','exclusiveMinimum':0},S]},'final_mass':{'anyOf':[{'type':'number','minimum':0},S]},'q2':{'anyOf':[{'type':'number'},S]},'direction':{'type':'string','enum':['plus','minus']},'numeric_parameters':{'type':'object','additionalProperties':{'type':'number'}}}, ('initial_mass','final_mass','q2')),
    schema('save_plan_draft', '只提交结构化 plan；宿主调用策略约化工具生成 strategy，保存两份YAML，先程序检查再独立AI审查。不能提交strategy或手写抽取公式。',
           {'plan':DRAFT_SCHEMAS['plan'],'review_response':{'type':'array','items':{'type':'object','properties':{'location':S,'disposition':{'type':'string','enum':['accepted','rejected']},'evidence':S},'required':['location','disposition'],'additionalProperties':False}}}, ('plan',)),
    schema('run_calculation', '运行宿主保存的最新通过机器检查和独立审查的计划；不重新提交或改写物理输入。', {'review_notes':S, **CHOICES}, ('review_notes',)),
    schema('resume_calculation', '续接已保存的完整计算，程序跳过已成功步骤并继续其余五步；不改变原输入或引擎。', RUN, ('run_id',)),
    schema('pqcd_status', '读取运行状态和产物。', RUN, ('run_id',)),
    schema('read_artifact', '读取该运行中的文本产物，供解释及 TeX 审阅。', {**RUN, 'relative_path': S, 'start_line': {'type': 'integer', 'minimum': 1}, 'line_count': {'type': 'integer', 'minimum': 1, 'maximum': 400}}, ('run_id', 'relative_path')),
    schema('write_note', '只修订已生成的 TeX，不改计算文件或冻结输入。', {**RUN, 'relative_path': S, 'tex': S}, ('run_id', 'relative_path', 'tex')),
    schema('compile_note', '使用已安装 TeX 编译器，返回 PDF 及版面警告；不自动安装。', {**RUN, 'relative_path': S}, ('run_id', 'relative_path')),
]

class Session:
    def __init__(self, directory, state=None):
        self.directory = Path(directory).expanduser().resolve()
        self.directory.mkdir(parents=True, exist_ok=True)
        self.path = self.directory / 'conversation.json'
        self.state = state or dict(version=2, messages=[], runs=[], pending_question=None,
                                   status='ready', engine=None, algebra_backend=None)
        if self.state.get('version', 1) < 2:
            # Version-one session fields were unconditional defaults, not answers.
            # Actual run records retain their own frozen choices.
            self.state.update(version=2, engine=None, algebra_backend=None)
    @classmethod
    def create(cls, parent):
        name = 'chat_' + datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S_') + uuid.uuid4().hex[:8]
        return cls(Path(parent) / name)
    @classmethod
    def resume(cls, path):
        path = Path(path).expanduser().resolve()
        if path.is_dir(): path = path / 'conversation.json'
        return cls(path.parent, json.loads(path.read_text(encoding='utf-8')))
    @property
    def messages(self): return self.state['messages']
    def save(self):
        temp = self.path.with_suffix('.tmp')
        temp.write_text(json.dumps(self.state, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
        temp.replace(self.path)

class ToolBox:
    def __init__(self, session, *, bridge=None, reader=None, emit=print,
                 reviewer=None, review_identity='unconfigured', repair_prompt=None):
        self.session = session
        self._bridge, self.reader, self.emit = bridge, reader or input, emit
        self._reviewer, self.review_identity = reviewer, review_identity
        self.repair_prompt = repair_prompt
    @property
    def bridge(self):
        if self._bridge is None: self._bridge = importlib.import_module('bridge')
        return self._bridge
    def ask(self, question, choices=None, setting=None):
        if not isinstance(question, str) or not question.strip(): raise ValueError('问题不能为空')
        if choices is not None and (not isinstance(choices, list) or not all(isinstance(v, str) for v in choices)):
            raise ValueError('choices 必须是文本列表')
        if setting is not None and setting not in QUESTION_SETTINGS: raise ValueError('未知计算设置')
        if setting in {'engine','algebra_backend'} and not choices:
            choices = ['C++', 'SymPy'] if setting == 'engine' else ['general：符号 Clifford 代数', 'helicity：显式四维 Dirac 矩阵']
        known=contract_from_messages(self.session.messages)
        wording = question+' '+' '.join(choices or [])
        type_question = (re.search(r'形状因子|form_factor',wording,re.I)
                         and re.search(r'非轻子|振幅|amplitude',wording,re.I))
        if setting == 'calculation_type' or (setting in (None,'process') and type_question and known.get('calculation_kind')):
            kind = known.get('calculation_kind')
            if kind:
                return dict(status='not_required',question=question,reason='任务原文已明确计算类型。',
                            calculation_type='amplitude' if kind=='decay' else kind,task_contract=known)
            choices = choices or ['form_factor（形状因子）','amplitude（衰变振幅）']
        if setting == 'partial_wave' and known.get('partial_wave'):
            return dict(status='not_required',question=question,reason='双介子分波已确定。',task_contract=known)
        if (setting in {None,'approximations','pair_mass'}
                and re.search(r'(?i)子\s*(?:介子|π|pi(?:on)?)\s*(?:的\s*)?质量|带电\s*(?:π|pi(?:on)?)\s*(?:的\s*)?质量|\bm_\{?(?:π|pi)\}?\b',question)
                and reduced_pair_projector(known)):
            from tools.pair_angle import charged_pion_mass
            return dict(status='not_required',question=question,
                        reason='双 pion 运动学从单 pion LCDA 读取子粒子质量；对子不变质量 ω 单独绑定。',
                        daughter_mass=charged_pion_mass(),task_contract=known)
        if setting == 'pair_mass' and 'final1' in known.get('mass_overrides',{}):
            return dict(status='not_required',question=question,reason='双介子不变质量已确定。',task_contract=known)
        if (setting not in {'process','calculation_type','partial_wave','pair_mass','q2','engine','algebra_backend'}
                and re.search(r'(?i)ζ|θ|\bzeta\b|\btheta\b|极角|衰变角|角点|角度',question)
                and reduced_pair_projector(known)):
            return dict(status='not_required',question=question,
                        reason='P 波约化形状因子由程序处理角因子，无需输入 ζ 或 θ。',task_contract=known)
        if known.get('process') and re.search(r'组分|组成|价夸克|味道改变|味道变化|哪个哈密顿量|哪套哈密顿量',question):
            if not re.search(r'还是|或者|冲突|不一致',question):
                from tools.flavor_selection import select,flavor_change
                automatic={'process':known['process'],'flavor_change':flavor_change(known['process'])}
                if known.get('calculation_kind')=='decay':automatic['selection']=select(known['process'])
                return dict(status='not_required',question=question,
                    reason='标准粒子名已唯一确定组分；味道变化与哈密顿量由程序匹配，无需重复确认。',derived=automatic)
        from planning_host import redundant_strategy_question
        reason=redundant_strategy_question(question,choices,setting)
        if reason:
            return dict(status='not_required',question=question,reason=reason,task_contract=known)
        normalized_question=question.replace('₀','0').replace('_','')
        if ('F0' in normalized_question and '分母' in question and
                known.get('q2_points_GeV2')==[0.0] and 'F0' in known.get('observables',[])):
            return dict(status='not_required',question=question,
                reason='当前已确认 q²=0，F0=Fplus；该分母约定在本次点不产生新的物理选择。沿用已选运动学与标准定义，不重复询问。',
                task_contract=known)
        if (setting=='approximations' and known.get('kinematics_scheme')=='large_recoil'
                and re.search(r'大反冲|因子化|(?:外态|末态|轻夸克|硬核).*质量|分子|分母|近似',question)):
            return dict(status='not_required',question=question,
                reason='用户已将大反冲动力学设为默认；沿用宿主记录的近似，不重复确认。只有用户主动指定其他方案时才覆盖。',
                task_contract=known)
        if set(known.get('observables',[])) <= {'Fplus','F0','FT'} and known.get('observables') and re.search(r'GF|CKM|Wilson|弱系数|裸.*流|纯.*流',question,re.I):
            return {'status':'not_required','question':question,
                'reason':'本次已明确请求标准纯流形状因子。vector_current/tensor_current 的定义与纯QCD权重由实际库和数学定义确定，不是再选一个完整弱哈密顿量。若现有接口不清楚请读取内置规则并提交程序检查，不向用户转交程序内部约定。',
                'definition_rules':BINDER_RULES[-3:]}
        if setting in {'process','observables','q2','engine','algebra_backend'}:
            contract=known
            key={'process':'process','observables':'observables','q2':'q2_points_GeV2'}.get(setting)
            existing=contract.get(key) if key else self.session.state.get(setting)
            if existing is not None:
                return dict(status='answered',question=question,answer=json.dumps(existing,ensure_ascii=False),
                    setting=setting,reused_confirmed_answer=True,
                    confirmed_facts={key:existing} if key else {})
        self.emit('\nPQCD：'+question)
        for i, choice in enumerate(choices or [], 1): self.emit(f'  {i}. {choice}')
        while True:
            try: answer = self.reader('你：').strip()
            except (EOFError, KeyboardInterrupt): answer = '/exit'
            if answer.lower() in {'/exit', '/quit'}:
                return dict(status='awaiting_user', question=question, choices=choices or [], **({'setting': setting} if setting else {}))
            if not answer:
                self.emit('请回答问题；也可输入 /exit 保存后退出。'); continue
            if answer.isdecimal() and choices and 1 <= int(answer) <= len(choices): answer = choices[int(answer)-1]
            if setting in {'engine','algebra_backend'}:
                selected=setting_choice(answer,setting)
                if selected is None:
                    self.emit('请明确选择列出的引擎或模式；输入 /exit 可保存后退出。'); continue
                self.session.state[setting] = selected
                self.session.save()
            try:
                facts=fact_from_answer(question,answer,setting)
            except ValueError as error:
                # Preserve the actual answer even if its display annotation
                # could not be normalized; do not fabricate a confirmed fact.
                return dict(status='answer_needs_normalization',question=question,
                    answer=answer,setting=setting,error=str(error),
                    instruction='用户已回答。修正选项的解析格式或缺失信息，不以原问题反复要求用户确认。')
            if setting in {'calculation_type','partial_wave','pair_mass'} and not facts:
                return dict(status='answer_needs_normalization',question=question,answer=answer,setting=setting,
                            instruction='请用选择对应的类型、分波名称或 GeV 质量值记录回答。')
            previous_facts=self.session.state.setdefault('task_contract',{})
            if facts.get('process') is not None and previous_facts.get('process') is not None and not same_process(previous_facts['process'],facts['process']):
                self.session.state['task_contract']={}
            self.session.state['task_contract'].update(facts)
            self.session.save()
            return dict(status='answered', question=question, answer=answer, **({'setting':setting} if setting else {}), **({'confirmed_facts':facts} if facts else {}))
    def selected_settings(self, args):
        # Only real user turns and ask_user/CLI selections authorize settings.
        confirmed={key:self.session.state.get(key) for key in CHOICES}
        for message in self.session.messages:
            if message.get('role')=='user':
                text=str(message.get('content') or '')
                if not is_task_instruction(text):continue
                for key in CHOICES:
                    choice=setting_choice(text,key)
                    if choice is not None:confirmed[key]=choice
            elif message.get('role')=='tool':
                try:answer=json.loads(message.get('content') or '{}')
                except (ValueError,TypeError):continue
                key=answer.get('setting');text=str(answer.get('answer','')).lower()
                if answer.get('status')=='answered' and key in CHOICES:
                    choice=setting_choice(text,key)
                    if choice is not None:confirmed[key]=choice
        for key,value in args.items():
            if key in CHOICES and confirmed.get(key) is not None and value!=confirmed[key]:
                raise ReviewGateError('模型提交的 '+key+' 与用户已确认设置不同；不能自行切换。')
        if confirmed['engine'] not in ENGINES:
            raise ValueError('尚未明确代数引擎，请单独询问 C++ 或 SymPy；不能使用默认值。')
        if confirmed['algebra_backend'] not in BACKENDS:
            raise ValueError('尚未明确 Dirac 模式，请单独询问 general 或 helicity；不能使用默认值。')
        self.session.state.update(confirmed);self.session.save()
        return confirmed
    def artifact(self, run_id, relative_path):
        base = self.bridge.run_directory(run_id).resolve(); path = (base / relative_path).resolve()
        if not path.is_relative_to(base) or path.name.startswith('.env'): raise ValueError('只能访问该运行内的产物')
        return path
    def task_text(self):
        for message in self.session.messages:
            if message.get('role') == 'user' and str(message.get('content') or '').strip():
                return str(message['content'])
        return ''
    def confirmed_decisions(self):
        """What the user already answered; the reviewer must not reopen these."""
        result=[]
        for message in self.session.messages:
            if message.get('role') != 'tool': continue
            try: value=json.loads(message.get('content') or '{}')
            except Exception: continue
            if isinstance(value,dict) and value.get('status')=='answered' and value.get('question'):
                result.append({'question': str(value['question']), 'answer': str(value.get('answer',''))})
        return result
    def library_evidence(self, plan_yaml):
        """Library records for the declared states; the reviewer never sees the draft chat."""
        import yaml
        try:
            plan = yaml.safe_load(plan_yaml) or {}
        except Exception as exc:
            return {'status': 'unparsed', 'error': type(exc).__name__}
        names = declared_states(plan)
        if not names:
            return {'status': 'no_states_declared',
                    'note': 'plan 没有声明 task.description.process 或 kinematics.states[].lcda'}
        try:
            context = self.bridge.context(states=names)
        except Exception as exc:
            return {'status': 'unavailable', 'states': names,
                    'error': type(exc).__name__ + ': ' + str(exc)[:300]}
        if not isinstance(context, dict):
            return {'status': 'unavailable', 'states': names, 'error': 'context 返回的不是 mapping'}
        projectors = context.get('selected_projectors')
        models = context.get('selected_numerical_models')
        return {'status': 'ok', 'states': names,
                'projectors': [_trim_projector(row) for row in projectors if isinstance(row, dict)]
                if isinstance(projectors, list) else [],
                'numerical_models': [_trim_model(row) for row in models if isinstance(row, dict)]
                if isinstance(models, list) else []}
    def current_contract(self):
        contract=contract_from_messages(self.session.messages)
        # History is authoritative. Old task fields must never fill holes in
        # a newly selected process; ask_user replies are appended before drafting.
        self.session.state['task_contract']=contract
        self.session.save()
        (self.session.directory/'task_contract.json').write_text(json.dumps(contract,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        return contract
    def review_draft(self, plan_yaml, strategy_yaml, response=None, previous_draft='',
                     previous_plan='', previous_strategy='', strategy_reduction=None,flavor_selection=None):
        previous=self.session.state.get('plan_review') or {}
        rounds=int(previous.get('round') or 0)+1
        evidence=self.library_evidence(plan_yaml)
        settings={key:self.session.state.get(key) for key in ('engine','algebra_backend')}
        contract=self.current_contract()
        report=spec_check.run(plan_yaml,strategy_yaml,None,settings,task_contract=contract)
        checks=report.setdefault('checks',[])
        reduction = (flavor_selection or {}).get('calculation_reduction') or {}
        missing_wilson = (reduction.get('weak_parameters') or {}).get('missing_wilson',[])
        if missing_wilson:
            checks.append({'kind':'hamiltonian.wilson','status':'fail','location':'plan.interaction',
                           'detail':'所选哈密顿量缺少可执行的 Wilson 系数处方：'+', '.join(missing_wilson)})
            report['status'] = 'fail'
            counts = report.setdefault('counts',{})
            counts['fail'] = counts.get('fail',0)+1
        machine_failures=[item for item in checks if item.get('status')=='fail']
        if machine_failures:
            review={'decision':'revise','summary':'共享程序检查未通过；先修正真实输入，不调用审查模型替代验算。',
                'findings':[{'location':item.get('location','plan'),'quote':'',
                    'reason':item.get('detail','程序检查失败'),'blocking':True,'source':'program'} for item in machine_failures],
                'checks':checks}
        else:
            if self._reviewer is None:
                raise ValueError('独立审查模型未配置；草稿与程序检查结果已保存，尚未进入计算')
            payload={'stage':'specification_review','task':self.task_text(),
                'plan_yaml':plan_yaml,'strategy_yaml':strategy_yaml,'settings':settings,
                'decisions':self.confirmed_decisions(),'task_contract':contract,
                'binder_rules':BINDER_RULES,'spec_check':report,'review_mode':'full','round':rounds,
                'previous':{'findings':previous.get('findings',[]),'response':response} if previous else None,
                'library':evidence,'strategy_reduction':strategy_reduction,'flavor_selection':flavor_selection,
                'calculation_reduction':(flavor_selection or {}).get('calculation_reduction')}
            self.emit('[审查] 程序检查完成，正在审查物理定义与推导…')
            try:raw=self._reviewer(payload)
            except Exception as error:raise ValueError('独立审查服务未返回结果（'+type(error).__name__+'）；草稿与检查报告已保留。') from None
            review=parse_review(raw)
            import yaml
            document={'plan':yaml.safe_load(plan_yaml),'strategy':yaml.safe_load(strategy_yaml)}
            body=plan_yaml+'\n'+strategy_yaml
            # Bad citations are metadata defects, never grounds to suppress a
            # potentially real physical error. Ask for a corrected finding.
            for item in review['findings']:
                item['location_resolved']=locate(document,item['location'])
                item['quote_verified']=bool(item.get('quote')) and item['quote'] in body
            if review['decision']=='revise' and not any(item.get('blocking') for item in review['findings']):
                review['findings'].append({'location':'review','quote':'','blocking':True,
                    'reason':'审查要求修订但没有明确缺陷；需审查者给出可核对的问题，不能自动改判通过。'})
        blocking=[item for item in review['findings'] if item.get('blocking')]
        if blocking and review['decision']=='pass':review['decision']='revise'
        counts=report.get('counts',{})
        record={'decision':review['decision'],'summary':review['summary'],
            'response_to_previous':response or [],'plan_sha256':sha256_text(plan_yaml),
            'strategy_sha256':sha256_text(strategy_yaml),'task_contract_sha256':sha256_text(json.dumps(contract,sort_keys=True,ensure_ascii=False)),
            'strategy_reduction_sha256':sha256_text(json.dumps(strategy_reduction,sort_keys=True,ensure_ascii=False)),
            'flavor_selection_sha256':sha256_text(json.dumps(flavor_selection,sort_keys=True,ensure_ascii=False)),
            'findings':review['findings'],'checks':review['checks'],'blocking':len(blocking),
            'reviewer':self.review_identity if not machine_failures else 'shared_program',
            'spec_check':{'status':report['status'],'counts':counts,'version':report.get('version')},
            'round':rounds,'mode':'full','notes_only':False,
            'created_at':datetime.now(timezone.utc).isoformat(timespec='seconds')}
        for filename,value in [('planning-validation.json',report),('planning-review.json',record)]:
            (self.session.directory/filename).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        (self.session.directory/'planning-review.md').write_text(review_markdown(review,record['plan_sha256'],record['strategy_sha256'],record['reviewer']),encoding='utf-8')
        self.session.state['plan_review']=record;self.session.save()
        self.emit('[审查] '+('通过，计划已冻结' if record['decision']=='pass' else '需要修订（'+str(len(blocking))+' 项）'))
        return dict(status='ok',directory=str(self.session.directory),decision=record['decision'],
            summary=record['summary'],findings=record['findings'],checks=record['checks'],blocking=blocking,
            reviewer=record['reviewer'],spec_check=record['spec_check'],
            strategy_reduction=strategy_reduction,
            flavor_selection=flavor_selection,
            calculation_reduction=(flavor_selection or {}).get('calculation_reduction'),
            review=str(self.session.directory/'planning-review.json'),next='submit' if record['decision']=='pass' else 'repair',
            **({'repair_instructions':self.repair_prompt} if record['decision']!='pass' and self.repair_prompt else {}))
    def require_review(self, plan_yaml, strategy_yaml):
        review = self.session.state.get('plan_review') or {}
        if (review.get('plan_sha256') != sha256_text(plan_yaml) or
                review.get('strategy_sha256') != sha256_text(strategy_yaml)):
            raise ReviewGateError('提交的 YAML 尚未通过独立审查：先用 save_plan_draft 送审，'
                             '按 AI B 意见改完再送审；不能跳过审查直接计算')
        if review.get('decision') == 'needs_human':
            raise ReviewGateError('独立审查需要只有用户能提供的物理输入：先向用户确认该输入')
        if review.get('decision') != 'pass':
            raise ReviewGateError('当前计划尚未通过审查；先修订并重新检查。')
        if int(review.get('blocking') or 0) > 0:
            raise ReviewGateError('独立审查仍有 ' + str(review.get('blocking')) + ' 条 blocking 意见：'
                             '按修改指引处理后重新 save_plan_draft')
        if str((review.get('spec_check') or {}).get('status')) == 'fail':
            raise ReviewGateError('程序确定性检查未通过：先修正 spec_check 的失败项')
        path=self.session.directory/'strategy-reduction.json'
        reduction=json.loads(path.read_text(encoding='utf-8')) if path.is_file() else None
        if review.get('strategy_reduction_sha256')!=sha256_text(json.dumps(reduction,sort_keys=True,ensure_ascii=False)):
            raise ReviewGateError('策略约化记录尚未通过独立审查；请重新提交 plan。')
        path=self.session.directory/'flavor-selection.json'
        selection=json.loads(path.read_text(encoding='utf-8')) if path.is_file() else None
        if review.get('flavor_selection_sha256')!=sha256_text(json.dumps(selection,sort_keys=True,ensure_ascii=False)):
            raise ReviewGateError('味道及哈密顿量选择记录尚未通过审查；请重新提交 plan。')
        return review
    def call(self, name, args):
        if name == 'ask_user': return self.ask(**args)
        if name == 'pqcd_doctor': return self.bridge.doctor()
        if name=='resolve_process':
            from tools.flavor_selection import select,flavor_change
            from tools.particle_catalog import catalog
            contract=self.current_contract();process=contract.get('process')
            if not process:return dict(status='needs_process',particle_catalog=catalog())
            if not contract.get('calculation_kind'):
                return dict(status='needs_calculation_type',process=process,particle_catalog=catalog())
            request=contract.get('interaction_request') or []
            if contract.get('calculation_kind')=='form_factor':
                if charged_pion_pair(process):
                    wave = contract.get('partial_wave')
                    status = 'unsupported_pair' if wave else 'needs_partial_wave'
                    return dict(status=status,process=process,kind='form_factor',partial_wave=wave,
                                registered_pair='pipi_charged_P',
                                reason='已确定为流跃迁。中性底初态的有序带电 pion 对可使用已登记的 P 波复合态。',
                                particle_catalog=catalog())
                from tools.particle_catalog import lookup
                pair = len(process['finals'])==1 and (lookup(process['finals'][0]['name']) or {}).get('daughters')
                missing = ['pair_mass'] if pair and process['finals'][0]['id'] not in contract.get('mass_overrides',{}) else []
                projector = reduced_pair_projector(contract)
                resolved = dict(status='ok',process=process,flavor_change=flavor_change(process),kind='form_factor',
                                missing_physical_inputs=missing,particle_catalog=catalog())
                if projector:
                    from tools.pair_angle import charged_pion_mass
                    resolved.update(automatic_lcda=projector,angle_input_required=False,
                                    daughter_mass=charged_pion_mass())
                return resolved
            return dict(status='ok',process=process,selection=select(process,request[0] if len(request)==1 and request[0].startswith('H_') else None),particle_catalog=catalog())
        if name in {'pqcd_context','lookup_library'}:
            from tools.particle_catalog import lookup
            selected=dict(args)
            if 'states' in selected:
                names=[]
                for name in selected['states']:
                    row=lookup(name)
                    names.extend(row.get('lcda_candidates',[]) if row else [name])
                selected['states']=list(dict.fromkeys(names))
            result=self.bridge.context(**selected)
            return compact_context(result)
        if name == 'read_reference':
            return read_reference(args['relative_path'], args.get('start_line', 1), args.get('line_count', 400))
        if name == 'search_reference':
            query=str(args['query']);limit=min(20,max(1,int(args.get('max_matches',8))))
            relative=str(args['relative_path']);root=ROOT.resolve();target=None
            for base in REFERENCE_BASES:
                candidate=(root/base/relative).resolve()
                if candidate.is_relative_to(root) and candidate.exists():target=candidate;break
            if target is None:
                return {'status':'error','error':'没有该路径；请使用实际目录或 pqcd_context 返回的内置规则。',
                    'available_roots':['library/lcda','library/hamiltonian','skills/pqcd-master','tools'],
                    'hint':'vector_current/tensor_current 等定义在 pqcd_context.feynman_rules.rules，不是 Hamiltonian.txt 中的条目。'}
            if any(part.startswith('.') for part in target.relative_to(root).parts):raise ValueError('不读取隐藏文件或配置')
            files=[target] if target.is_file() else sorted(p for p in target.rglob('*') if p.is_file())
            matches=[];scanned=0
            for path in files:
                if path.suffix.lower() not in REFERENCE_SUFFIXES or any(part.startswith('.') or part=='__pycache__' for part in path.relative_to(root).parts):continue
                scanned+=1
                for i,line in enumerate(path.read_text(encoding='utf-8').splitlines()):
                    if query.casefold() in line.casefold():
                        matches.append({'path':str(path.relative_to(root)),'line':i+1,'text':line[:1200]})
                        if len(matches)>=limit:break
                if len(matches)>=limit or scanned>=300:break
            return {'status':'ok','matches':matches,'scanned_files':scanned,'truncated':len(matches)>=limit}
        if name == 'construct_plan':
            from tools.pseudoscalar_plan import build_plan
            from tools.particle_catalog import lookup
            from tools.calculation_reduction import select_lcda, initial_slots
            contract=self.current_contract()
            process = contract.get('process')
            if not process or len(process['finals']) != 1:
                return dict(status='unsupported',reason='This constructor needs one confirmed final state')
            initial, final = (lookup(p['name']) for p in (process['initial'], process['finals'][0]))
            if initial is None or final is None or any(len(p.get('lcda_candidates',[])) != 1 for p in (initial,final)):
                return dict(status='unsupported',reason='Use the generic plan when a unique LCDA is unavailable')
            initial_model = select_lcda(initial,args.get('initial_model'))
            final_model = select_lcda(final,args.get('final_model'))
            library=self.bridge.context(states=[initial_model,final_model])
            hard_choices = dict(contract.get('hard_approximations') or {})
            # The public constructor emits only extra rules; compile_plan
            # supplies the transverse and standard mass defaults.
            for key in ('numerator_transverse_zero','denominator_transverse_retained'):
                hard_choices.pop(key,None)
            if {'b','anti_b'} & set(initial.get('constituents', [])):
                hard_choices.pop('heavy_mass_equal_hadron',None)
            if 'massless_quark_flavors' in hard_choices:
                hard_choices['massless_quark_flavors'] = [
                    flavor for flavor in hard_choices['massless_quark_flavors'] if flavor not in ('u','d','s')]
            result=build_plan(initial_model,final_model,contract,library,
                direction=args.get('direction','minus'),twists=args['twists'],integration=args.get('integration',{}),
                hard_approximations=hard_choices)
            result.pop('strategy',None)
            if result.get('status')=='constructed':
                from tools.physical_plan import model_plan_from_internal
                result['plan']=model_plan_from_internal(result['plan'],contract['process'])
                parameters = result['plan']['output']['numeric_parameters']
                if not parameters.get('integration'):
                    parameters.pop('integration',None)
                projectors = library.get('projectors',library.get('selected_projectors',[]))
                projector = next((p for p in projectors if p['name'] == initial_model), {})
                try:
                    initial_slots(initial, projector)
                except ValueError:
                    return result
                state = next(s for s in result['plan']['kinematics']['states'] if s['state'] == 'initial')
                for field in ('partons','convolution','lcda_symbols'):
                    state.pop(field,None)
            return result
        if name in {'calculation_reduction','strategy_reduction'}:
            from tools.strategy_reduction import build
            from tools.physical_plan import compile_plan
            contract=self.current_contract();plan,selection=compile_plan(args['plan'],contract)
            if name=='calculation_reduction':
                return dict(status='reduced',plan=plan,calculation_reduction=selection['calculation_reduction'],flavor_selection=selection)
            return dict(build(plan,task_contract=contract),flavor_selection=selection)
        if name == 'select_delegated':
            from tools.task_contract import normalize_process,normalize_observable
            contract=self.current_contract();facts={}
            for key in ('process','observables','q2_points_GeV2'):
                if key not in args:continue
                field={'q2_points_GeV2':'q2'}.get(key,key)
                if not (contract.get('delegations') or {}).get(field):
                    raise ValueError('用户尚未授权AI选择 '+field+'；不能以草稿代替真实回答。')
                value=args[key]
                if key=='process':
                    value=normalize_process(value)
                    if value is None:raise ValueError('所选物理态须有明确组成')
                elif key=='observables':value=[normalize_observable(x) for x in value]
                elif not isinstance(value,list) or not value or any(type(x) not in (int,float) for x in value):raise ValueError('数值点须为非空列表')
                facts[key]=value
            if not facts:raise ValueError('没有提交被授权的选择')
            return {'status':'delegated_selection','confirmed_facts':facts,'reason':args['reason']}
        if name == 'solve_kinematics':
            from tools.planning_kinematics import solve_two_body_kinematics
            if 'initial_rapidity' in args:raise ValueError('初态静止系由 calculation_reduction 固定，不接受 initial_rapidity 选择。')
            return solve_two_body_kinematics(**args)
        if name in {'save_plan_draft', 'run_calculation'}:
            import yaml
            drafts=canonical_drafts(args,self.session.directory if name=='run_calculation' else None,
                                    task_contract=self.current_contract())
            plan_yaml,strategy_yaml=drafts['plan_yaml'],drafts['strategy_yaml']
            if name=='save_plan_draft':
                (self.session.directory/'physical-plan.draft.yaml').write_text(drafts['model_plan_yaml'],encoding='utf-8')
                (self.session.directory/'flavor-selection.json').write_text(
                    json.dumps(drafts['flavor_selection'],ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
                (self.session.directory/'calculation-reduction.json').write_text(
                    json.dumps(drafts['calculation_reduction'],ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
                (self.session.directory/'strategy-reduction.json').write_text(
                    json.dumps(drafts['strategy_reduction'],ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
                previous={}
                for key,file in (('plan_yaml','plan.draft.yaml'),('strategy_yaml','strategy.draft.yaml')):
                    path=self.session.directory/file
                    previous[key]=path.read_text(encoding='utf-8') if path.is_file() else ''
                    path.write_text(drafts[key],encoding='utf-8')
                return self.review_draft(plan_yaml,strategy_yaml,args.get('review_response'),
                    previous['plan_yaml']+'\n'+previous['strategy_yaml'],previous['plan_yaml'],previous['strategy_yaml'],
                    strategy_reduction=drafts['strategy_reduction'],flavor_selection=drafts['flavor_selection'])
            if not str(args.get('review_notes','')).strip():
                raise ValueError('提交前须记录真实检查与审查意见处理结果')
            self.require_review(plan_yaml,strategy_yaml)
            settings=self.selected_settings(args)
            contract=self.current_contract()
            review=self.session.state['plan_review']
            expected=review.get('task_contract_sha256')
            if expected and expected!=sha256_text(json.dumps(contract,sort_keys=True,ensure_ascii=False)):
                raise ReviewGateError('本次用户任务已变化；须按新任务重新保存草稿和检查')
            result=self.bridge.prepare(plan_yaml,strategy_yaml,**settings,analytic_only=False,task_contract=contract)
            for file,text in [('plan.yaml',plan_yaml),('strategy.yaml',strategy_yaml),('planning-response.md',args['review_notes'])]:
                (self.session.directory/file).write_text(text,encoding='utf-8')
            if result.get('run_id') and result['run_id'] not in self.session.state['runs']:
                self.session.state['runs'].append(result['run_id'])
            self.session.save()
            if result.get('status')=='error' or not result.get('run_id'):return result
            return CalculationPipeline(self.bridge,self.session,self.emit).run(result['run_id'])
        if name=='resume_calculation':
            run_id=args['run_id'];directory=self.bridge.run_directory(run_id)
            contract=self.current_contract()
            saved=directory/'task_contract.json'
            if saved.is_file():
                frozen=json.loads(saved.read_text(encoding='utf-8'))
                if contract and contract!=frozen:
                    raise ReviewGateError('已有运行属于不同的冻结任务，不能用来完成本次计算。')
            elif contract:
                # Legacy runs have no host fact snapshot. Check their actual
                # frozen inputs against this task before reusing any artifacts.
                report=spec_check.run((directory/'plan.yaml').read_text(encoding='utf-8'),
                    (directory/'strategy.yaml').read_text(encoding='utf-8'),task_contract=contract)
                if report['status']=='fail':raise ReviewGateError('旧运行与本次任务不一致；需要按本次输入创建新运行。')
            return CalculationPipeline(self.bridge,self.session,self.emit).run(run_id)
        if name == 'pqcd_status': return self.bridge.status(**args)
        if name == 'read_artifact':
            path = self.artifact(args['run_id'], args['relative_path'])
            if path.suffix not in {'.tex','.py','.json','.yaml','.yml','.txt','.md','.log','.cxz'}: raise ValueError('只读取文本产物')
            start, count = args.get('start_line',1), args.get('line_count',160)
            if start < 1 or not 1 <= count <= 400: raise ValueError('行号/行数超出范围')
            lines = path.read_text(encoding='utf-8').splitlines()
            return dict(status='ok', path=str(path), total_lines=len(lines), start_line=start, text='\n'.join(lines[start-1:start-1+count]))
        if name in {'write_note', 'compile_note'}:
            path = self.artifact(args['run_id'], args['relative_path'])
            if path.suffix != '.tex' or not path.is_file(): raise ValueError('只处理已生成的 TeX 文稿')
            if name == 'write_note':
                path.write_text(args['tex'], encoding='utf-8'); return dict(status='ok',path=str(path))
            compiler = shutil.which('xelatex') or shutil.which('pdflatex')
            if not compiler: return dict(status='error',error='没有 xelatex/pdflatex；已保留 TeX，尚未生成 PDF。')
            outputs = []
            for _ in range(2):
                p = subprocess.run([compiler,'-interaction=nonstopmode','-halt-on-error','-no-shell-escape',path.name],
                    cwd=path.parent,stdin=subprocess.DEVNULL,capture_output=True,text=True,timeout=120)
                outputs.append(p.stdout+p.stderr)
                if p.returncode: break
            log = path.with_suffix('.compile.log'); log.write_text('\n'.join(outputs),encoding='utf-8')
            pdf = path.with_suffix('.pdf'); ok = p.returncode == 0 and pdf.is_file() and pdf.read_bytes().startswith(b'%PDF-')
            return dict(status='ok' if ok else 'error',pdf=str(pdf) if ok else None,log=str(log),
                layout_warnings=[v for output in outputs for v in output.splitlines() if 'Overfull' in v],
                check_scope='TeX compilation and log warnings; no visual inspection claimed')
        raise ValueError('未知工具：'+name)

class Dialogue:
    def __init__(self, session, completion, tools, *, emit=print, max_rounds=200):
        self.session, self.completion, self.tools = session, completion, tools
        self.emit, self.max_rounds = emit, max_rounds
    def answer_pending(self):
        pending = self.session.state.get('pending_question')
        if not pending: return True
        value = self.tools.ask(pending['question'], pending.get('choices'), setting=pending.get('setting'))
        if value['status'] == 'awaiting_user': return False
        self.session.messages[pending['message_index']]['content'] = json.dumps(value,ensure_ascii=False)
        self.session.state.update(pending_question=None,status='ready'); self.session.save(); return True
    def recover_interrupted(self):
        messages = self.session.messages
        index = next((i for i in range(len(messages)-1,-1,-1) if messages[i]['role']=='assistant'),None)
        if index is None: return
        answered = {m.get('tool_call_id') for m in messages[index+1:] if m['role']=='tool'}
        for call in messages[index].get('tool_calls',[]):
            if call['id'] not in answered:
                messages.append(dict(role='tool',tool_call_id=call['id'],content=json.dumps(dict(status='interrupted',
                    reason='上次调用未记录完成；先读取已有 run_id 的状态，不重复已成功步骤。'))))
        self.session.save()
    def turn(self, user_text=None):
        if self.session.state.get('pending_question'): raise ValueError('先回答保存的问题')
        if user_text is not None:
            self.session.messages.append(dict(role='user',content=user_text))
            state = self.session.state
            if (state.get('pipeline_status') == 'complete' and state.get('active_run')
                    and result_only_followup(user_text)):
                run_id = state['active_run']
                contract_path = self.tools.bridge.run_directory(run_id)/'task_contract.json'
                pipeline = CalculationPipeline(self.tools.bridge,self.session,self.emit)
                if (not contract_path.is_file() or json.loads(contract_path.read_text(encoding='utf-8'))
                        == contract_from_messages(self.session.messages)):
                    pipeline.show_saved_moduli(run_id)
                    state['status']='ready'
                    self.session.save()
                    return 'ready'
        self.session.state['status']='running'; self.session.save()
        for _ in range(self.max_rounds):
            try: message = self.completion(self.session.messages, TOOL_SCHEMAS)
            except Exception as exc:
                self.session.state.update(status='model_error',model_error_type=type(exc).__name__); self.session.save()
                self.emit(f'模型请求失败（{type(exc).__name__}）；会话已保存，可续接。'); return 'model_error'
            if message.get('role') != 'assistant': raise ValueError('模型回复必须是 assistant 消息')
            self.session.messages.append(message); self.session.save()
            calls = message.get('tool_calls') or []
            repairing = (self.session.state.get('plan_review') or {}).get('decision') == 'revise'
            if message.get('content') and not (calls and repairing):
                self.emit('\nPQCD：'+message['content'])
            if not calls:
                self.session.state['status']='ready'; self.session.save(); return 'ready'
            # Reconsider strategy after seeing the answer, before any sibling calculation.
            question = next((c['id'] for c in calls if c['function']['name']=='ask_user'),None)
            calculation = next((c['id'] for c in calls if c['function']['name'] in {'run_calculation','resume_calculation'}),None)
            exclusive = question or calculation
            calculation_result = None
            calculation_failed = None
            pending = None
            for call in calls:
                try:
                    args = json.loads(call['function']['arguments'])
                    if not isinstance(args,dict): raise ValueError('工具参数必须是 JSON object')
                    value = (dict(status='deferred',reason='先完成当前问题或完整计算，再处理其他调用。') if exclusive and call['id']!=exclusive
                             else self.tools.call(call['function']['name'],args))
                except Exception as exc:
                    value = dict(status='error',error=f'{type(exc).__name__}: {exc}')
                    if call['id']==calculation and not isinstance(exc,ReviewGateError):
                        calculation_failed = value
                index = len(self.session.messages)
                self.session.messages.append(dict(role='tool',tool_call_id=call['id'],content=json.dumps(value,ensure_ascii=False,default=str)))
                if value.get('status') == 'awaiting_user': pending = dict(question=value['question'],choices=value['choices'],message_index=index, **({'setting': value['setting']} if value.get('setting') else {}))
                if call['id']==calculation and not question:
                    calculation_result=value
                    if value.get('status') not in {'ok', 'deferred', 'awaiting_user'}:
                        calculation_failed = value
                self.session.save()
            self.session.state.update(pending_question=pending,status='awaiting_user' if pending else 'running'); self.session.save()
            if pending:
                self.emit('问题和会话已保存，下次用 --resume 继续。'); return 'awaiting_user'
            if calculation_result is not None and calculation_result.get('status') == 'ok':
                self.session.state['status']='ready'; self.session.save()
                return 'ready'
            if calculation_failed is not None:
                error = calculation_failed.get('error') or calculation_failed.get('stopped_at') or '未知错误'
                self.emit('[计算] 已停止：' + str(error)[:400])
                self.emit('[计算] 错误已保存；需要时修改 YAML 后重新送审，或直接告诉我要怎么处理。')
                self.session.state.update(status='calculation_error', calculation_error=str(error)[:2000])
                self.session.save()
                return 'ready'
        self.session.state['status']='round_limit'; self.session.save()
        self.emit('本轮工具调用达到上限，会话已保存。'); return 'round_limit'
