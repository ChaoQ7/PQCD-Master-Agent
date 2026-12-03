"""Nested model-tool schemas for the same objects checked by plan_schema.

The schema exposes the field tree before generation.  The shared deterministic
validator still checks cross-field identities, library bindings and physics.
"""
from copy import deepcopy

from .plan_schema import (OUTPUT_ITEMS,COORDINATES,CURRENT_TYPES,DECOMPOSITION_TYPES,
                          EXTRACTION_METHODS,COEFFICIENT_PATTERN)
from .numerical_parameters import MAX_WARMUP_ROUNDS


ID_PATTERN = r'^[A-Za-z][A-Za-z0-9_]*$'


def _object(properties, required=(), description=None):
    result = {'type':'object', 'properties':properties,
              'required':list(required), 'additionalProperties':False}
    if description: result['description']=description
    return result


def _array(items, *, minimum=0, unique=False, description=None):
    result={'type':'array','items':items,'minItems':minimum}
    if unique:result['uniqueItems']=True
    if description:result['description']=description
    return result


def _text(description=None):
    result={'type':'string','minLength':1}
    if description:result['description']=description
    return result


def _identifier(description=None):
    return dict(_text(description),pattern=ID_PATTERN)


def _map(values, description=None, *, identifiers=True):
    result={'type':'object','additionalProperties':values}
    if identifiers:result['propertyNames']={'pattern':ID_PATTERN}
    if description:result['description']=description
    return result


def _scalar(description=None):
    result={'anyOf':[_text(),{'type':'number'}]}
    if description:result['description']=description
    return result


def _components():
    return dict(_array(_scalar(),minimum=4),maxItems=4,
        description='四个有质量量纲的实际动量分量；光锥按 component_order，Cartesian 按 [t,x,y,z]。不能只给无量纲分数。')


def _coordinates():
    return {'type':'string','enum':list(COORDINATES)}


def _component_order():
    return dict(_array({'type':'string','enum':['plus','minus','x','y','t','z']},minimum=4,unique=True),maxItems=4,
        description='light_cone 使用 plus/minus/x/y 各一次；cartesian 固定 [t,x,y,z]。')


def _numeric_parameters():
    parameter={'anyOf':[{'type':'number'},_object({'real':{'type':'number'},'imag':{'type':'number'}},('real','imag'))]}
    integer=lambda minimum=0:{'type':'integer','minimum':minimum}
    integration=_object({
        'nitn':dict(integer(1),description='正式积分轮数；默认 5。'),
        'neval':dict(integer(1),description='每轮采样点数；默认 20000。'),
        'warmup':dict(integer(),maximum=MAX_WARMUP_ROUNDS,description='预热轮数，默认 3；不是预热采样点数。'),
        'batch_size':integer(1),
        'seed':{'type':'integer'},'endpoint_cut':{'type':'number'},'bmax':{'type':'number'},
        'sampling':{'type':'string','enum':['shared','sequential_observables']}},
        description='数值积分设置。不要求改变精度时省略以使用默认值；neval 是每轮采样数，nitn 和 warmup 都是轮数。')
    evolution=_object({
        'scheme':_text(),'nf':integer(1),'lambda_qcd':{'type':'number'},
        'mu_min':{'anyOf':[{'type':'number'},{'type':'null'}]},
        'threshold_c':{'type':'number'},'exponent_min':{'type':'number'},
        'exponent_max':{'type':'number'},'beta2':{'type':'number'},'euler_gamma':{'type':'number'}})
    binding=_object({
        'path':_text(),'state':_text(),'distribution':_text(),
        'coordinates':_array(_identifier(),minimum=1,unique=True),
        'overrides':_map(deepcopy(parameter),'只覆盖本次明确选择的模型参数；其他库参数沿用。')},
        description='可只给 overrides，保留上游实际绑定的库、分布和坐标。')
    return _object({
        'symbols':_map(parameter,'本次数值标量；只接受有限实数或 {real,imag}，不用说明文字代替绑定。'),
        'integration':integration,'evolution':evolution,
        'lcda_bindings':_map(binding),
        'observable_transform':{'type':'string','enum':['identity','absolute']},
        'wilson':_object({'scheme':_text()}),
        'q2':{'type':'number'},'q2_GeV2':{'type':'number'},
        'q2_points_GeV2':_array({'type':'number'},minimum=1)},
        description='本字段仅位于 output.numeric_parameters；不可写到 calculation 下。q² 单位 GeV²，实际动量仍会回代核验。一个运行只计算一个点，扫描必须拆成多个运行。')


def plan_schema():
    """Return a fresh JSON Schema for the complete generic plan object."""
    matrix_element=_object({
        'definition':_text('所求矩阵元，含初末态、实际插入和自由指标；strategy 中逐字引用。'),
        'coefficient_policy':{'type':'string','enum':['library','unit']},
        'insertion_factor':_scalar('只乘一次的插入因子，如字符串 1 或 -I。'),
        'kinematic_variables':_map(_scalar(),'独立不变量的说明；文字关系不产生可执行矢量或标量绑定。',identifiers=False)},
        ('definition','coefficient_policy','insertion_factor'))
    process=_object({
        'initial':_text('初态所选 LCDA/物理库名称；实际身份还必须与 host 冻结的价夸克组成一致。'),
        'finals':_array(_object({'id':_identifier(),'name':_text()},('id','name')),minimum=1)},('initial','finals'))
    task=_object({
        'name':_text(),'description':_object({'process':process,'observable':_text()},('process','observable')),
        'task_mode':{'type':'string','enum':['standard']},'matrix_element':matrix_element},
        ('name','description','matrix_element'))
    parton=_object({
        'constituent':{'anyOf':[_identifier('真实粒子/反粒子，例如 b、anti_u。'),{'type':'integer','minimum':1}],
            'description':'普通态填实际味道；仅声明 flavor_components 时填 1..N 的场槽编号。'},
        'momentum':_identifier('同一计划中唯一的部分子动量 ID。'),
        'components':_components()},('constituent','momentum'))
    chart=_object({
        'independent_parton':_identifier('引用本态 partons[].momentum 的精确 ID，不填味道或 CQ 场槽。'),
        'fraction':_identifier('该线实际携带的积分分数；从定义此分数的非零光锥分量检查。'),
        'transverse_components':dict(_array(_identifier(),minimum=2,unique=True),maxItems=2)},
        ('independent_parton','fraction','transverse_components'))
    state=_object({
        'state':_identifier('initial 或与 task.description.process.finals[].id 相同的 ID。'),
        'momentum':_identifier('本态总动量名称；由全部部分子分量求和得到。'),
        'partons':_array(parton,minimum=1),
        'lcda':_text('实际库模型名称；不会替代已确认的物理态身份。'),
        'lcda_symbols':_map(_identifier(),'库符号 → 任务符号的标识符映射，不放数字或表达式。'),
        'convolution':_object({'independents':_array(chart)},('independents',)),
        'flavor_components':_array(_array(_scalar(),minimum=2),minimum=1,
            description='每行为 [态系数, flavor_1, ..., flavor_N]，各部分子的 constituent 必须使用 1..N。'),
        'flavor_component':{'type':'object','description':'由引擎味道展开产生的内部记录；新计划无需填写。'}},
        ('state','momentum','partons'))
    vector=_object({
        'id':_identifier(),'components':_components(),
        'expression':_text('已有矢量的可执行线性组合，例如 p-p_prime。'),
        'coordinates':_coordinates(),'component_order':_component_order()},('id',),
        '辅助矢量必须只给 components 或 expression 其中一项。')
    constraints=_object({
        'mass_squared':_map(_scalar(),'外态 ID 或总动量名 → 质量平方约束。'),
        'q2':_scalar('本次用户选择的动量转移平方，程序由实际部分子分量回代验证。')})
    kinematics=_object({
        'coordinates':_coordinates(),'component_order':_component_order(),
        'states':_array(state,minimum=2),'vectors':_array(vector),'constraints':constraints},
        ('coordinates','states'))
    calculation=_object({
        'order':_text('微扰阶次说明；可执行耦合次数用 gs_power 明确填写。'),
        'gs_power':{'type':'integer','minimum':0,
            'description':'实际顶点的 g_s 总幂次，不是胶子条数。单胶子交换含两个 q-q-g 顶点，为 g_s²；其他过程按实际顶点处理。'},
        'loops':{'type':'integer','minimum':0},
        'propagator_mass_symbols':_map(_identifier()),
        'twists':_array({'anyOf':[{'type':'integer','minimum':1},
            {'type':'string','pattern':r'^twist-(?:[1-9][0-9]*|unclassified)$'}]},minimum=1),
        'approximations':_array(_text('可执行的分子/分母近似，引用实际符号并说明作用域。'))},
        ('gs_power','loops','twists'))
    output=_object({'items':_array({'type':'string','enum':sorted(OUTPUT_ITEMS)},minimum=1,unique=True),
                    'numeric_parameters':_numeric_parameters()},('items',))
    return _object({'task':task,'interaction':_object({
        'kind':{'type':'string','enum':['operator','hamiltonian']},
        'names':_array(_text(),minimum=1,unique=True),'bindings':_map(_identifier())},('kind','names')),
        'kinematics':kinematics,'calculation':calculation,'output':output},
        ('task','interaction','kinematics','calculation','output'),
        '填写通用计划字段。结构校验和共享物理检查通过后，程序再保存 YAML。')


def strategy_schema():
    """Return a fresh JSON Schema for the generic coefficient strategy."""
    definition=_object({
        'interaction':_text('与 plan.interaction.names 中的实际算符逐一对应。'),
        'current':{'type':'string','enum':list(CURRENT_TYPES),
            'description':'矩阵元实际代数形状：单自由 Lorentz 指标通常 vector(4×1)，反对称双指标 tensor(4×4)；matrix 用于开放 Dirac 矩阵链，scalar 无自由指标。'},
        'matrix_element':_text('与 plan.task.matrix_element.definition 逐字相同。'),
        'decomposition':_text(),'conventions':_text(),
        'decomposition_type':{'type':'string','enum':list(DECOMPOSITION_TYPES)},
        'basis':_array(_text('实际绑定符号组成的可执行基底；矢量平方用 SP(p,p)，不用 p**2。'),minimum=1),
        'coefficients':_array({'type':'string','pattern':COEFFICIENT_PATTERN},minimum=1,unique=True,
            description='每个基底对应一个唯一局部系数；系数个数必须等于基底个数。'),
        'observables':_map(_text('物理观测量到局部系数和已绑定标量的表达式。'),
            '例如 Fplus、F0、FT；必须还原所采用的物理定义。'),
        'angular_variables':{'anyOf':[{'type':'object'},_array(_text(),minimum=1)]},
        'pairing':{'anyOf':[_text(),{'type':'object'}]},
        'normalization':_scalar(),'source':_text()},
        ('interaction','current','matrix_element','decomposition','conventions','basis','coefficients','observables'))
    method=_object({
        'interaction':_text(),
        'method':{'type':'string','enum':list(EXTRACTION_METHODS),
            'description':'vector 常用 gram_projection；tensor 常用 tensor_contraction；matrix/scalar 用 component_solve。分波与物理螺旋度需各自投影方法。'},
        'steps':_array(_text(),minimum=1),'checks':_array(_text(),minimum=1),
        'substitutions':_map(_scalar(),identifiers=False),'numerator_substitutions':_map(_scalar(),identifiers=False),
        'left_projector':_text(),'right_projector':_text()},('interaction','method','steps','checks'))
    return _object({
        'matrix_element_definitions':{'anyOf':[{'type':'null'},_array(definition,minimum=1)]},
        'extraction_method':{'anyOf':[{'type':'null'},_array(method,minimum=1)]},
        'pqcd_reduction':_object({'enabled':{'type':'boolean'},'exchange_topologies':{'type':'boolean'}},('enabled',))},
        ('matrix_element_definitions','extraction_method'),
        '两项都为 null 时保留矩阵元；提取系数时两项都填写并按 interaction 对应。')


def tool_schemas():
    """Schemas for the ``plan`` and ``strategy`` tool arguments, without shared state."""
    return {'plan':plan_schema(),'strategy':strategy_schema()}
