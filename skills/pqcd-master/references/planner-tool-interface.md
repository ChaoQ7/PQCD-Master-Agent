# 规划 YAML 与计算工具的接口

按根目录 `plan_template.yaml` 和工具的公开结构提交计划。必填 `task.calculation_type`、`task.process`、`calculation.loops` 和 `calculation.twists`。标准两体振幅只需额外给出本次采用的末态质量近似等独立物理输入。需要数值设置时，将指定的 VEGAS 采样写入 `output.numeric_parameters.integration`，将实际缺少或明确指定的数值输入放在 `output.numeric_parameters`。

LCDA 参数从模型库读取，费米常数、CKM 和已登记的 Wilson 处方从哈密顿量库绑定，X-resummation 提供演化默认值，数值工具默认保留复振幅。公开计划省略这些已有的值。宿主生成五工具使用的内部计划与策略，技术字段及调用方式见 [工具契约](tool-interfaces.md)。

固定计算字段由 calculation_reduction 补入。标准单重介子及单重重子省略初态条目，由程序按实际 LCDA 生成初态总动量和积分坐标。介子有一条独立轻旁观线，重子有两条并与 CQ 槽位同序，重夸克取总动量减这些线的四动量。初态总动量按所选外态质量 M 生成 `(M/Sqrt(2), M/Sqrt(2), 0, 0)`。双重介子或未匹配规则的初态沿用显式输入。公开 plan 不填写 coordinates/component_order；不存在独立辅助矢量时省略 vectors。记录见 calculation-reduction.json。以下 Cartesian 能力用于理解旧内部工具或导入时的坐标转换。

## 统一物理规划

先按 [技能入口](../SKILL.md#计算前先确认初末态与任务范围)确定实际初末态和相互作用。默认由外态及流确定对应完整形状因子组，不询问组合；用户主动给出子集时沿用。流跃迁与非轻子衰变或实际外态有歧义时，仍澄清该物理差异。只补缺少的数值点、引擎、Dirac 模式及必要非默认模型输入，分轮提问。交付固定为完整五步数值及中间产物。

内部 plan.task.matrix_element 由程序生成所求对象、coefficient_policy 和 insertion_factor。策略约化工具按实际外态和插入生成 matrix_element_definitions/extraction_method 和可执行的 observables 映射；模型不填写 strategy。用户自然语言目标只在对话及宿主任务记录中保存，不用说明文字驱动计算。内置定义缺失时报告程序缺项，不要求用户反复提供已内置的定义。产物字段 coefficients/amplitude 等保持原契约。

## 程序生成的相互作用与固定输出

内部 interaction.kind 只允许 hamiltonian/operator，names 引用库；bindings 绑定库中味道占位符。程序从标准粒子名展开组分并选择相互作用，公开 plan 不填写这些字段。内部 calculation.gs_power/loops 控制图阶次，公开计划只填写 loops，最低 gs_power 由所选算符及实际连通图确定；独立 agent 固定完整五步，output.items 由程序确定。
原 prepare/run_id 工具入口不变。详见 [工具契约](tool-interfaces.md)。
不按过程名称、外态数量或库的 type 标签限制工具调用。

## 当前支持范围与输出

两介子任务的物理定义见 [两介子接口](two-meson-interface.md)。通用路径从规则和库绑定顶点、流向、CQ 矩阵和动量；不要求已有通道模板或历史成功记录。内置 vector、axial、scalar、pseudoscalar、tensor、pseudotensor 双线性流均使用相同的端点接口。自由洛伦兹指标保留并逐分量收缩；外部源携带初末态的动量差。capabilities 表示工具可调用，实际运算由消费阶段检查，不能据此预先宣布未来步骤成功。数值编译器当前识别径向核；遇到其他积分应报告具体积分结构，不归因于过程类别。

后端保留 amplitude、coefficients、convolution_formula、numerical_program、numerical_result 等产物名称。独立 agent 固定完整五步数值流程，由宿主在保存前确定输出项；这些后端能力不构成额外的用户交付选择。形状因子分解策略由 strategy_reduction 自动生成，仍接受共享程序检查及独立审查。五个计算工具消费同一次运行的冻结输入，不使用模型手写硬核。

## 计划字段与绑定

- 初末态从标准名称表选择，各态通过可选 `lcda` 字段引用 CQ 库；单一模型可由程序填入。标准身份已确定组分，公开部分子只按表中槽顺序填写 momentum/components；constituent 由程序生成。B、K 等未定电荷名称需要明确，B-、K- 不重复询问组分。
- 需要显式运动学的状态按标准目录提供部分子分量，统一使用光锥顺序 `[plus, minus, x, y]`。动量分量具有质量量纲，分数 x1、x2 无量纲。X-amplitude 按库场槽、bra/ket 和程序填入的味道绑定 DA 分数，并执行必要的 C 转换。三夸克 CQ 按 alpha、beta、gamma 槽顺序绑定。
- 强子四动量由其部分子求和；通用路径保留动量标识。calculation_reduction 自动生成可由现有输入确定的 q、光锥参考对、纵向极化和守恒确定的子动量。公开 `kinematics.vectors` 只接收独立物理分量，不接收 expression 或重复生成项；无独立矢量时省略。各态的 `lcda_symbols` 可绑定独立矢量名，生成项按同一映射写入内部计划。一般矩阵别名在 CQ 的 `definitions` 中定义，不作为标量处理。
- `pipi_charged_P` 的约化形状因子可省略末态运动学。程序按 q²、ω 和选定 LCDA 生成部分子动量、子介子动量与极化。角因子沿用内置定义，在代数点 ζ=0 处理，公开计划只填写实际独立输入。
- 表达式为算术数据：Sqrt、I、Pi 等已实现名称，乘法写 *，乘方写 **。不写 LaTeX 指标表达式作为可执行分量。
- twist 逐态与 CQ 条目取交集。B 的 twist-unclassified 不得改标 twist-2；需要保留时在全局 twists 中显式列出。K 可选 2、3，不能声称 FT 必须新增张量 twist-2 DA。

## 近似必须能传给化简工具

### 卷积独立变量的明确标识

标准初态由程序生成全部 `convolution.independents`。显式输入需要指定卷积坐标时，`independent_parton` 精确引用同一状态的 `partons[].momentum`，n 个价部分子对应 n−1 个独立动量。相同味道可出现多次，因此使用动量标识。

例如某态中轻旁观者的 momentum 为 k1，选择这条线时写（其槽顺序由标准目录确定）：

```yaml
convolution:
  independents:
    - independent_parton: k1
      fraction: x1
      transverse_components: [k1x, k1y]
```

若末态声明 `s` 的 momentum 为 `k1_prime`、`anti_u` 的 momentum 为 `k2_prime`，并且 x2/k2x/k2y属于后者，填写 `independent_parton: k2_prime`。选另一条线作为独立变量时，其分量及 LCDA 分数绑定也须自洽，不只交换标签。

标准光锥分量允许工具自动识别；Cartesian 或无法唯一辨认时必须显式填写。默认选择的部分子带 `-k2x` 等表达式时，可显式选择具有所声明独立坐标的那条线。报错应列出该态的真实 momentum 名称，不让用户猜接口。该字段只确定积分坐标，不修改外态四动量、流或 LCDA。

准备阶段会对声明的 components 做符号检查：independent_parton 的非零纵向定义分量必须是 fraction 乘同方向的总动量分量，横向分量必须等于声明的两个坐标。不施加分子近似来掩盖错误，不静默交换 x 与 1−x 或翻转横动量。Cartesian 使用后端固定顺序 [t, x, y, z]；光锥按 component_order 读取。

完整形状因子规划还须逐态检查：强子总动量在固定外部运动学下不依赖内部积分分数/横动量。若两条末态价夸克被放在相反光锥方向，使总P的两个纵向分量分别依赖x和1−x，就不符合固定外态的大反冲约定，不能只补chart名称后继续。

### 交换贡献不能沿用不匹配的约化动量

涉及末态/部分子交换或硬核复用时，按[交换图与动量约定](exchange-momenta.md)区分完整外态置换、端点分数反射和函数参数换位。发射图先由旁观者连接确定反冲介子；文献单光锥 B 动量依赖该方向，不是全图通用的软四动量。映射外态时同步处理 LCDA、分数、横向坐标、辅助矢量与近似；输入只有一组动量不能声称已自动覆盖需要不同约化方向的所有图。先在来源处实现相应映射再计算，不能在数值端靠截断奇点补救。

### 动量定义与替换名称必须一致

`momentum: k1_prime` 只是四动量的标识，不会自动定义 `k1_prime_x`、`k1_prime_y` 等标量分量。实际变量由 `components` 中的表达式决定。规划、审查、修订都必须逐一核对近似规则的左侧名称能在本次动量／投影表达式中找到；不能根据四动量名字凭空生成分量名，再把这个不存在的变量设为零。

例如 `components: [x2*p_prime_plus, x2*p_prime_minus, x2*p_prime_x, x2*p_prime_y]` 定义的是 `k1_prime=x2*p_prime`。若仅要消掉此表达式的横向分量，应替换 `p_prime_x=0,p_prime_y=0`，不能写 `k1_prime_x=0,k1_prime_y=0`。这只是该比例动量定义下的代数关系，不是具有独立部分子横动量的 k_T 因子化输入。

请求当前径向 Fourier／PQCD 卷积时，应按所选近似显式保留独立部分子横动量。两个组成部分子的横向分量可以写成 `[k1x,k1y]` 与 `[-k1x,-k1y]`（末态另用 `k2x,k2y`），使强子总横动量为零，同时部分子横动量非零。程序在分子把实际卷积横动量取零，分母保留；不能以强子横动量为零推断所有部分子横动量都为零，也不能先让整个部分子动量等于强子动量的比例，再宣称分母保留了独立横动量。

规划交付前检查：每条横向替换是否对应实际表达式，分子和分母的处理是否分开，以及部分子动量求和是否仍满足强子动量定义。若用户明确要求共线计算，保留该要求并说明它与当前径向 Fourier 工具的适用性，不擅自改成 k_T 计算。

Calculation 约化从实际卷积坐标生成分子横动量清零规则；分子、分母都令 m_u=m_d=m_s=0，含底初态还用初强子质量替换 m_b。仅另行采用的硬核规则写入公开 calculation.approximations。例如某些重到轻大反冲方案另取分子初态旁观分数 x1=0：

```yaml
approximations:
  - "numerator: x1=0"
```

该规则仅用于采用相应大反冲方案的任务。替换按列表顺序执行，分子与分母各自保留用户已指定的质量替换。分子令 x1=0 不意味着分母、LCDA 或 Sudakov 也令其为零。若用户要求与现有工具能力冲突，在规划时说明具体冲突，不能用模糊的“稍后化简”掩盖。

X-resummation 的通用坐标与径向坐标共用上述规则解析。分子、分母分别执行各自的替换；同一条中的替换同时执行，不同条按顺序执行。硬分子替换覆盖总表达式、逐 LCDA 硬系数及开放链矩阵，但 LCDA 分布函数及其参数保持原定义；Sudakov 与 jet 仍从原 LCDA 坐标组装。输出记录实际执行的规则；分子的默认共线处理与 YAML 的显式规则一并记录。其他分数或质量近似需有实际物理输入依据。

现有 run_id 规划流程将原 `output.numeric_parameters` 作为本次调用参数：该流程中 YAML 显式参数优先于上游传递参数；上游值优先于演化 profile 和通用默认值。默认值仅补未填写的键，不能覆盖已有设置。第四步 Python/TeX 与第五步数值程序使用同组实际演化参数；LCDA 的局部 overrides 保留上游绑定的其余字段。显式 `null`、`0`、`false` 不视为空缺，非法值明确报错。未指定 bmax 时由数值工具按实际 Lambda 决定物理上限。

## Fourier 与默认演化的适用条件

现有径向 Fourier 仅支持已实现的两传播子横动量形式：胶子横向项为 (k1T-k2T)^2，夸克横向项为 k1T^2 或 k2T^2，纵向虚度在声明的假设下为正；横向分子经明确近似消去。任意保留全部质量、全部横动量的计划不保证符合该公式。

逐部分子 Sudakov 要求保留的每个轻价夸克/反夸克在共线近似后有一个已声明的非零光锥方向，Q 取其动量分量；不固定初末态各有几个轻夸克。当前双径向 Fourier 核仍限于单末态介子，其距离与硬尺度从实际分母取得。这些要求针对近似后的卷积运动学，不等于对所有任务强制采用无质量末态。若用户运动学与执行器不符，明确报告具体限制，不悄悄改变用户定义。

演化统一使用 resources/configs/sudakov_source.json：遍历外态轻价部分子生成双对数和，再按有来源的外态约定乘 RG；jet 按图拓扑和内部夸克线路由选择，任何含重子或反重子的过程一律不加 jet。任务不提供另一套 evolution 表达式。当前数值 profile 为 beta2=0、保留 A2；实际 Q 保留 eta，双对数因子封顶后再乘 RG。RDLambda 提供逐夸克求和及重子无 jet 的参照，其红外截断、横向距离和数值常数不自动成为所有过程的默认值。完整规则及执行器限制见 evolution-policy.md。积分默认值来自 numerical_defaults.json，不要求用户重复选择历史 v6 方案。外部模型、Sudakov 和硬核 LO 是不同层次，不声称演化由树图推导。

## 策略交接和归一化

策略 YAML 必须先通过 PyYAML 解析。矩阵元、decomposition 和 conventions 是说明字符串，不要把 LaTeX 反斜杠直接放入双引号 YAML 字符串；写成 `bar(s)`、`gamma^mu` 等 ASCII 说明，或使用合法单引号／转义。`basis`、`coefficients` 和 `observables` 仍必须是接口可执行的受限表达式。YAML 解析失败属于策略输出格式错误，应在模型交接前修复。

策略仍用原有两个字段。矢量 Gram 投影、单反对称张量基底收缩已实现。basis 和 observables 是可执行算术字符串，系数名全小写；展示文字可含指标，basis 不可写 p^mu。张量用 Wedge 等已实现运算，整体 i、质量因子必须在基底或系数映射中一致计入。

物理基投影及形状因子/物理标量系数提取由第四工具执行。第三工具完成张量收缩和代数化简，其计算输入仍只有原 `plan.yaml` 与 `amplitudes.py`；原 `strategy.yaml` 由第四工具读取。重子开放链的协变 matrix/scalar component_solve 已实现；通用角分波及物理 helicity 提取须有实际投影运算；未实现时由第四工具对该运算明确报错，不按过程类别禁用工具。

例如 M=f1*p1+f2*p2 对应 Fplus=(f1+f2)/2；F0 关系须由所用质量与 q² 定义推出，不能把不同 eta 定义下的公式混用。只有 p2²=0、eta=1-q²/m² 的约定才使用 ((2-eta)*f1+eta*f2)/2。LCDA 投影矩阵、DA 和归一化由 CQ 编译，不重新手抄，不再额外乘一次衰变常数。

## 规划交付前检查

核对外态与流、动量求和、分数量纲与归属、逐态 twist、可执行近似、Fourier／演化适用条件、请求输出与策略职责。区分真实缺失信息和接口应完成的名称映射。合法 YAML 不保证物理自洽；不能承诺所有符合模板的任务都能被当前后端计算。

## 特定通道示例的使用范围

新计划只以原 plan_template.yaml 为起点，strategy 由程序生成，按本次任务与实际库记录填写。`examples/` 中的完整计划仅用于向人展示接口，或在固定输入下做程序回归；不必为新计算读取最近通道示例，不从示例改写新计划。初末态、电荷道、流、用户主动指定的形状因子子集、质量选择、q² 点、动量和领先幂近似都须与本次已明确的物理任务一致，不能从某个示例自动继承。缺少信息时先澄清初末态，再澄清其余所需输入；即使配置提供 `q2_GeV2`，也不能据此自行选取数值点。完整数值形状因子仍须实际完成五步并报告积分统计误差。
## 内部计划中的味道组分

物理态可以是若干味道配置的线性叠加。宿主从公开计划的标准名称解析完整组分，
并在内部 `kinematics.states` 写入 `flavor_components`。每行是
`[态系数, 第1槽味道, 第2槽味道, ...]`；`partons[].constituent` 使用从 1 开始
的位置编号，各行共用原有动量、四分量和卷积变量。行中所有槽必须完整给出，
`partons` 的编号覆盖 1..N 且不重复。单一明确味道的外态可直接填写原字符串。

```yaml
- state: final1
  lcda: pi
  momentum: p2
  flavor_components:
    - ['1/Sqrt(2)', u, anti_u]
    - ['-1/Sqrt(2)', d, anti_d]
  partons:
    - constituent: 1
      momentum: kq2
      components: [mB*x2/Sqrt(2), 0, k2x, k2y]
    - constituent: 2
      momentum: ka2
      components: [mB*(1-x2)/Sqrt(2), 0, -k2x, -k2y]
```

这些行定义 ket 态展开系数。入态振幅使用该系数，出态 bra 使用其复共轭；
实数的 pi0 系数不受影响。系数使用明确的标量表达式，不从物理态名称猜测、
不自动归一化，也不按概率求和。初末态组份取笛卡尔积；无可连接图的配置
明确记录为零图分量。图枚举只记录权重，X-amplitude 将总外态权重计入一次，
后续工具沿用并相干求和；不再从混合态库重复乘一份味道权重。
同粒子末态的归一化／相空间约定仍须明确，组份展开不自行添加统计因子。

参见 `examples/bs-pi0pi0/plan.yaml` 的内部格式。公开新计划选择标准 pi0 名称后，完整组份由程序填入，模型不手写或删减这些行。

