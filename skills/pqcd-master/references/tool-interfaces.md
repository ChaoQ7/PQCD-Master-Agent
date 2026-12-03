# 统一规划与工具交接接口

独立 agent 按根目录 `plan_template.yaml` 提交公开计划。`save_plan_draft` 自动生成内部计划和策略，下文说明的是这两份内部输入及底层工具调用。独立版通过 `run_calculation` 执行完整五步。

五个计算工具使用下表的名称，调用参数仍为 `run_id`；规划 YAML 统一交给 `pqcd_prepare`，不增加 `X-diagram(plan_yaml=...)` 之类的入口。
规划仍有 task、interaction、kinematics、calculation、output 五个顶层 mapping。
interaction.kind 只取 hamiltonian/operator；names 列库名称；bindings 可选 q、l。
哈密顿量目录已绑定的 flavor 不允许被计划覆盖。直接 operator 引用未绑定 q 时须给 bindings.q。
未知名称、重复名称、未知字段和尚不支持的算符语法明确失败，禁止自由补造顶点。

## 准备

`pqcd_prepare(plan_yaml: str, strategy_yaml: str, engine="native", analytic_only=false, algebra_backend="general")`。
独立智能体在新计算前询问尚未明确的引擎 C++/SymPy 和 Dirac 模式 general/helicity；本次请求或当前会话已确认的选项不重复询问，历史选择和子智能体固定设置不构成本程序默认。两项均显式传入准备工具；继续已有运行沿用其保存设置。API 默认值只供兼容，不代替选择。helicity 是显式四维 Dirac 矩阵运算，不自动设置物理外态螺旋度或自旋求和。
四种组合都可选择，物理支持范围仍受 capabilities 限制。`execution.json`、`pqcd_status` 保存并返回 `engine` 和 `algebra_backend`；后续五个工具沿用运行设置，第二工具把模式写入振幅产物，第三、四工具据此选择代数实现。旧记录缺少模式时按先前实际的 general 处理。修改选择需新建运行；不新增 YAML 字段或五个计算工具的参数。默认值仅用于旧调用兼容性。
只画图 output.items=[diagrams]、策略两项 null；不自动加 numerical_result。
哈密顿量路径从 TXT 查库，解析四夸克双线性、颜色与 flavor 求和；生成 selected.interaction.json 快照及文件哈希。
同一运行各步骤必须使用快照，不能因库被更新而换算符。支持库中 V±A 四夸克、O7gamma/O8g 及其厄米共轭；偶极从场强定义导出单玻色子及非阿贝尔接触顶点。轻子与其他一般导数算符尚未适配时明确报错。
只画图无需数值参数、四动量分量或 LCDA 数值模型。外态真实组成由 constituent 显式声明；库名称不是物理电荷的替代。

返回原有 status/run_id/required_stages/artifacts/stages，并含 capabilities、next_stage。
原 vector_current/tensor_current 的单介子计算流程也采用统一矩阵元规划。

独立数学／代数运算使用 `pqcd_algebra`，无需 YAML 或上游图文件，详见 [独立代数接口](algebra-interface.md)。原五个工具和依赖关系继续保留。

## 五个计算工具

所有签名均为 `tool(run_id: str)`，不接受新物理参数。

每个工具只负责自己的计算，不验收、重算或审计其他阶段的物理结果。数据依赖不等于交叉验证：只保留读取输入所需的格式、图号、引擎、哈希和能力检查。第三工具不再有 amplitude_gate，不检查上游 routing_residuals，也不额外 assemble 上游张量来验收端点；实际收缩遇到不能处理的数据仍明确报错。第四工具直接读取已化简的表达式和分母，配置阶段也不构造 Dirac 投影矩阵、不计算 Wick 符号、不要求独立迹采样；不调用第二步振幅程序或比较其重算结果。第三步的 LCDA 分项重构、第四步的物理基投影残差及第五步的表达式到 C++ 转换检查分别属于各自阶段。数值参数是否齐全由实际消费它们的数值工具处理，不在振幅构造时预先检查后续工具。

| 工具 | 读取 | 必须交付 |
|---|---|---|
| X-diagram | input.yaml、冻结相互作用快照 | exec/feynman.cxz、feynman.inputs.json、topologies.json、feynman.pdf（统一可视化输出） |
| X-amplitude | 原 plan.yaml、CXZ 及图清单、LCDA/相互作用库 | amplitudes.note.tex：符号 LCDA 的逐图原始公式；amplitudes.py：已代入具体 LCDA 结构的振幅 |
| X-simplify | 原 plan.yaml、amplitudes.py（execution.json 仅管理运行与校验） | amplitudes.simplified.py：逐图振幅、分母、LCDA 分项与检查；amplitudes.simplified.note.tex：本阶段计算结果的可编辑文稿 |
| X-resummation | 原 plan.yaml、化简 Python、strategy.yaml 及已有 CXZ/图号清单；内部当前 Fourier 适配读取 CXZ 伴随数据 | sudakov.py：可直接导入的物理基系数、Fourier/Sudakov 卷积及记录；sudakov.note.tex：本阶段实际完成内容 |
| X-numerical | sudakov.py、numeric_parameters；按原 plan.yaml 的 output.items 选择生成或积分 | numerical_program：只交付标准 C++/GSL 程序目录；numerical_result：另交付 numeric.json，包含实际积分值与统计误差 |

第五工具仍由 `X-numerical(run_id)` 调用，任务目标使用原 `output.items`：`numerical_program` 只调用程序生成器，不调用编译器、固定点程序或 VEGAS，也不生成 `numeric.json`；`numerical_result` 才生成、编译、检查转换并执行积分。两项同时请求时执行积分。`numerical_program` 不触发默认追加 `numerical_result`，并可与 `analytic_only=true` 同用；两种目标都需要完成前四个工具的依赖。生成目录沿用 `01数据库/02符号公式/03转换工具/04数值程序`，包含 `stage_four.py`、转换器、C++ 源文件和编译运行说明。只生成时返回 `operation=generate`、`compiled=false`、`integration_performed=false`，产物仅登记 `numerical_program`；积分成功时返回 `operation=integrate` 和实际数值结果。`execution.json` 保留状态记录，不以空数值或零值冒充尚未运行的积分。能力限制在生成模式同样适用，不支持的卷积不能生成伪实现。

第四步的计算文件只生成 `sudakov.py`，不生成配套 `sudakov.json`。文件只依赖 SymPy，C++／SymPy 计算引擎的结果都导出为同一种可直接操作的符号对象，不在导入时计算积分。直接导出 `CONVOLUTIONS[图号][系数名]`、`LCDA_COMPONENTS`、`TOTALS`、`FOURIER_KERNELS`、`HARD_SCALES`、`EVOLUTION_FACTORS` 和 `INTEGRATION_LIMITS`。`GRAPH_RECORDS` 保存逐图的完整系数、归一化及来源，`CALCULATION` 保存约定、状态和能力信息，`NUMERICAL` 保存数值设置。无 PAYLOAD／OBJECTS 封装，数学字段不再是 JSON 文本公式。第五工具读取已登记的 Python，直接使用符号对象转换 C++；数值程序目录的公式快照也保存为 `stage_four.py`，重新生成入口读取该文件。`execution.json` 继续管理状态、引擎及文件校验，TeX 不作为计算输入。

物理基投影固定在第四工具执行：第三工具交付化简后的完整振幅及开放链矩阵系数，第四工具读取原 `strategy.yaml` 的基底、系数映射和提取方法，按适用条件提取形状因子或物理标量系数并回代检查。投影策略不作为第三工具的新输入，也不需要第二工具为第三步额外保存投影定义。第二步的 LCDA 外态投影属于振幅构造，与这里的物理基投影区分。现有 vector Gram 投影与单反对称张量基底收缩在第四工具已实现；通用重子开放链和四夸克标量可通过显式 matrix/scalar 基底与 component_solve 提取系数并逐分量回代。第四工具随后统一组装 Fourier、演化和未求值卷积；第五工具按实际表达式整理普通嵌套/乘积定积分和单纯形/无穷积分域，统一生成高维 VEGAS 被积函数；数值函数和参数必须有定义。

第四工具的演化由外态价部分子、该图的 Fourier 距离/硬尺度及内部夸克线路由共同确定，不读取用户手写的固定演化函数。轻夸克/反夸克逐个添加 Sudakov；重子或反重子参与的过程一律不加 jet。标准单硬胶子介子图由 CXZ 连接识别可因子化发射/湮灭，分别加所解析的 Threshold(ξ)，非因子化发射/湮灭不加；过渡流沿用相应内部夸克端点规则。ξ 从内部夸克分支及 LCDA 纵向分数确定，横动量只选择 Fourier 距离。不重新编译图、求解上游路由或构造振幅。`evolution_details` 记录 `alpha_s_power`、逐部分子的 Q/b/s、RG 权重与来源、jet 拓扑/参数/端点/原因及 applied；TeX 从同一记录展示。仅投影路径的逐图 jet_function 标注 applied=false，保留动量空间系数，未知图记录 unsupported。执行卷积时缺少 jet 处方、横向距离或 RG 约定明确报错。共享组装器不代替尚未实现的通用多末态/重子 Fourier 变换与数值执行器。详见 [演化组装](evolution-policy.md)。

四夸克树图现支持第二步：CXZ 与拓扑注释、冻结哈密顿量快照必须逐项一致并通过哈希验证。按图连接创建通用规则张量和外态投影，求解内部动量，计算 Wick 符号和颜色因子，不重新枚举图。
第二个工具内部固定分两步，仍只调用一次 `X-amplitude(run_id)`：先保留符号 LCDA 矩阵构造原始振幅，再在相同端点代入库中所选 twist 的具体结构。代入前后校验图号、硬因子、系数和指标连接完全相同；不求 Dirac 迹、不代入数值 DA 模型。
`amplitudes.note.tex` 只从符号阶段生成，给出约定、符号投影及归一化、逐图展开的硬矩阵链、传播子和颜色结构，并引用上游图集；不展示具体 twist 的 LCDA Dirac 结构。工具不调用 TeX 编译器，不输出 note PDF。短符号须定义与原图标签的对应；内部动量逐图定义，单个迹不按固定矩阵数拆行。逐图同时写出被积表达式与未求值卷积振幅 A_g=∫[dΠ] I_g。三夸克重子采用下述端口与配对投影；偶极、光子及胶子自相互作用也保留完整硬张量。
若用户任务到第二步结束，当前 AI 必须对照原 YAML、图清单及费曼图 PDF，检阅并修改 TeX 的命名、方向、符号、共轭/相位/归一化约定、矩阵顺序和排版，再将最终修订版编译成 PDF、检查版面并交付 PDF，同时保留 TeX；仅交付 TeX 不算完成，具体要求见 SKILL.md。工具成功生成不表示 AI 已完成审稿或 PDF 交付。编译属于 AI 的交付工作，不新增计算工具或 YAML 接口。`note.note_tex` 仅记录 path 与 editable=true，不冻结文稿哈希；文稿改动不得更改 Python 中的物理计算数据。
第二步的计算产物只有 amplitudes.py，另照常生成供阅读的 amplitudes.note.tex。Python 直接导出 AMPLITUDES、SYMBOLIC_AMPLITUDES、LCDA_EXPANSIONS、INTEGRATION_MEASURE、CONVOLUTIONS 和 KINEMATICS，不再写 PAYLOAD／OBJECTS。第三步仅接收原 plan.yaml 和 amplitudes.py，验证 YAML 内容与 Python 中记录的规划一致，直接对已有张量求迹及整理；不读取 TeX、CXZ、图清单、LCDA 文件或哈密顿量快照，不重构第二步。execution.json 保留状态、引擎和 artifact_hashes。第三步的 amplitudes.simplified.py 直接导出 AMPLITUDES 和 DENOMINATORS，GRAPH_RECORDS 保存表达式展示、矩阵链、归一化等推导记录，文件中同样没有 PAYLOAD／OBJECTS；第四步加载器直接读取这些对象，并保留旧格式兼容。新运行不生成 amplitudes.json 或 amplitudes.simplified.json；旧结果可供读取；旧专用图输入不再进入生产计算，须按原物理定义重新准备统一端点运行。TeX 保持可编辑，不参与计算文件摘要。

Python 的 `AMPLITUDES` 按图号保存已代入具体 LCDA 矩阵但未求迹的完整张量，保留传播子、归一化和弱系数；`SYMBOLIC_AMPLITUDES` 与 `LCDA_EXPANSIONS` 保留符号矩阵阶段和展开结构，供逐图追溯。`KINEMATICS` 保存第二步已解析出的符号、函数和四动量表达式，避免第三步重读库；它是计算结果的一部分，不是新增的外部 process_definitions 输入。`contract(graph_id, values)` 可执行完整分量收缩，用于固定点检查。单介子 vector/tensor 路径也遵守这两个内部步骤，其求迹移至第三个工具，之后继续输出原有矩阵表达式以衔接后续流程。

### 第二工具的外态积分测度

内置 `tools/convolution_measure.py` 从原计划与现有 current 内部运动学建立 `external_lcda_measure`；不新增 YAML 字段或工具入口。每个双部分子介子只积分一个 x∈[0,1] 和一个二维横动量 κ∈R²。初态重介子的 x 属于轻旁观者；其他态属于首个已声明部分子。另一条线由 P−k 确定，不再积分 1−x 或其横动量；不把整体动量守恒 δ 或衰变相空间加入测度。LCDA 的矩阵/标量函数参数显式绑定到所属态。

遵守已有后续 Fourier 约定 Φ(b)=∫d²κ exp(−iκ·b)Φ(κ)，逆变换含 d²b/(2π)²。因此动量空间测度为 ∏dx d²κ，density=1、two_pi_power=0；归一化前因子仍在被积式中各计一次。若用 ∏dx d²κ/(2π)²，则每个外态矩阵须同时改为 Φ̃=(2π)²Φ；机器记录和 note 均给出该等价换算，禁止只改测度。纵向 Fourier/Jacobian 已包含在约化 LCDA 定义，故积分为 dx，不额外乘 dk⁺/(2π)。这是本工具声明并与现有后端兼容的约定，不声称 CQ 中的 Dirac 结构本身已经定义了横动量模型。

计划未给部分子分量时，明确采用约化光前投影：取 η²=0，p=P−P²η/(2P·η)，独立线 k=xp+κ_x e_x+κ_y e_y，另一线 P−k。此投影把独立线的小光锥分量积分进 LCDA，并在硬核取 k·p=0；不是夸克在壳条件，也不追加硬核分子/分母质量近似。η 和横向正交基保留符号，数值绑定需提供相容四矢量及 DA 模型。计划已有标准光锥分量时逐项保留；current 适配器使用自己原有的 x1,x2,k1T,k2T 分量。

Python 导出 `INTEGRATION_MEASURE`、`CONVOLUTIONS`（逐图未求值 Integral，引用图的被积式）和 `convolution_point(point, values)`（把积分点绑定成计算用 Cartesian 四矢量并校验范围/正交性/守恒）。`contract` 仍求固定点被积式，不执行积分。第四步继续负责 Fourier/Sudakov 组装，第五步负责实际积分；声明外态卷积不代表数值参数、非微扰模型和特殊函数实现已经齐备；各工具消费实际产物时准确报告缺项。
五工具 capabilities 表示可按依赖调用，不按多末态等类别提前禁用。第四工具处理协变基底或保留分量并组装卷积，通用角分波投影列为未完成事项；第五工具根据实际表达式和数值定义编译。不能把解析卷积称为完成五步数值计算。

工具校验输入哈希、步骤顺序、运行锁及已完成状态。依赖完整的已成功结果才能进入下一步；不接受 AI 重新绘图或重枚举代替已有 CXZ。
`pqcd_status(run_id)` 是只读状态与结果查询，返回能力缺口和下一步；日志保存错误细节。

## 系数和数值

数值参数只通过原 YAML 的 `output.numeric_parameters` 和上游计算产物传递，不增加接口。现有 run_id 规划流程将该 YAML 的设置作为本次调用参数，因此该流程的优先级为 YAML 显式值 > 上游已绑定值 > 所选演化 profile 默认值 > 通用默认值；默认值只能补缺。第四步先解析实际演化参数并同时写入 Python/TeX；第五步读取后沿用，不以默认 profile 覆盖。LCDA 绑定按函数保留生成的库引用、分布和坐标，`overrides` 按参数覆盖；符号值整体替换，复数记录不与旧值拼接。按键是否存在判断显式输入，`null`、`0`、`false` 不自动退回默认；不合法的值报错。未指定积分设置时由第五步补默认值，未指定 bmax 时按实际 Lambda 计算支持域上限。

图实例保存 operator_name/hamiltonian_name、flavor_bindings 及 factor/ckm/wilson/算符权重。
企鹅负号、GF、3/2 e_f 各仅计一次；解析振幅保留符号。
Wilson TXT 保留原历史表，不作为运行默认值。四夸克 C1—C10 已接入独立的 `numeric_evaluate/wilson/` 程序：X-resummation 将已有 Ci 替换为 WilsonC(i,t_g)，X-numerical 按每个积分点的尺度调用原 B2pik 的五味/四味分段演化。不得称为所有弱算符或 NLO/QED 演化均已实现。

## 已实现的拓扑范围

显式夸克/反夸克外态、末态基本光子、一个局域四夸克或库中偶极算符；匹配 qqg、qqgamma、三胶子及四胶子树图。
按各算符/求和味分别枚举，不预设发射/湮灭图表；交换同种强顶点去重。
保留投影前候选图，不计算颜色零、Wick 相位、对称因子或传播子路由。
不设置 gs_power<=4 的阶数上限。当前枚举的是 loops=0 树图；匹配递归预算<=2,000,000 属于资源保护，耗尽时明确报告图集未完成，不交付不完整图集冒充完整结果。

完整哈密顿量按算符与企鹅求和味分别保留实例，不能把不同 Wilson 系数的相同连接合并丢弃。所有图汇总到一份 feynman.pdf；超过8张自动分页，每页最多8张，不输出 PNG/SVG 或图片页清单。

### 第一工具的连接规则

哈密顿量绘图路径只读取 LCDA 外态与哈密顿量算符。基本 QCD 连接签名内置在 `topology_vertices.py`，不含传播子或顶点的振幅公式；该路径不读取 `feynman_rules.json`。枚举器按总 gs 阶数组合 qqg、三胶子及四胶子顶点；基本光子引入对应最低阶 qqgamma 顶点。相同强顶点及玻色子腿置换去重；诊断用 labeled_contractions 不再作为振幅倍数。vector/tensor 的准备和振幅工具统一调用内置 `runtime/tools/feynman_rules.py`；原 JSON 和专用 JSON 哈希锁已移除。

### 第二工具内部构建

准备阶段仅生成图连接配置，不生成或保存 `process_definitions`，也不接受 binder 生成另一套执行配置。新运行第一步不生成 `.physics.json` 等振幅配置副本。
第二步读取原 `plan.yaml`、CXZ 和库，由 `tools/amplitude_context.py` 在内存建立符号、动量、投影和归一化；不重新枚举图，不依赖 `input.yaml` 或旧 physics 配套文件。图清单绑定原计划的哈希。
`ProcessDefinitions` 保留为内部计算类；其内部字典不是外部输入契约。后续卷积工具只建立所需的标量、运动学、物理基投影与卷积配置，另读已有 strategy.yaml；从图清单只取图号、拓扑与流的注释，不编译端点或重解内部动量，也不构造 Dirac LCDA 矩阵或检查上游振幅。
当前支持局域 V±A 四夸克、O7gamma/O8g（含共轭）与双部分子介子、三夸克重子/反重子 CQ 投影，以及基本光子的原始张量振幅和第三步收缩。第四工具支持上述协变系数提取；不按多末态/四夸克类别禁用卷积或第五工具；每个阶段检查实际表达式和积分结构。

### 第三工具的通用张量收缩

计算输入仍为原 `plan.yaml` 与 `amplitudes.py`，`execution.json` 只管理引擎、状态及校验。通用路径不读图文件或库快照，直接执行已保存的规则表达式。Lorentz/颜色指标、四夸克的两个手征流、偶极、三/四胶子张量按端点收缩；四胶子的颜色与 Lorentz 加项一起展开。归一化、弱插入相位、Wick 符号和传播子分母各计一次。

重子逐项使用配对 M/E，并在其乘积内求共享横向指标。完整矩阵路径按连接方向自动转置。外旋量不求自旋和：`AMPLITUDES` 保留其独立分量符号（命名为 CQ 旋量名加 `__0` 至 `__3`）；单条开放链还由 `OPEN_SPINOR_COEFFICIENTS[graph_id][chain_id]` 导出实际 4×4 矩阵系数，`GRAPH_RECORDS[graph_id].open_spinor_chains` 给出左右端点。CQ plus/minus 旋量保留原标签，未在此阶段合并为同一个在壳旋量。多条开放链保留各自外旋量，直接形成它们的乘积。

general 先做 Clifford 运算再精确转换为矩阵分量以便导出；helicity 直接做显式矩阵运算。符号、相位和分母运算始终使用所选 C++／SymPy 引擎。原计划给出的部分子分量及图中守恒关系用于确定四动量；其余四矢量保存为独立形式分量，约定和名称记录在 GRAPH_RECORDS。内置 CQ 横向矩阵使用 Cartesian x/y 两个方向（包括两个有序的双横向指标），n_plus/minus 为标准光锥单位矢量。这些坐标及符号约定不增加在壳条件；初态轻夸克硬核光锥调整按下文单独记录，LCDA 绑定保持原样。扩展过程的显式物理基投影由第四工具按下节执行；第三工具的 TeX note 只展示其已完成的收缩和化简。

第三工具另从本次 `result_payload` 和实际表达式对象生成 `amplitudes.simplified.note.tex`，不打开上游 TeX、图文件或库。第四工具从本次组装结果生成 `sudakov.note.tex`，包括实际投影基和系数、重构残差、已施加的分子/分母操作、测度、积分域、Fourier 核与演化因子。amplitude 模式不伪造形状因子投影。第三步文稿按第三步职责组织。第四步结果和 TeX 使用 RDLambda 第二步 note 的组织结构：完整逐项组合式、演化与非微扰输入、逐图权重/核/尺度、逐 LCDA 系数和零项、总和及积分域。只使用本次结果和上游记录，不为文稿重算上游物理。

第三步逐图记录并展示实际使用的颜色、相位和归一化。通用收缩路径的 `GRAPH_RECORDS[g].normalization` 保存有序费米子收缩符号、图前因子、各外态的 CQ 前因子/外部标量/颜色恢复系数及乘积、各顶点或传播子的共同标量因子、按 `task.matrix_element` 声明计入的插入相位和弱系数，以及本次实际收缩得到的逐分支颜色系数。零颜色分支也保留；四胶子等加项的颜色与 Lorentz 结构配对记录，不能脱离其张量把颜色数值单独相加。sigma、偶极等张量内部的因子仍按原定义保留，不冒充共同标量。所有单介子流也使用相同端点张量收缩明细。TeX 只读取这些记录，不再收缩颜色、不重新计算上游 Wick 符号；所有因子已包含在振幅及 LCDA 系数中，下游直接使用，不重复相乘或复核。

第四工具的文稿明确写明横动量约定：分子采用共线形式，令 `k_iT=0`；传播子分母保留完整横动量依赖，包括不同横动量之间的交叉项。分子和分母实际执行的替换分开列出，质量及其他近似按 YAML 的实际操作说明。该说明对应第四步 Fourier 处理前的硬核，不提前写入第三步结果。

两步均只生成 TeX；任务停在第三或第四步时，AI 必须审阅、美化并编译该步最终修订版，检查 PDF 后交付 PDF 和 TeX。继续后续计算时不强制编译中间文稿。`artifacts.note_tex` 是当前步骤的路径，`amplitudes_note_tex`/`simplified_note_tex`/`sudakov_note_tex` 保留各步独立路径。TeX 不冻结哈希，下游计算不读取 TeX；更改文稿不会改变计算数据，也不阻止后续步骤。细则见 SKILL.md「第三、第四工具的文稿交付」。

### 第四工具的物理基系数与回代

物理基提取完成后，第四工具用同一条件下的输入和基底计算 `Delta = target - sum(c_i * B_i)`，逐分量精确检查；不重新构造、收缩或验收上游振幅。原 vector/tensor 路径保留原投影算法，另记录比较对象、重构表达式、残差、分量形状及本步实际操作。通用路径先解基底的独立分量方程，再回代检查全部分量；不使用数值拟合。基底相关/退化时报错，非零或无法判零的残差不算通过；提取所需的非零消元枢轴列入条件，不把一般运动学结果用于退化点。

沿用原 strategy.yaml 的两个顶层字段与 `X-resummation(run_id)`，不新增工具入口。通用路径的 `current` 使用 `matrix`（4×4 开放链系数）或 `scalar`，`method` 使用 `component_solve`；其余原有的矩阵元定义、约定、basis、coefficients、observables、steps、checks 仍必填。`interaction` 对应实际算符名；单一定义也可对应 plan 中选定的哈密顿量名。每个独立开放链和各 LCDA 组合分别提取，保留 CQ 旋量标签，不擅自合并 plus/minus 端点；未导出可投影开放矩阵的多链振幅明确报不支持。

基底算术支持 `Identity()`、`Gamma5()`、`Gamma(mu)`、`Sigma(mu,nu)`、`Slash(p)`、`Vec(t,x,y,z)`、`SpinSum(p,m)=Slash(p)+m*Identity()`、`Dipole(eps,q)=i*sigma^{mu nu}*eps_mu*q_nu`、`SP`、`Wedge` 及原有算术。`eps` 是调用者显式给出的复共轭极化矢量，不自动共轭。矢量可引用原计划和已存运动学；未定义名字保留标量符号，不自动推断外态在壳或物理极化条件。

extraction_method 的可选 `substitutions` 是对比较两边一致施加的标量条件；`numerator_substitutions` 只作用于乘回已存分母后的分子，分母保留原横动量。可选 `left_projector`/`right_projector` 指定开放矩阵比较时两侧相乘的显式 4×4 矩阵，例如声明运动学下的 `SpinSum(Pf,mf)` 与 `SpinSum(Pi,mi)`。这时求解与回代比较的都是 `L*K*R`，记录范围为 declared_spinor_sandwich，不冒称原始 K 的矩阵恒等式或另作物理自旋求和。仅文字中的“在壳”不会自动成为可执行条件，具体分量及质量关系须显式给出。

第四工具统一以原 plan.yaml、strategy.yaml、CXZ 和 amplitudes.simplified.py 为输入。所有支持的外态执行同一个精确分量投影 → Fourier → 外态演化 → 逐 LCDA 卷积组装流程；坐标适配仅绑定上游约定，不构成另一条计算工作流。成功输出 status=assembled、representation=impact_space_amplitude_convolutions、convolution_assembled=true。amplitudes 内有 projections、lcda_projections、每行 hard_numerators/wavefunction_product/convolutions、common_prefactor/complete_weight、kernel、hard_scale、integration_limits、evolution_details、components；totals 存相干总和。二次型 Fourier 自动处理秩亏 delta 和 Jacobian，给出 Bessel/Feynman 参数核；其他形式保留明确定义的 Fourier 积分，closed_transverse_transform=false。numeric_ready=null 表示由第五工具判断实际数值编译，不按 Fourier 方法作上游准入判断。第五工具对普通嵌套定积分及积分乘积进行作用域重命名，将相依上下限映射到单位超立方体，保留 Jacobian；普通数学无穷区间使用坐标变换；pQCD 数值横向距离统一限制在 `0<b_state<1/Lambda_QCD`，上限随实际 Lambda 联动并保留端点余量。直角坐标按已保存的距离形成圆盘或相关支持域，域外点在求值 Sudakov/RG 前排除；不能用无穷 Cartesian 方形域替代物理径向域。配置较小 bmax 时明确记录。投影失败仍保存残差、停止本阶段。工具自身生成可编辑 TeX，停在第四步由 AI 审阅编译 PDF。

### 第五工具的 Bessel 数值函数

第五工具的 Bessel 数值转换支持实阶数（含负阶）与复宗量的 I/K/J/Y、Hankel H1/H2。正实轴使用 GSL，其余复宗量使用随程序导出的 `amos.hpp`（SciPy v1.15.3 的 AMOS C++ 实现，原许可证一并交付）。主支约定与原表达式一致；显式 epsilon/i0=0 保留上下支的有符号零，分数幂与 Bessel 解析改写的幂前因子保持复数求值。头文件与许可证记入模板和生成程序指纹；编译仍只需要 C++17 与 GSL。溢出、奇点及精度/收敛错误停止数值计算，不用绝对值或实部替代。不要求宗量匹配单个径向距离：多个径向变量、夹角、Cartesian 差距离、Max/Abs 及常量宗量直接按上游原式求值。虚度和单径向距离的拆分仅作可选整理，必须精确且保持符号/支路；无法拆分时直接生成完整表达式。原积分测度、坐标域和 Jacobian 保持不变，不新增角积分或 Fourier 变换。

### 第三工具的逐 LCDA 组合系数

收缩前的初态轻夸克硬核光锥调整记录在 `GRAPH_RECORDS[g]['spectator_projection']`：`scope='hard_kernel_only'`，含 `applied`、逐端点 `decisions`、原分量及 `component_overrides`。按直接连接顶点的两夸克腿方向判定，交换保留的 plus/minus 分量并按总动量更新唯一重夸克。原 YAML、第二步张量和全部 LCDA/辅助方向/函数绑定不改。第四工具直接消费调整后的振幅和分母，记录原样传递到 `sudakov.py`/TeX；物理基及 LCDA 演化继续使用原定义，不重新实施硬核调整。见[交换图与动量约定](exchange-momenta.md)。

同一 `amplitudes.simplified.py` 直接增加以下导出，输入及工具签名保持原样：

```python
LCDA_COMPONENTS[graph_id][component_id] = {
    "distribution_product": ...,       # 该组合的 DA 乘积
    "coefficient": ...,                # 剥离 DA 的逐图被积系数；可为矩阵或开放旋量链
    "open_spinor_coefficients": {...}, # 各开放链的实际矩阵系数
}
```

逐图满足 `AMPLITUDES[g] = sum(row['distribution_product'] * row['coefficient'])`，单条开放链矩阵也满足相同重构关系。归一化、Wilson/CKM、相位和传播子分母已包含在系数中，不能再次相乘；外态积分保持未求值。零系数也保存为一行；zero 标记针对系数是否为零，不因 DA 模型取零而把非零硬系数标零。

`GRAPH_RECORDS[g]['lcda_decomposition']` 给出 `projector_order`、分布参数、`components` 的逐态来源标签、twist、CQ 表达式、共享横向指标阶数和旋量标签，以及 `reconstruction_checked`/`reconstruction_residual`。单介子矢量/张量流的系数保留原 Lorentz 形状；重子系数保留外旋量，不在第三步投影为 H_V/H_A。

`tools/lcda_components.py` 在收缩前统计各外态的原始 CQ 结构，并列出其笛卡尔积组合清单。先剥离每项声明的标量 DA，再逐组合调用同一通用收缩器，直接保存 `distribution_product`、`coefficient` 和开放链矩阵；不先合并全部 LCDA、不添加源标记后再用零/一替换拆分。M/E 同项配对与共享横向求和在组合内部保持；相同 DA、相同 twist、DA 模型取零、系数为零或相互抵消均不合并来源行。公共硬矩阵、颜色与分母可缓存复用，但外态 LCDA 及硬核方向的上下文保持独立。

X-simplify 的母程序 `reduce_artifact` 先遍历本次全部图，由 `tools/hard_tensor_reuse.py` 统计独立的有序硬张量，再对每个独立张量的原 CQ 组合调用底层 `_reduce_network` 一次。底层收缩子程序及单图 `reduce_network` 的算法不变。签名保留手征、有序旋量/洛伦兹连接、实际传播子动量和质量、完整 LCDA 配对结构、硬核与 LCDA 两套绑定及引擎模式；只归一哑指标名称，并分离可独立相乘的颜色、Wick 符号和弱作用标量。按实际结构判等，不按 O1—O10 的名称强行分两组，不额外使用 Fierz 或端点反射关系。相同连接的 LL/LR 通常分别复用；不同连接、手征、动量或外态投影分别计算。

颜色/洛伦兹含加项时，先分为原规则的对应分支，各分支单独收缩颜色并调用或复用对应硬张量；不得先把颜色求和后乘同一硬核。零颜色分支保留记录。每图各自乘回弱系数、味道权重、Wick 符号及颜色，各计入一次，保留原图号、LCDA 来源行、内部动量和归一化记录。`GRAPH_RECORDS[graph_id].hard_tensor_reuse.branches` 保存代表图、独立张量标识、是否复用及实际标量权重；文件顶层 `HARD_TENSOR_REUSE` 保存图数、独立张量数、独立 CQ 收缩次数和复用数。Python 和 TeX 均记录本次统计，下游继续读取逐图振幅与开放链矩阵，不重新判等或重新收缩。

### 第三工具的共享输出与分批读写

新的标准调用输出单个 `amplitudes.simplified.py`（`pqcd.simplified_amplitudes.python.v3`）及单个 TeX；原 `X-simplify(run_id)`、`X-resummation(run_id)` 和 YAML 输入不变，不增加配套数据文件。公共硬张量按独立签名保存一次，`HARD_TENSORS[kernel_id]` 保存逐 CQ 组合的无本图标量权重结果及开放链矩阵；`GRAPH_REFERENCES[graph_id]` 保存各颜色/洛伦兹分支引用、实际权重、原 DA 乘积和分母。`GRAPH_RECORDS` 继续保留原图号、来源、指标顺序、归一化及零项。各图按 `C_gr=sum_b W_gb H_k(g,b),r`、`I_g=sum_r DA_gr C_gr` 恢复。这里的 W 只包含外提的颜色、Wick 符号和弱标量，其余规则/LCDA 前因子已在公共张量中。

文件可直接导入，原有 `AMPLITUDES`、`DENOMINATORS`、`LCDA_COMPONENTS` 和 `OPEN_SPINOR_COEFFICIENTS` 名称保留为按图读取的映射。`load_artifact` 与 `read_payload` 先流式核对 `execution.json` 中的整文件 SHA256，再按文件内索引读取、分块编译所需公共张量；不一次解析整个表达式源码，也不重新收缩。映射用于读取，需保留并修改全部图的调用者先显式物化为 `dict(objects.items())`；正常后续工具只消费原结果。读取器仅保留最近一张图和一个公共张量，第四工具的物理计算不因此改变。已有 v2 产物仍可读取。

母程序逐图恢复本阶段结果以保存分项/零项记录，随即写出引用并释放该图及已落盘的收缩结果；后续算符从已存公共张量复用。表达式语句分块写入与语法检查，计算与渲染均不拼接全部图源码。公共数据保存在同一个 Python 文件的带索引注释区，由入口恢复为所选引擎的实际符号对象，不是另一个外部 JSON 或二进制格式。TeX 逐公共张量展示 CQ 组合公式一次，各图只列对应关系、实际权重、因子化 DA 清单、零项及自己的约定与归一化；完整组合与矩阵元素可从引用重构。单条开放链已经明确给出矩阵时，允许用明确的 L K R 指标求和展示标量，避免再次展开相同矩阵元素。TeX 流式写出并释放已完成张量的渲染缓存。

总振幅和总开放链矩阵仅由已存分项线性求和得到；不再对组合总和做全局有理式因式分解。`reconstruction_method=complete_component_inventory_and_linear_assembly` 表示清单无缺项/重复项且总和由逐项结果构造，不表示另算一遍合并张量作独立验证。`computation_method=separate_cq_combinations` 记录本算法。数学正确性在测试中通过独立分量收缩对照，不加入生产流程的上游复核。

Python 文件先逐行写出每个 `LCDA_COMPONENTS[g][r]`，共享子表达式用同一文件内的局部变量保存；`AMPLITUDES` 和 `OPEN_SPINOR_COEFFICIENTS` 在导入时由这些分项构成，无需重新收缩。`GRAPH_RECORDS[g].expression` 以及总开放链的 `coefficient` 记录 `representation=lcda_component_sum` 和对应的 `component_ids`，避免再存一份展开总式的 srepr/TeX；可计算的完整对象仍从原 Python 导出读取。TeX 继续展示求和公式、每项 DA 和实际系数。输入、工具签名和五工具衔接不变。

新生成的介子第二步产物保存逐项 `cq_terms`/`cq_twist_labels`，重子沿用原 CQ 项标签。旧介子产物若缺少逐项 twist 记录，则使用 term:N、twist=None 并保留原矩阵；需要完整 twist 来源时重跑第二步，不从函数名字推断。Python 加载器保留旧产物兼容；新产物不增加 JSON 文件。


### 第二工具的三夸克外态

`tools/baryon_projector.py` 为内部 CQ 编译器，原 YAML 和 `tool(run_id)` 接口不变。
每个重子的 YAML `partons` 列表依次绑定 CQ 的 `alpha,beta,gamma`，颜色 epsilon 也按此顺序。
例如 Lambda_b 和 Lambda_c 的反对称轻二夸克在前、重夸克在后，可写 `(u,d,b)` 与 `(u,d,c)`。
不能根据名字自动排序；改变夸克次序必须同时做 CQ 投影排列，工具会把实际绑定写入 Python 和 note。
重子需要三条同向费米子端口，反重子使用库中明确的反重子条目，不自动复用重子条目做共轭。
CQ 的 initial/final 角色须与计划相符。六个外态端口为 `s0,s1,s2,c0,c1,c2`，不再挤进介子的两端口。

内部第一步为 rank-3 的符号投影，逐项保留 `M_{s,r}`、`E_{s,r}` 和外重子旋量；
第二步仅替换原端口上的矩阵定义。每项 `r=(twist,term)` 的两部分必须相乘后求和，
同项抑制的横向指标也须先配对再收缩，禁止把两个加项列表分别相乘。CQ 分量 `[beta,alpha]`
和 `[alpha,beta]` 按原样保留；bra 为 `[bar U E]_gamma`，ket 为 `[E U]_gamma`。
所有 13 条库内重子/反重子条目均可编译；这不替代其标量数值模型和来源审查。

原始图的 `raw_trace` 对重子为 `IndexedBaryonContraction`，保存闭迹、带明确起止指标的开放硬矩阵链和
三旋量投影端口；不会把开放链冒充迹。note 逐图将符号三旋量投影的指标连接整理为显式 Dirac 迹与外旋量双线性；
计算用 Python 继续保留原有限指标收缩，不要求使用文稿表示。

每个重子只积分两个独立分数与两个横向二矢量：`0<=x1<=1,0<=x2<=1-x1`。
重初态以唯一重夸克为相依部分子；其他三夸克态以第三条声明的部分子为相依线。
相依分数 `1-x1-x2`、相依相对横动量 `-kT1-kT2` 不再独立积分。
`independents`、`parton_fraction_arguments`、`dependent_transverse_components` 和 `constraints`
在 `external_lcda_measure` 内记录。`convolution_point` 校验 simplex 及各态的四动量守恒。
标准光前投影推广为 `k_j=x_j*p+k_jT` 与 `k_dep=P-sum(k_j)`；显式 YAML 分量优先。
Fourier 约定对每个独立横向对使用原来的 `d2kT`，若改成归一化横向测度，
每个 n 部分子投影同步乘 `(2*Pi)**(2*(n-1))`，不可仍给每个重子仅乘 `(2*Pi)**2`。

颜色张量采用 `epsilon(1,2,3)=+1`，精确 SU(3) 收缩使用 epsilon 行列式与生成元 Fierz 恒等式。
每条重子 CQ 的 `matrix_element` 定义 `Q_CQ=a*epsilon_abc*W^abc`，其中 `Q_CQ`
包含原 CQ normalization 和全部 M/E 项；`W` 是声明场次序、bra/ket 和同一 Fourier 变换下的开放矩阵元。
第二工具由 `epsilon_abc*epsilon^abc=6` 自动恢复 `Phi_open=epsilon*Q_CQ/(6a)`，
派生因子保存在 `color_normalization`，来源完整保存在 `matrix_element`；共同前因子仍保留在 `normalization`。
两者在计算中各乘一次，不能另给 `color.normalization` 或任务 rho 参数。缺少定义、次序/朝向不一致时拒绝构造。
note 写明左端定义、CQ 前因子、恢复恒等式、来源和合成后的共同系数；不展开 M/E 的 twist 结构。
`nc=3`、外旋量、各 DA 和光锥基由数值固定点检查显式给值；三夸克 epsilon 不接受其他 Nc。
当前 13 条定义的来源层次及文献差异见 LCDA README：直接定义、基底匹配和味道推广分别标注，不能都称为原文直接定义。
电荷共轭矩阵内部使用 Dirac 表象 `C=i*gamma2*gamma0`，允许显式同约定覆盖。
轻重子 `*_perp_*` 辅助矩阵保持 CQ 定义，调用者须提供有 2（或 2x2）个共享横向分量的矩阵族；
不得用一个矩阵代替被省略的分量求和。分量收缩保留自旋与颜色的乘积分解，避免构造无必要的高秩外积。

示例 `examples/lambdab-lambdac-pi/plan.yaml` 使用 O1_cu、gs^4，得到 160 张候选图（144 张 qqg 加 16 张含三胶子）和 15 个独立积分变量，
用于验证第一、二工具的三夸克接线。它不是完整数值衰变振幅。辐射偶极例子见 examples/lambdab-lambda-gamma。


### note 中的重子迹与旋量双线性

`tools/note_spin_contractions.py` 仅供文稿生成调用。它不更改计算张量、矩阵定义、
`raw_trace`、Wick 符号、颜色、系数或积分测度。实际计算可以直接按现有端点收缩，
无需先转换成迹与外旋量双线性。

每张图先把符号三旋量投影拆成同项的 `M_(s,i)`、`E_(s,i)` 和外旋量，
保持 CQ 中矩阵分量的 row/column 顺序。随后沿每个二价自旋指标连接分量：
闭合分量写成一个连续的 Tr；开放分量写成外旋量夹着完整硬矩阵链。
从矩阵列端反向经过行端时使用普通转置；一串矩阵转置时顺序相反，
不做复共轭、厄米共轭，不加新的费米子负号，也不进行 Dirac 迹求值或 Fierz 变换。
交换连接可让二夸克矩阵进入开放链，程序不强制所有图套同一条公式。

每个外态的 M 与 E 使用同一个求和标签（按外态顺序为 i,j,...），
共享横向分量也在相同作用域内求和。不同投影项的 plus/minus 外旋量保留项标签；
外旋量极化不被隐式求和。没有横向指标的项不添加该分量求和。
整个迹/双线性乘积放在同一个配对求和作用域内；每个迹不按矩阵数硬拆行。
文稿可对过宽的完整矩阵因子等比缩放，不能破坏相乘关系。

验证包括 160 张 Lambda_b→Lambda_c pi 图的独立随机复矩阵分量求和对照、
六种三条夸克线连接排列、row/column 与 CQ 指标顺序、共享横向分量配对，
以及指标重命名、因子重排和错误连接拒绝。上述是指标恒等式检查，
不等同于独立物理归一化或数值衰变率验证。

### 偶极、基本光子与胶子自相互作用（2026-11-16）

沿用同一 YAML，`interaction.names: [O7gamma]`（或 O8g 及 `_hc`）和
`bindings: {q: s}` 从 TXT 读取；不手写弱顶点。基本光子仍使用原有外态结构：

```yaml
# task.description.process.finals 中声明 {id: final2, name: photon}
# kinematics.states 对应条目：
- state: final2
  momentum: q
  partons:
    - {constituent: photon, momentum: q_gamma}
```

这表示一个基本光子，不去 LCDA 库查 photon，不为它创建 x 或横动量积分。
偏振矢量的计算输入名固定为 `epsilon_final2`（按 state ID 替换）；出射自动取共轭，
不做极化求和。光子动量来自同一图的守恒路由，数值固定点须提供满足目标物理运动学的动量及偏振。

`calculation.gs_power` 是包括 O8g 内部 gs 的总幂：导数项自带 1，双胶子接触项自带 2。
QED 取满足显式光子数的最低阶，含 O7gamma 自带 e；各图 `coupling_orders` 记录 gs/e 幂。
不额外枚举内部虚光子形成的更高阶 QED 修正。

场按 exp(-ipx) 展开，顶点动量全入射，故 F_munu=-i(p_mu A_nu-p_nu A_mu)。
导数偶极为 -2i sigma^(lambda mu) p_lambda (1±gamma5)，出射光子 p=-q；
插入相位按 `task.matrix_element.insertion_factor` 计入一次；原 TXT 的 e/(8pi²)*mb 或 gs/(8pi²)*mb 属于算符内在因子，无论 coefficient_policy 取何值均保留并计入一次。
G^a_munu 还含 +gs f^abc A^b_mu A^c_nu，两次泛函微分给出 2gs f^abc sigma^(mu nu)
的接触项；不能只保留线性场强或再乘同腿置换数。
`_hc` 使用库中已定义的场方向、CKM 共轭与相反手征。

每个三胶子端口分别绑定颜色、Lorentz 指标及全入射动量，校验路由守恒。
其 f^abc 用 -2i[Tr(TaTbTc)-Tr(TbTaTc)] 及 Fierz 精确收缩，包括可能的虚数颜色因子。
四胶子规则的多个颜色与 Lorentz 项不能拆成独立乘积，计算和 note 保留完整配对张量，
此时不伪造单一 contracted_color_factor 或 color_zero 判定。

O7gamma 示例：14 张双胶子交换图加 2 张三胶子候选图，共 16 张；后两张的 SU(3) 颜色因子为零。
O8g 加一个末态光子的同外态测试在 gs^4,e 阶得到 68 张：56 张普通连接、6 张三胶子、6 张接触项。
四夸克辐射图也从各带电夸克线枚举；无闭合费米子圈的 tree 结果不包含企鹅圈图。
已检验原场强与收缩偶极的分量相等、O7 的 epsilon→q Ward 恒等式、接触项的双微分、
SU(3) 结构常数与生成元的独立分量收缩、玻色子腿置换去重以及原接口到图和振幅。


## 统一矩阵元及系数契约

详见 [物理规划与分解](matrix-element-decomposition.md)。直接扩展原 plan/strategy 模板，五个 tool(run_id) 不变。新规划不按 form_factor/amplitude 二分物理对象。

plan.task.matrix_element 保存 definition、coefficient_policy（library/unit）、insertion_factor（'1'/'-I'）和可选 kinematic_variables。第二工具实际按此控制库的 factor/CKM/Wilson 和相位，算符内部因子始终保留；双线性流按任务声明使用插入相位。准备工具对库相互作用、策略对象声明进行一致性检查；独立多插入可采用含 Gamma 等参数的同一整体定义。description.observable 不参与算法选择；matrix_element 声明缺失时不启动运行。

策略统一为 matrix_element_definitions/extraction_method；结果映射 observables。原来的形状因子专用字段不再接受。output.items 增加 coefficients，它决定需要第四步系数提取；amplitude 仅决定保留矩阵元。策略两项 null 时不分解；填写策略则必须请求 coefficients。两者均不改变插入、外态或弱系数。

decomposition_type: covariant 使用现有 Gram/tensor/component_solve。partial_wave 必须 angular_variables 和 angular_projection；helicity 必须 helicity_projection。通用角投影目前列为未完成事项；第四工具执行该运算时报告缺口并保留已有结果，准备阶段不按通道禁用工具，不能静默退回普通矩阵分量求解。各工具读取相同声明，不审计上游物理。

新产物保留 MATRIX_ELEMENT（第二/三步 Python）、matrix_element（第四/五步结果及 status）；分解 mode=decomposed，仅表示执行过分解，结果使用 observables。结果统一使用 observables，不再按形状因子和振幅使用不同结果键。第四步仍记录逐图、逐 LCDA 基底系数和完整重构残差；标量/矩阵路径也组装多末态卷积。第五步根据实际积分及定义生成数值代码，按命名 observables 作复数相干求和，默认 identity 不丢相位。

### 第四工具统一结果的归一化

每项 C[g,r,a]=∫[dx][db] W[g] PhiHat[g,r] H[g,r,a]，其中 W[g]=P[g]*h[g]*E[g]。P[g] 从已包含归一化的硬分子抽出，H 是剩余系数；不把归一化账本再乘一次。h 包含 Fourier 的 (2π) 因子，Cartesian b 测度不另含 (2π)。分子共线，分母保留横动量。约束消元后的局域 b=0 不产生 TMD 演化或无穷尺度；重子有效距离取两组距离及差的最大值。任何运行 Wilson/质量函数都保留在积分内，不虚构演化。

### Wilson 尺度与数值调用

X-amplitude 已包含 factor*ckm*wilson。X-resummation 在完成硬核近似、投影和 Fourier 硬尺度计算后，原位执行 Ci→WilsonC(i,t_g)，不额外相乘；所有 LCDA 分项、逐图卷积和总和使用同一替换。`GRAPH_RECORDS[g].wilson_coefficients` 保存映射、处方和来源，note 显示其已包含一次。显式在原 plan.output.numeric_parameters.symbols 给定的 Ci 保留固定数值；coefficient_policy=unit 不引入 Wilson。

NUMERICAL.wilson.scheme=b2pik_lo_nf5_nf4 调用 `numeric_evaluate/wilson/running.hpp`：t>4.8 GeV 使用五味 Wilsonw；t≤4.8 GeV 以原保存边界继续四味 Wilsonb。原弱尺度匹配、alpha_em=1/132、Lambda4=.25 GeV 等全部参数在 profile.json 中记录，不将旧TXT的4.4 GeV列混入。C7—C10 已含电磁因子。四夸克 C7/C8 与偶极 C7gamma/C8G 严格分开；后者及其他系数需独立定义。

第五工具的 Python 固定点检查编译同一个头文件，导出的标准 C++ 程序自带 `01数据库/普适函数/wilson/`；转换工具保存冻结副本用于重新生成，不依赖目标电脑上的 RDLambda 路径。源文件进入指纹校验。原两段有限小数公式的阈值最大绝对差约1.1e-4，保持并记录；本次没有擅自改公式强制连续。

## 通用外态绑定

新过程无需登记名称。原 YAML 的每个 kinematics.states 可写 lcda（CQ 引用）、lcda_symbols（库符号到本任务标识的映射）。kinematics.vectors 是辅助四矢量列表：每项有 id，并提供 components 或 expression；坐标默认继承 kinematics.coordinates，也可逐项声明。expression 可为已有矢量的线性组合，依赖按顺序自动解析，循环定义报错。未给定分量的矢量保留形式分量。

无法从部分子分量唯一辨认积分变量时，在该态的 convolution.independents 声明 n-1 项，每项包含 independent_parton、fraction、transverse_components。independent_parton 必须引用同态 `partons[].momentum` 的精确值，例如 k1、k2_prime；不是 anti_u、quark 或其它味道/场槽。fraction 与两个 transverse_components 填实际独立标量变量名。初末态规则相同，重复味道也靠不同动量ID区分。剩余部分子是相依动量；所有独立分数形成 simplex。它只给出外态运动学，不是额外的 process_definitions。显式声明和自动推断的完整示例见 planner-tool-interface.md 的“卷积独立变量的明确标识”。

CQ 可在 definitions 中给矩阵别名的可执行定义。EpsilonGamma(a,b,c) 表示 epsilon^{mu nu rho sigma} gamma_mu a_nu b_rho c_sigma，采用 epsilon^{0123}=+1 与 (+---) 度规。策略可用 EpsilonVec(a,b,c) 构造同约定的伪矢量。自由洛伦兹指标在第三工具保留为逐分量结果，GRAPH_RECORDS.free_indices/free_shape 记录原指标顺序。

双线性流按实际外态费米子流绑定 psi/bar，流注入动量为末态总动量减初态总动量；不能对这类矩阵元强加零动量转移。味道无法唯一推断（例如味对角流）时，使用 interaction.bindings: {q_in: s, q_out: s} 明确算符两个场，不能猜测某个外态上的主动线。
# Optional pQCD topology reduction

The original strategy YAML accepts `pqcd_reduction: {enabled: true/false, exchange_topologies: true/false}` independently of its decomposition fields. The latter defaults to false: enabled alone retains identical-PP reuse; both true select general LO single-gluon PP standard exchange with physical-projector, mass/model and destination weak/flavor rebinding. The additional `pqcd_reduction(run_id)` reads the actual CXZ active endpoint rules and frozen particle/operator annotations after X-diagram, without advancing stages. X-amplitude invokes the same helper, saves the selected hard tensor and role-bound physical LCDAs, and retains all graph IDs/weights. If only one physical ordering exists, its full saved endpoint/tensor permutation supplies the coordinate representative without adding a Wick graph. Stage three consumes saved effective kinematics; stage four consumes the saved representative endpoints and DA origins to bind Fourier/evolution and the correct physical numerical model. Neither stage repeats matching or upstream contraction. See [scope and conventions](pqcd-reduction.md). The report is `exec/pqcd.reduction.json`; amplitude outputs remain Python and editable TeX.


### LCDA 参考光锥方向

`reference_vectors: {kind: lightlike_dual_pair, along: n, opposite: v, normalization: 'SP(n,v)=1', source: ...}` 是库定义。已有源文献支持的单赝标与 S 波定义提供该字段；CQ 读取器、JSON schema、库生成器和端点投影元数据一起传递。`Context` 使用原 YAML 外态总四动量，沿 plus 时 n=plus、v=minus，沿 minus 时 n=minus、v=plus；n²=v²=0、n·v=1。显式 YAML 别名引用的矢量优先使用并核验，未决定的方向保留符号或条件，归入逐图 `reduction_conventions.reference_vector_bindings`。该绑定不反射分数、不修改 DA 模型，也不更改硬核投影。P 波和重子没有自动新增这一约定。

所有新过程的准备、端点图、张量构造、通用收缩和卷积统一接线；第二步不再编译 qqbar 特有对象，第四步只有对通用分母的径向数学优化。YAML 的传播子质量名采用通用 `m_b`/`m_s` 等；策略使用实际已声明的 hadron momentum。
