# CQ LCDA 标准

## 双介子分波输入（2026-11-22）

P 波与 S 波采用同样的文件职责及原 YAML lcda 标识；按所选条目绑定投影及数值模型。

| 内容 | P 波 | S 波 |
|---|---|---|
| 投影及场序 | LCDA_2M_P.cq（26 条） | LCDA_2M_S.cq（18 条） |
| DA 及参数 | NLCDA_2M_P.cq | NLCDA_2M_S.cq |
| 类时形状因子/线形 | TWO_MESON_FORM_FACTORS_P.cq | TWO_MESON_FORM_FACTORS_S.cq |
| 电荷与 CG | PAIR_CHARGE_CHANNELS_P.cq | PAIR_CHARGE_CHANNELS_S.cq |
| 定义说明 | TWO_MESON_EPJC2025.md | S_WAVE_LCDA.md |

S 波的味道混合和分数约定补充在 S_WAVE_CONVENTIONS.cq，电荷说明见 PAIR_CHARGE_CHANNELS_S.md。线形是 LCDA 的真空到双介子输入；B 到双介子的跃迁形状因子分解仍由 strategy.yaml 定义。原单介子和 P 波 CQ 未改动。


2026-11-18：42条投影与42条数值模型已补入场序、指标、分数归属和共轭定义。
完整字段与来源层次见 [场序与共轭约定](FIELD_CONVENTIONS.md)。
投影的 `field_convention`、`momentum_fractions`、`charge_conjugation`
与数值模型的 `argument_convention` 配对保存。
X-amplitude 对这整套定义的自动绑定转换尚待接入；读取定义不等于已执行转换。

LCDA 存储文件统一使用 `.cq` 扩展名，内容是 UTF-8 JSON 数组。旧的
`cpqcd.lcda.v1` 对象和 LCDA 的 `.json` 文件已退役，读取器不再接受它们。
本目录的 `LCDA.cq` 是唯一通用投影库，共36条外态、183个投影加项，每种外态选用一套来源明确的投影。
当前严格按 `LCDA 2/README.md` 的六篇类别分配更新；Λ 与其他自旋1/2轻重子采用 EPJC 的完整24项基底至 twist-6，各自 DA 独立绑定。
来源、页码、式号与符号绑定见根目录 `LCDA/README.md`。
一个 CQ 合集可以保存多种外态；读取时按当前图的 LCDA 标识选择所需记录。

从 CPQCD 目录读取：`symbolic.lcda.load("resources/factorization/lcda/LCDA.cq")`。
图集输入清单的 `lcda` 列表须显式引用此文件；路径相对于清单所在目录解析。

每个外态一条记录，字段为 `name / type / state / normalization / twist-N / source`。
同一 twist 的每个加项单独保存到数组，禁止重复键。介子项为 Python 表达式字符串；
论文未能确定数字 twist 分类的完整投影使用 `twist-unclassified` 数组，程序不推定为 twist-2。
重子项为两个自旋指标分组的对象，保留矩阵分量的指标顺序。外态颜色需要时可用
`color` 声明；整体归一化中的 Nc 不替代颜色张量。

```json
[
  {
    "name": "B",
    "type": "heavy meson",
    "state": "initial",
    "normalization": "I / sqrt(6)",
    "twist-unclassified": ["(GS(p) + m_b * Identity4) * GA(5) * phi_b"],
    "source": "10.1103/PhysRevD.76.074018"
  }
]
```

表达式使用 `GA(5)`、`GS(p)`、`SP(p, q)`、`Identity4`、`I`、`sqrt`、
`+`、`-`、`*`、`/` 和 `**`，矩阵乘法顺序按原式保留。程序通过受限 Python
语法解析器将其编译为固定代数树，再交给 pqcd_algebra_PY，不能在文件中放入 Python 脚本。
标量 DA 函数、动量和质量必须在任务中声明；不存在自动的 B/K 物理默认值。

## 配套分类数值库 NLCDA_*.cq

八个 `NLCDA_*.cq` 与 `LCDA.cq` 并排保存，共36 条外态、183 个
DA 符号，与投影库逐外态、逐符号对应。投影库保存矩阵结构，数值库保存具体波函数、
中央值、论文给出的误差、单位、尺度和来源。二者都是 UTF-8 JSON 数组，表达式为
Python 计算语法；数值记录使用自己的字段，不用投影库的 `lcda.schema.json` 验证。

| 文件 | 分类 | 外态数 |
| --- | --- | --- |
| `NLCDA_BM.cq` | B 型介子 | 2 |
| `NLCDA_PM.cq` | 轻赝标量介子 | 4 |
| `NLCDA_VM.cq` | 轻矢量介子 | 8 |
| `NLCDA_HM.cq` | Bc、D 系重介子 | 5 |
| `NLCDA_CC.cq` | 粲偶素 | 4 |
| `NLCDA_LB.cq` | 轻重子 | 4 |
| `NLCDA_BB.cq` | 底重子 | 5 |
| `NLCDA_CB.cq` | 粲重子及反粒子 | 4 |

原合并文件 `NLCDA.cq` 已移除，内容完整保存在上述八个文件中。
默认 `load()` 汇总读取这八个分类库，`select("B")` 等既有调用保持可用。
也可显式读取单个文件，例如 `load("resources/factorization/lcda/NLCDA_PM.cq")`。

每条记录的 `name` 与投影库一致。`parameters` 保存 `value/unit` 和可用误差；
`auxiliary` 保存命名标量表达式；`derived` 保存归一化积分规则；
`distributions` 的键严格使用投影中的 DA 符号，值包含 `expression/unit/twist`。
数值模型主来源保存在 `source`；新增 `argument_convention` 可以另记场序／参数方向的核对依据，
不把它误当成对整篇文献的完整约定匹配。投影矩阵元的式号与页码保存在投影记录。
`scale.value=null` 表示未确认原文的明确数值尺度，不能解释为 1 GeV。
`twist=null` 保留原投影未分类状态；单位 `b` 为 GeV**-1。
误差中的 `unbounded` 对应论文的无穷上误差，`null` 表示没有可用误差，不是零误差。
本库不自动做尺度演化或误差传播，也不把不同来源的误差当成独立高斯量。

主要来源仍按原六篇分配。用户后补的数值资料如下：

| 内容 | 数值模型来源 |
| --- | --- |
| Lambda，完整24个符号至 twist-6 | 数值：G. S. Bali et al. (RQCD), EPJA55(2019)116；参数和函数约定按 EPJC86(2026)103 式(28)–(31)，1 GeV |
| Lambda_b，指数 LCDA | EPJC86(2026)103 式(25)，引用 Bell et al., JHEP11(2013)191；\(\omega_0=0.7\pm0.1\) GeV，\(f_{\Lambda_b}=0.031\pm0.005\) GeV³（该文[29,30]） |
| Sigma，完整24个符号至 twist-6 | Nucl. Phys. A821 (2009) 80–105，式(34)/(52)、附录 A |
| Xi，完整24个符号至 twist-6 | PRD80.055015，式(20)/(34)、附录 A |
| Bu/Bd/Bs/Bc/D/Ds/Dstar/Dsstar 质量 | PDG，按用户提供的 `LCDA 2/heavy_meson_masses.png` 录入 |

两篇补充论文已存入 `LCDA 2/`；投影库本身继续保留原六篇的结构来源。
Lambda 采用含首阶形状参数的领先 twist 和最低共形阶高 twist 模型；其他轻重子采用 leading conformal spin 数值模型。24 个符号中的零值显式保存，
不删除投影库中的任何项。Sigma 默认质量使用用户补充的 PDG 数值，Xi 默认取 Xi0；
具体电荷态和夸克排列必须由任务绑定。用户后补的 PDG 质量图保存为
`LCDA 2/PDG_hadron_masses.png`：Lambda=1.116、Sigma=1.193、Xi=1.315、
rho=0.775、omega=0.783、Kstar=0.896、phi=1.019 GeV，已写入数值库；
Lambda_b=5.620 GeV 的来源也标为 PDG。其他运动学输入仍由任务提供。

固定读取程序在 `src/numerical/nlcda.py`，不需要 LLM 参与：

```python
from numerical.nlcda import select

k = select("K")
phi_a = k.evaluate("phi_k_a", x=0.3)
b = select("B")
phi_b = b.evaluate("phi_b", x=0.1, b=0.5)
n_b = b.parameter("n_b")  # 按 b=0 的积分条件自动计算并缓存
bc = select("Bc")
integral = bc.convolve_delta("phi_bc", lambda x: x**2)
xi = select("Xi")
v1 = xi.evaluate("v_xi_1", x1=0.2, x2=0.3, x3=0.5)
```

在 CPQCD 的已安装 Python 环境运行，或从 CPQCD 目录设 `PYTHONPATH=src`。
读取器限定算术、命名标量及 `Sqrt/Exp/Sin/Cos/Log`，不用 `eval` 执行文件代码。
归一化积分使用 SymPy 依赖的 mpmath；得到的 N 是派生量，不是缺失的拟合输入。
参数覆盖通过 `select(name, overrides={...})` 显式传入，改变参数后创建新的模型对象，
避免复用旧归一化缓存。底/粲重子的活跃指数尺度必须为正，否则拒绝计算。

尚未确认的物理输入和原文疑点明确保留：

- Lambda 已于 2026-10-26 切换到 RQCD 数值及 EPJC86(2026)103 的参数约定：
  f=0.00620、lambda1=-0.0376、lambda2=0.0883、lambda3=-0.0467 GeV²，
  phi10=0.000719、phi11=0.000294、pi10=0.000252 GeV²；误差保存在记录中。
  lambda2/lambda3 是带符号的参数，旧 sign_lambda2/sign_lambda3 覆盖接口已移除。
  V1/T1 不再为零，P1 按新来源式(29)包含 x3，不再标为 source_ambiguity。
- p 的 T8/S2/P2 仍保留原来源的重复/可疑系数和 source_ambiguity 状态。
  `allow_source_ambiguity=True` 仅表示选用保存的印刷式，不代表疑点已经解决。
- JHEP 的 Lambda_c eta3（文件键 `epsilon_3a_3`）中央值0.633 GeV，误差印刷为
  `0.0??`；中央值可用，误差保持未知。

f 的归属逐模型按文献保存：Bc 的 f、重子的 f1/f2 已位于投影库，标量模型不再乘；
轻介子、B/D 与粲偶素的 f 已包含在标量 DA 内。eta_q/s 的手征质量补自 PRD86 式(35)，
形状仍用 PRD76；重介子质量参数的来源单独标注为 PDG，保留用户提供的图片依据。
PRD109 平行模型用 A→1-A，并按原文删去 nbar_n 的二阶发散模式；JHEP 模型
不加入底重子的 Gegenbauer 范数分母。两套定义没有混用。

本次提供外置库和标量读取接口。现有 `btok_vegas.py` 保留原文对照参数，尚未接入
此通用库；智能流的通用卷积调度仍需接线。三夸克原始投影后端已接入规划四夸克图的第二工具，保留 CQ ket/bra 与指标顺序；
后三步尚未接入，不能将标量模型可读取等同于全部重子过程已可自动计算。

自动图生成和工作流的新修订保存 `feynman.lcda.cq` 或 `channel_spec.lcda.cq`。
图集的 `.inputs.json` 用 `lcda` 列表引用文件。任务物理文件中的
`_lcda_bindings` 保存标识映射、外置标量因子及审查元数据，不保存投影公式副本。
这保证 phib、整体归一化与颜色因子只计入一次。投影的 twist 必须由输入显式声明：
旧内存投影器使用逐项 `twists` 数组，新外置记录直接使用 `twist-N` 数组。
有未分类项时，编译后的内存投影以 `cq_twist_labels` 逐项保存显式分组，重新导出保持标签。

独立 LCDA 库需要声明任务绑定时，可以使用同名 `.inputs.json` 配套文件。
配套文件保存 `bindings`、
`symbols`、`functions`、`distributions` 与 `conventions`；它们属于任务声明，
CQ 记录专门保存完整投影。已有任务使用不同符号时，`bindings.<name>.symbols`
显式给出映射，如 `{"p": "p1", "m_b": "m", "phi_b": "phib"}`。
配套文件也计入振幅输入哈希。

```text
python generate_amplitudes.py feynman.cxz
python -m symbolic.reporting.process_report --spec channel_spec.json \\
  --lcda initial_state.cq final_state.cq --output-dir computed
```

重子记录由规划四夸克路径的 `tools/baryon_projector.py` 编译为三旋量投影；
旧 qqbar current 适配器继续只处理介子。新路径保留配对 M/E 和外旋量，
支持逐项 CQ 结构代入与分量检查。共享横向辅助矩阵按分量成对输入，
开放颜色由每条重子的 `matrix_element` 定义推导，缺少完整定义时拒绝构造；没有未定的 rho_state 输入。
YAML 的 partons 次序绑定 alpha,beta,gamma，不按 hadron 名称重新排序。

## 重子矩阵元与开放颜色（2026-11-16）

`matrix_element` 保存 LCDA 的左端，而 `normalization` 与各 `twist-N` 保留原有右端。
其统一含义为 `Q_CQ = a * epsilon_abc * W^abc`，`W` 是按 CQ 的
`alpha,beta,gamma` 场次序给定的开放颜色矩阵元；坐标和 bra/ket 见
`operator_latex`、`positions_latex`、`orientation`。两边使用同一 Fourier 变换。
非局域定义的规范联络线按文献省略；补此定义不等于新增联络线发射图。

SU(3) 下 `epsilon_abc*epsilon^abc=6`，所以工具使用
`W^abc = epsilon^abc * Q_CQ/(6a)`。这是颜色单态的恒等式，不是附加的 LCDA 参数。
原 CQ 前因子和推导出的 `1/(6a)` 各计一次；不额外引入自旋求和、同味阶乘或衰变常数。

| 条目 | a | 开放颜色系数 1/(6a)，Nc=3 | 来源层次 |
| --- | --- | --- | --- |
| Lambda_b | 1/(2Nc) | 1 | EPJC86(2026)103，(23),(24)，PDF p4；原 (b,u,d) 到 (u,d,b) 是偶循环排列 |
| Xi_b | 1/(2Nc) | 1 | PRD109(2024)033013，(5),(8),(9)，PDF p5；匹配所选动量基底 |
| Sigma_b、Xi_b_prime、Omega_b | 1/(6Nc) | 3 | 同上 (11)–(14)，PDF p6；以自旋 1/2 的 (12) 匹配 (14) 的括号，不是 (14) 直接写出的左端恒等式 |
| p | 1/(2 sqrt(2) Nc) | sqrt(2) | EPJC82(2022)686，(16),(17)，PDF p7；与 hep-ph/0007279 (2.9)，源码标签 defdisamp 的 `4 epsilon W=S` 匹配 |
| Lambda、Sigma、Xi | 同 p | sqrt(2) | 现库使用质子基底的味道推广；不是原文独立给出的三种矩阵元，其 DA、味道对称性和参数仍分别定义 |
| Lambda_c、Xi_c | 1 | 1/6 | JHEP12(2024)159，(2.7)，PDF p8，原文左端已经 epsilon 收缩 |
| anti_Lambda_c、anti_Xi_c | 1 | 1/6 | 同上 (2.8)，PDF p8，保留反重子场和旋量方向 |

`definition_status` 分别使用 `explicit_source_definition`、`matched_source_basis`、
`flavor_extension_of_source_basis`；`references` 给 DOI、公式和已核实的 PDF 页码。
父文献 hep-ph/0007279 的页码未核实，故只记公式及源码标签。

文献一致性记录：PRD109(2024)033013 的坐标式 (5) 与动量式 (8) 的 f1/f2
分配不同，本库继续保留原已选的动量式 (8)/(9)，不因补颜色定义而交换。
六重态 (13) 在两组独立结构间印成乘号，与 (12) 及 (14) 的加法不一致；
这里匹配 (12) 的加性自旋 1/2 定义与 (14)，取 nbar=sqrt(2)n_plus、n=sqrt(2)n_minus。
不能将此匹配宣传为消除了原文全部不一致，也不另猜 sqrt(3) 或相同粒子阶乘。

例如 Lambda_c 的原 CQ 右端是 `S/8`，恢复后是 `epsilon*S/48`；Lambda_b
仍为 `epsilon*S/(8Nc)`。工具在 note 展示两者由同一个矩阵元定义得到的关系。
这些定义不扩展后续化简、Fourier 或数值模型的支持范围。

## eta_q / eta_s 与物理 eta / eta_prime 混合

`FLAVOR_MIXING.cq` 是独立的味态组合登记（JSON 对象，schema 为
`pqcd.lcda_flavor_mixing.v1`），不属于 `LCDA.cq` 投影数组或 `NLCDA_*.cq`
数值模型数组；应通过 `tools.lcda_mixing` 读取，不交给通用投影编译器。
混合关系来自用户提供的 PRD 95, 056008 (2017) 截图式（19）、（20）：

- `eta_q = (u anti_u + d anti_d) / Sqrt(2)`，`eta_s = s anti_s`。
- `eta = Cos(phi) eta_q - Sin(phi) eta_s`。
- `eta_prime = Sin(phi) eta_q + Cos(phi) eta_s`。

`phi` 是味基底混合角。默认引用现有 `NLCDA_PM.cq` 中两条基底记录的
`theta_deg = 39.3 degree`（原库误差 ±1 degree）；该数值不是从本次截图获得，
也不是八重态/单态混合角。两条默认角度不一致时拒绝自动选择。
可通过 `flavor_components(..., angle_deg=...)` 显式覆盖；该函数只返回振幅权重，
不进行误差传播，不修改库参数。

```python
from tools.lcda_mixing import flavor_components
components = flavor_components('eta', angle_deg=39.3)
# u anti_u: cos(phi)/sqrt(2)
# d anti_d: cos(phi)/sqrt(2)
# s anti_s: -sin(phi)
```

混合系数作用于带味标签的矩阵元。先在同一物理末态动量和质量约定下组合矩阵元，
再抽取形状因子；不能将不同末态质量归一化的张量形状因子无条件直接相加。
`eta_q` 的 `1/Sqrt(2)` 只在纯味分量变成归一化味态时乘一次。若结果已定义为
归一化 `eta_q` 的矩阵元，不可再次乘。现有数值 DA 已含 `f_eta_q/f_eta_s`，
不得再乘一次衰变常数；twist-3 分别保留 `m0_eta_q/m0_eta_s`。

本次新增混合登记，不替换原有 DA 形状模型。截图式（15）–（17）包含的
`a4`、`eta3`、`omega3`、`rho` 项与现有简化模型不同，不能据此声称原模型已完整复现该页。
本登记忽略胶子 Fock 分量及 glueball 混合。

规划器读取混合登记，基底计划的 `resolved_input.json` 会保存该约定和来源哈希。
当前执行器支持物理 eta/eta_prime 的 LO 两部分子旁观者散射：从明确的初末态部分子选择唯一允许分量，完整混合系数通过 flavor_weight 乘入投影归一化一次。resolved_input.json 记录选中和排除的分量；数值模型保留基底 DA，物理质量用于张量归一化。策略不得再乘混合系数。该功能不涵盖多分量叠加、两胶子或更高阶贡献。纯 eta_q/eta_s 旧任务不自动改变归一化。

## P 波两介子分布振幅（EPJC 85 (2025) 444）

独立资料见 `TWO_MESON_EPJC2025.md`，来源 DOI：10.1140/epjc/s10052-025-14130-z。
`LCDA_2M_P.cq` 保存 ππ、Kπ、KK 的纵向/横向六条投影，`NLCDA_2M_P.cq` 保存
对应的18个标量 DA 和表1参数，需显式读取，不加入原八类数值库默认加载列表。
采用原文 `t = 1 - 2*z`；复形状因子从外部传入，实部/虚部分开求值后组合。
`n_pair` 仅保存、不内乘；原文式(48)的归一化修正和横向推广约定见配套说明。
横向 epsilon 矩阵须由任务显式绑定，当前文件不代表多体振幅计算已自动接线。

`TWO_MESON_FORM_FACTORS_P.cq` 单独登记式(37)–(42)的复形状因子、运行宽度、
GS辅助函数及已知/缺失参数。它是说明性 JSON 对象，不交给投影或数值DA加载器。

规划上下文包含两介子投影、数值 DA、类时形状因子登记及说明。
通过原 YAML 选择 `pipi_P_L/T`、`kpi_P_L/T`、`kk_P_L/T` 等复合外态，
绑定运动学、流、极化及分解基底，由通用五工具处理图、振幅和卷积。
一个复合外态使用相应双介子投影；两个独立介子各使用自己的投影。

## LCDA 参考光锥方向（2026-11-23）

单赝标投影的 `reference_vectors` 来自 `sources/sign.pdf` 第1页式(8)：n 沿介子飞行方向，v 为反向对偶，n²=v²=0、n·v=1。S 波投影沿用 `S_WAVE_LCDA.md` 明示的对子方向规则。通用端点张量绑定器按原 YAML 外态总动量自动选择 plus/minus，不要求用户重复声明已有方向；显式 `lcda_symbols` 绑定到 `kinematics.vectors` 时核验方向和对偶关系。无法确定时保留形式矢量/未定条件。分数反射和此参考方向的绑定是两件独立的操作，不给 phi_T 额外补号。

P 波和重子保持其原有资料约定，本次没有推定额外方向。数值模型与参数均未因本次方向修复而改动。字段 schema、CQ 读取器、场序元数据传递及库生成器同步支持 `reference_vectors`。新过程五工具统一使用原 YAML、库与端点图；径向 Fourier 闭式是通用分母的数学优化。
