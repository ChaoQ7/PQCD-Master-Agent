# SymPy 四维旋量与矩阵模块

## 只输入费曼图，独立生成振幅

在 CPQCD 目录执行：

```powershell
python -B -X utf8 generate_amplitudes.py resources/input/BtoK/channel_spec.json
python -B -X utf8 generate_amplitudes.py resources/input/BtoK/channel_spec.json --algebra-backend general
```

这里的文件从真实运行输入拆分而来，仅含费曼图信息。命令自动读取同目录已保存的
物理定义，独立生成并化简逐图动量空间振幅，不调用 AI 或图枚举，不执行形状因子
投影、Fourier 和卷积。默认结果保存在 `artifacts/amplitudes/<本次时间>/amplitudes.json`。
具体文件及输出说明见 [真实输入说明](../../../../resources/input/BtoK/README.md)。

Python 接口是 `symbolic.amplitude_input.calculate_amplitudes(path, backend='helicity')`；
返回的 `graphs` 条目含实际 SymPy `simplified_amplitude` 和 `built` 对象。
该入口沿用目前四维、SU(3)、Feynman 规范、qqbar 两拓扑、vector/tensor 流的能力范围。

新运行的 `input/channel_spec.json` 同样只含图。`channel_spec.physics.json` 存物理定义，
`channel_spec.task_plan.json` 存任务和输出投影，`channel_spec.calculation_settings.json` 存后续设置，
`channel_spec.provenance.json` 存来源证据。各文件由 `channel_spec.inputs.json` 关联。
LCDA 投影独立保存在 `channel_spec.lcda.cq`，使用逐 twist 项数组和 Python 表达式。
`lcda.py` 读取 CQ，`lcda_cq.py` 验证并编译表达式；旧 LCDA JSON 存储接口已删除。
完整工作流通过 `utils.graph_input.read_spec(path)` 读取合并后的内部规格；完整通道 JSON 可作为任务输入，
外置 LCDA 存储则统一使用 CQ。
审查的 `spec_sha256` 对新格式绑定整个输入文件集合，旧运行沿用原单文件哈希。

公共代数库是同级目录 `../pqcd_algebra_PY/`，不是 symbolic 的子模块。
SymPy 提供符号表达式与矩阵运算，pqcd_algebra_PY 提供物理代数接口，
symbolic 读取任务、组装振幅并组织计算和输出。单独手写矩阵链可直接导入
pqcd_algebra_PY，不需要经过 symbolic 或智能流。

## 两种代数后端

`ProcessCalculation(spec, backend='helicity')` 使用显式矩阵；
`ProcessCalculation(spec, backend='general')` 使用抽象 Clifford 规则构造并计算图的迹。
不传 backend 时采用公共包当前设置，默认 helicity。计算对象保存其后端，退出后恢复调用方设置。
投影、近似、Fourier 和卷积步骤共用；两图的胶子传播子、质量和极点处方都保留。
general 的结果在求迹后展开为后续步骤需要的标量分量，不先构造显式 Dirac 矩阵。
helicity 的独立求迹检查使用规则递归；general 的独立求迹检查使用显式矩阵。

独立报告命令增加 `--algebra-backend general`；智能流命令为
`python run.py --algebra-backend general --task "本次计算任务"`。
也可在 ../../../../resources/configs/config.json 设置 AlgebraBackend。
选择保存在引擎版本快照中，续跑沿用原后端，不能中途切换并复用旧阶段结果。
calculation.json 和阶段产物记录实际后端。旧 btok_sympy_lo_v1 兼容配置仍限定 helicity；
需要 general 时使用当前任务定义驱动的计算接口。

## 目录结构

```text
symbolic/
  process_definitions.py      # 读取并检查每次任务的定义，不内置通道数据
  process_calculation.py      # 按任务定义约化、投影、Fourier 和卷积
  graph_amplitude.py          # 从图构造振幅
  btok.py                     # 旧 B→K 算例入口，仅用于对照/兼容
  helicity.py                 # 公共代数包的兼容入口
  examples/
    btok_definitions.py       # 旧 B→K 定义，已移出主计算目录
  validation/
    process_checks.py        # 读取本次定义的独立检查
    btok_checks.py           # 独立代数与物理检查
    btok_reference.py        # 文献系数读取和比较
  reporting/
    process_report.py        # 本次任务的记录及独立报告入口
    calculation_record.py    # 通用计算记录
    btok_calculation.py      # B→K 记录及结果接口导出
    btok_report.py           # 文献参考报告
    latex_report.py          # JSON、LaTeX 和 PDF 输出入口
  reference/                 # 已保存的参考数据
```

验证和记录输出模块已移入两个子包，导入时分别使用
`symbolic.validation.*` 和 `symbolic.reporting.*`。报告命令入口为
`python -m symbolic.reporting.latex_report`，原有参数不变。
测试代码已移至 `artifacts/test/unit/`，从 CPQCD 目录执行
`python -B -X utf8 artifacts/test/unit/run_tests.py`。

## 当前默认路径：每次任务生成定义

用户入口是本次任务与资料，而非选择某个通道示例。公共定义固定，通道的外态、
投影、运动学、近似和输出基底由本次任务提供。默认启动检查与运行快照不加载或复制
B→K 专用后端及资料。历史通道 JSON 已移至 `artifacts/test/fixtures/`，仅供回归测试。
以下通用入口中的尖括号是需要替换的路径占位符。

智能流从 `../../../../resources/input/task_spec.json` 的中性草稿开始。AI A 输出完整 `channel_spec`，其中
`process_definitions` 给出符号、四动量分量、场序/相位、近似替换、输出基底和卷积输入；
`projectors` 给出实际投影矩阵 AST。规划器保存这些数据，程序生成图，SCHECK 与 AI B
审查后，由 `src/core_architecture/process_backend.py` 调用公共包完成计算。
不会选择固定 B→K profile，也不会从旧定义文件补齐遗漏输入。

定义协议见 [process_definitions.schema.json](../../../../resources/schemas/process_definitions.schema.json)。
当前支持四维、SU(3)、Feynman 规范、主动味改变且不变反夸克旁观者（允许同味 q/anti_q）的 qqbar 介子，
矢量/张量流、gs² 零圈。主动反夸克过程需先明确电荷共轭；径向 Fourier 要求分子横动量
约去、受支持的两传播子横向二次型及正纵向虚度。不支持 D 维或圈图。

手工给定完整输入时，可独立运行新路径（不调用 AI，不代表输入已被 AI 审查）：

```powershell
python -B -X utf8 -m symbolic.reporting.process_report --spec <本次任务JSON路径> --output-dir <本次结果目录> --compile
python -B -X utf8 artifacts/test/unit/run_tests.py
```

报告记录本次完整输入和来源哈希。工作流中的输入改变会创建新版本；同一执行器不能复用
另一套定义的结果。验证不再自动比较 B→K 文献系数；仅显式运行旧算例测试时使用该基准。

## 2026-09-16：公共定义包与图驱动振幅分离

- 公共包及手写计算说明：[pqcd_algebra_PY](../pqcd_algebra_PY/README.md)。导入 `from pqcd_algebra_PY import GA, GS, SP, DiracTrace, Contract` 即可手写矩阵链。
- 完整手写两图示例：[btok_manual.py](../pqcd_algebra_PY/examples/btok_manual.py)，运行 `python -m pqcd_algebra_PY.examples.btok_manual`。
- 读取图并构造近似前振幅：[graph_amplitude.py](graph_amplitude.py)；旧 B→K 定义现保存在 [examples/btok_definitions.py](examples/btok_definitions.py)。
- `btok.py` 保留图集入口、精度约化、形状因子提取、Fourier 和卷积组装；现有调用和结果字段保持兼容。
- `helicity.py` 现为兼容入口，定义实际位于 `src/pqcd_algebra_PY/helicity.py`，没有维护两套矩阵定义。
- 手写与自动计算使用同一公共包；重构前后 32 个表达式完全一致。验证范围及环境缺口见 [拆分记录](../../artifacts/review/algebra_split_20260916/README.md)。

## B→K 实际计算入口

`btok.py` 现已实现：重新生成两图 → 守恒路由核对 → 根据主动线拓扑确定矩阵顺序 → 装配介子投影和两条内部传播子 → 实际计算 Dirac 迹与 SU(3) 颜色 → 提取矢量/张量基底 → 两传播子的 Fourier 变换 → F0/F+/FT 的 LO 卷积式。

在 CPQCD 目录运行：

```powershell
python -X utf8 -m symbolic.reporting.latex_report --btok --output-dir artifacts/test/BtoK_computed_report --compile
python -B -X utf8 artifacts/test/unit/run_tests.py
```

`btok.py` 不读取目标形状因子系数。独立的 `src/validation/btok_reference.py` 只解析作者原始 Python 中的算术赋值，关闭 FT2/FT3 后逐项比较；不执行其 Excel、Vegas 或积分代码。六个 LO 系数差值为零。`src/validation/btok_checks.py` 另外使用不含显式矩阵的 Clifford 递归、基底重构、颜色归一化、电荷共轭和 Fourier 数值积分检查实际结果。

精度为 LO 硬散射、twist-2/3、单一 phiB、大反冲 p2²=0。分子先忽略横动量、令 mb=MB/ms=0，再丢弃显式 x1 幂次项；分母始终保留 x1 和横动量。F0 投影忽略 MK²/MB²，FT 定义保留 1+MK/MB。内部胶子为 Feynman 规范传播子。`btok_conventions.md` 记录相位、Wick 符号和 Fourier 归一化的来源。

报告文末 (21)–(23) 是**实际 LO 结果 + 外部文献 FT2/FT3 的代数组装**，已与作者系数比较，但不等于独立计算 NLO 圈图。Sudakov、阈值与耦合的演化处方也是物理输入。数值积分未执行，符合当前“数值计算之前得到因子化公式”的终点。

输出文件：

- `report.pdf` / `report.tex`：LO 结果、两图硬核、逐图传播子/系数、差异和外接 NLO 组装结果；不展开固定 Gamma 矩阵和自由旋量。
- `amplitudes.json`：完整横动量、mb/ms 和 +i0 的振幅、已算出的迹、舍去的 x1 项、归一化与 Wick 配对账本。
- `form_factors.json`：实际 LO 系数、显式 Bessel 硬核的卷积式、积分范围与测度、运动学关系及下一步所需输入。
- `calculation.json`：全部计算、31 项物理/代数检查和来源哈希。
- `generated_graphs.json`：原始 B+ 图集及实际使用的电荷共轭 b→s 图集。两者各有两个拓扑、四个流实例。

下一步程序可直接消费真实 SymPy 对象，无需从 LaTeX 解析：

```python
from symbolic.btok import calculate
result = calculate()
Fplus = result['form_factors']['Fplus']['explicit_convolution']
integrand = Fplus.function
limits = Fplus.limits
# 给 LCDA/evolution 函数和质量参数指定模型后，再 lambdify 并积分。
```

本入口保留用于固定 B→K 对照。默认智能流现使用上面的任务定义路径；旧 `btok_sympy_lo_v1` 适配器仅为显式旧规格保留。通用 Mathematica 处理器仍待实现。

## 基础四维旋量库

`helicity.py` 移植自 `工作流/helicity.m`，用于四维 LO 的显式矩阵运算。运行本模块及其 Python 测试不需要 Mathematica 或 FeynCalc。原文件保持不变。

`helicity.py` 本身只负责基础矩阵运算；介子 LCDA 投影、颜色代数及内部胶子传播子由新增 `btok.py` 装配，不能用极化向量代替内部胶子传播子。

## 安装与运行

在 CPQCD 目录运行：

```powershell
python -m pip install -r ../../../../resources/environment/requirements.txt
python -m symbolic.helicity --output artifacts/review/helicity_audit/sympy_demo.json
python -B -X utf8 artifacts/test/unit/run_tests.py
```

示例实际计算符号表达式 Tr[(slash(p)+m) gamma^mu]，输出四个分量 `4*E, 4*p_x, 4*p_y, 4*p_z`，同时导出 JSON 和 LaTeX 字符串。这是在壳上解释为两个自旋态求和的自由旋量流，不是 B→K 形状因子。

## 公式运算示例

```python
import sympy as sp
from symbolic.helicity import U, V, P, g, slash, DiracBar, ExplicitSpinSum, Bilinear, UU

m, p = Symbols('m p', positive=True)
theta, phi = Symbols('theta phi', real=True)
energy = Sqrt(m**2 + p**2)
momentum = P(energy, theta, phi, p)
u = U(sp.Rational(1, 2), energy, m, theta, phi, p)

# Dirac equation: a column of four exact zeros.
residual = ((slash(momentum) - m * UU) * u).applyfunc(Simplify)

# Scalar Dirac norm: 2*m after simplification.
norm = Simplify((DiracBar(u) * u)[0])

# Current component and completeness matrix, still symbolic.
j0 = Simplify(Bilinear(u, g(0), u))
states = [U(s, energy, m, theta, phi, p) for s in (sp.S.Half, -sp.S.Half)]
complete = ExplicitSpinSum(states).applyfunc(Simplify)
print(residual, norm, j0)
print(sp.latex(complete))
```

## 接口对应

| 原 Mathematica 定义 | Python 接口 | 输出 |
| --- | --- | --- |
| Sk[a][I] | Sk(a) | 2x2 不可变精确矩阵 |
| g[mu][I] | g(mu) | 4x4 矩阵；mu=5 表示 gamma5 |
| sigma[mu][nu][I] | sigma(mu, nu) | 上指标张量流矩阵 |
| U / V | U(s,E,M,theta,phi,p) / V(...) | 4x1 列旋量 |
| Epsilon | Epsilon(s,E,M,theta,phi,p) | 4x1 极化向量 |
| U3 / V3 | U3(...,i=1) / V3(...,i=1) | 原文件的第 1 个洛伦兹分量，4x1 列 |
| U3 / V3 全部洛伦兹分量 | U3(...) / V3(...) | 4x4：行为洛伦兹分量、列为旋量分量 |
| P / P1 | P(E,theta,phi,p) / P1(...) | 四动量 / 原辅助向量 |
| 新增共轭与流接口 | DiracBar / DiracAdjoint / Bilinear | 真正的 Hermitian 共轭及流矩阵元 |
| 新增动量接口 | slash / MinkowskiDot / LowerIndex | 含 Minkowski 度规的收缩 |
| 新增矩阵收缩接口 | ContractLorentz / ExplicitSpinSum | 保留矩阵次序的收缩 / 不平均的自旋求和 |
| 新增光锥转换 | FromLightCone / ToLightCone | (p+,p-,px,py) 与 (E,px,py,pz) 转换 |

## 固定约定

- 度规 (+---)，Gamma 矩阵为上指标；slash(p)=E*gamma0-px*gamma1-py*gamma2-pz*gamma3。
- gamma5=i*gamma0*gamma1*gamma2*gamma3，sigma=i[gamma_mu,gamma_nu]/2。使用下指标时需额外乘对应度规符号。
- 自由旋量参数为实数、E>0、M>=0、p>=0、E²=M²+p²。程序拒绝能够证明不合法的输入；普通符号未指明的假设仍由调用者负责。
- p 表示三动量模；P 的角度使用弧度。内部离壳动量可直接用于 slash，不应代入自由旋量。
- 可选 ik 参数只接受 sympy.I 或 -sympy.I，默认 I；翻号用于复现原文件的相位规则。DiracBar 始终执行真正的复共轭转置。
- 保留原反粒子标签：螺旋度矩阵作用于 U(s) 得 s，作用于 V(s) 得 -s。
- 自旋 3/2 的 i 参数保留 Mathematica 的 1--4 编号；不传 i 时返回完整洛伦兹分量矩阵，不能把这个矩阵当作普通 Dirac 算符。
- Epsilon 的 s=3 为 p/M 的类时辅助向量；无质量状态只允许 s=±1。自旋 3/2 构造要求非零质量。
- 这是严格四维模块，不定义 NLO 维数正规化、gamma5 或重整化方案。

## 验证来源

`test_helicity.py` 包含符号恒等式、光锥运动学、质量极限、非法输入及原文件对照测试。`reference/helicity_wolfram.json` 由原 helicity.m 直接执行后导出，含两种 ik 符号的矩阵和四组运动学的旋量/极化向量，保存原文件 SHA-256。逐分量比较的绝对误差阈值为 1e-30。

需要重新导出原文件基准时，从项目根目录运行：

```powershell
wolframscript -file CPQCD/artifacts/review/helicity_audit/export_reference.wl
```

仅这个重新导出步骤需要 Wolfram 内核。Python 模块和日常回归测试直接使用已保存的参考值。

## 自动生成 LaTeX 人工检查报告

只需要重新转录原文对照公式时，使用独立的参考入口（实际计算请使用上面的 `--btok`）：

```powershell
python -m symbolic.reporting.latex_report --btok-reference --output-dir artifacts/test/BtoK_factorization_report --compile
```

`reporting/btok_report.py` 用 `pylatexenc` 解析存档 v6 TeX 的公式环境，保留公式 (21)–(23) 的全部数学内容和编号。只转换对齐格式；原始 TeX、源行号和文件哈希保存在 JSON 中。已核对 v5 PDF 第 4、5 页。此参考入口自身不执行物理计算；其未运行标记只描述参考导出，不描述新增 LO 后端的完成情况。

默认报告以结果为正文：省略输入定义、标记为 `role=diagnostic` 的内容和通过的详细残差，但仍显示失败/未确定的残差。完整记录始终保留在 `calculation.json`；`--diagnostics` 可单独导出全部细节。

在 CPQCD 目录运行以下命令，生成独立的基础模块自检报告：

```powershell
python -m symbolic.reporting.latex_report --helicity --diagnostics --output-dir artifacts/test/helicity_diagnostics --compile
```

输出目录包含：

- `calculation.json`：实际符号表达式、LaTeX、计算假设、逐步结果和检查残差。
- `report.tex`：当前报告正文；诊断模式才展开 Gamma 矩阵、自由旋量、归一化和自旋求和、中间矩阵、全部检查残差及人工审阅栏。
- `report.pdf`：启用 `--compile` 后由 XeLaTeX 连续编译两次产生。
- `manifest.json`：计算与导出文件的 SHA-256、机器检查状态、PDF 是否成功生成、编译警告；人工审阅状态始终等待实际审阅。
- `compile-1.txt`、`compile-2.txt`、`report.log`：实际编译输出。

已保存的计算结果可以单独重新排版，不必再次进行符号计算：

```powershell
python -m symbolic.reporting.latex_report --input artifacts/test/helicity_diagnostics/calculation.json --output-dir artifacts/test/helicity_summary --compile
```

也能直接整理此前 `helicity.py` 输出的旧版 JSON：

```powershell
python -m symbolic.reporting.latex_report --input artifacts/review/helicity_audit/sympy_demo.json --output-dir artifacts/test/helicity_demo_report --compile
```

旧版 JSON 没有逐步计算与验证残差，报告会如实标为“未运行”，不会补写通过结论。省略 `--compile` 就只生成 LaTeX 和机器记录，不依赖 TeX 环境。JSON 的数学字段应来自可信的本地计算程序；导出器不对表达式文本执行 eval 或 sympify。

### 后续计算程序如何接入

`reporting/calculation_record.py` 的 `expression()`、`item()` 和 `zero_check()` 直接接受 SymPy 对象。把每步的实际表达式加入 `cpqcd.symbolic_report.v1` 记录，再交给 `write_package()` 即可；可参考 `helicity_calculation()` 的完整记录。

```python
from symbolic.reporting.calculation_record import item, zero_check
from symbolic.reporting.latex_report import write_package

# amplitude_a 必须是振幅程序实际计算出的 SymPy 对象。
# section 为记录中 sections 列表的一项。
section['items'].append(item(
    'diagram-a-amplitude', '图 a 的未化简振幅', amplitude_a,
    label_latex=r'\mathcal{M}_a', graph_id='before_current',
    method='由顶点、夸克传播子、胶子传播子及介子投影按顺序收缩。'))
record['checks'].append(zero_check('routing-a', '图 a 动量守恒残差', routing_residual))
write_package(record, 'test/BtoK_symbolic_report', compile=True)
```

记录中的 `kind` 区分 `definition`、`computed` 和 `reference`；`graph_id` 可绑定图编号。`role=diagnostic` 可标记整个章节或单个条目；只有诊断模式才展开。公式的可选 `tag` 保留文献式号。检查状态区分 `pass`、`fail`、`unresolved`、`not_run`。失败和未确定的残差始终导出供人检查，命令返回非零退出码；编译失败保留完整 `.tex` 和 `.json`，不会把旧 PDF 记作本次成功产物。`not_run` 可正常生成参考报告，不能据此认定物理计算完成。

长公式可在一个条目的 `expressions` 中拆成多行保存；导出器对超宽公式进行局部缩放，不删减符号。一般高矩阵仍需计算程序按有物理含义的分块组织。本次报告的零残差矩阵用带维数的零矩阵表示，原始全部分量保留在 JSON。

验证命令：

```powershell
python -m unittest symbolic.test_latex_report symbolic.test_helicity -v
```
