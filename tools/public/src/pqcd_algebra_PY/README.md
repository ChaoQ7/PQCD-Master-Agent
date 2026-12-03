# pqcd_algebra_PY：统一数学接口

2026-10-14 起采用正式命名：函数首字母大写（PascalCase），符号变量小写。
程序窗口和智能流使用同一个公共包，不再提供旧的小写函数兼容接口。

```python
from pqcd_algebra_PY import *
x = Symbol("x")
Integrate(Exp(-x**2), (x, -Infinity, Infinity))
```

Notebook 中小写变量自动作为符号；独立 Python 脚本自行定义。
常量：`I`、`E`、`Pi`、`Infinity`；精确标签：`oh=1/2`、`th=3/2`；颜色参数：`nc`。
`Beta(a,b)` 是数学函数，`beta` 可作为自由指标。
普通 `Fv("p", mass=m)` 不自动施加在壳条件；`U/V` 返回 4×1 旋量。
固定分量 `GA(i)` 表示 gamma^i，下指标用 `dg[i]*GA(i)`。
后端切换：`SetBackend`、`GetBackend`、`AlgebraBackend`；保存后端返回值仍可用于恢复。

```python
with AlgebraBackend("helicity"):
    p = ImmutableMatrix([5, 0, 0, 4])
    u = U(p, oh, mass=3)
    current = Matrix([Bilinear(u, dg[i]*GA(i), u) for i in range(4)])
    print(current.applyfunc(Simplify))  # Matrix([[10], [0], [0], [-8]])
```

| 正式接口 | 用途 |
|---|---|
| Integrate, Exp, Sqrt, Simplify, Expand, Factor, D, Solve | 数学运算 |
| Fv, P, P1, SP, MinkowskiDot, LowerIndex, FromLightCone, ToLightCone | 四动量 |
| GA, GS, Sigma, DiracTrace, DiracSimplify, HelicitySimplify, Contract | 四维 Dirac 代数 |
| U, V, Ubar, Vbar, U3, V3, Epsilon, Bilinear, DiracBar, ExplicitSpinSum | 统一外态接口 |
| SpinorU, SpinorV, SpinorChain, SpinorSimplify, SpinSum, SpinorToExplicit | 抽象外态与转换 |
| ColorT, ColorF, ColorD, ColorTrace, ColorSimplify, ColorContraction | 颜色 |
| MassSimplify, OnShellSimplify, ScalarProductSimplify, MomentumSimplify | 显式运动学化简 |

数学函数来自 SymPy，正式公共名列表为 `__all__`；没有小写 callable。
`FormatExpression(expr)` 生成使用正式函数名称的文本，例如 `Sqrt(Pi)`。
`Sum/Product/Limit/Transpose/Trace` 采用执行运算的含义，而非自动创建未求值对象。
少量原名冲突按 `math_api.py` 的明确规则处理；CPQCD 物理对象优先。
Python 控制语句、方法名和关键字参数仍使用 Python 语法。
智能流的 CQ / process_definitions 是限制性声明数据，只接受列明白名单；
它不会因为公共数学库新增函数而允许任意可执行 Python。

更名映射和本次进度见 `artifacts/review/api_naming_20261014/`。
以下章节介绍物理约定与推导。

# pqcd_algebra_PY：手写计算与图驱动计算共用的定义包

这个包提供四维 Dirac 矩阵、度规、旋量、极化矢量、指标缩并、介子投影、颜色和传播子等定义。人可以导入后手写振幅；自动程序也导入同一个包，根据费曼图组织矩阵顺序。

包只依赖 SymPy，不读取费曼图、模型配置、API 凭据或参考公式。导入时不启动工作流。
支持 helicity 显式矩阵和 general 抽象 Clifford 规则两个后端，均为四维；
没有实现 FeynCalc 的全部功能或 D 维圈图计算。

项目内置 [CPQCD 图形交互终端](../pqcd_console/README.md)，可手动输入计算代码，
并用可视化按钮切换两个后端。在 `CPQCD/src/pqcd_algebra_PY` 目录双击
`启动CPQCD终端.cmd`（终端）或同目录的 `启动CPQCDNotebook.cmd`（Notebook），
或运行 `python pqcd_terminal.py`／`python run.py --console`。
终端直接导入这里的 `src/pqcd_algebra_PY`；使用源代码入口无需安装本地项目，
Python 环境需包含 Tkinter 和 SymPy，启动不会进入自动工作流。

## helicity / general 开关

```python
from pqcd_algebra_PY import *

SetBackend('helicity')
print(DiracTrace(GS('p') * GS('q')))
# 4*(p_0*q_0 - p_1*q_1 - p_2*q_2 - p_3*q_3)

SetBackend('general')
print(DiracTrace(GS('p') * GS('q')))
# 4*SP(p, q)
```

开关改变 GS、GA、Sigma 及传播子、投影的构造方式。helicity 是原显式矩阵实现，
general 保留非交换矩阵链，以 Clifford 收缩递归求迹；Gamma5 使用反对易、平方和
四维外代数规则。general 不调用显式 Dirac 矩阵、矩阵求迹或分量到不变量的逆向拟合。
命名四动量仍可包含符号分量，但不在求迹前展开为 Gamma 矩阵。

默认 helicity。`GetBackend()` 查询当前设置。

交互终端执行 `SetBackend('general')` 时，会显示
`切换前模式: helicity; 切换后模式: general`（以实际切换前后的模式为准）。
返回值是可用于恢复模式的字符串对象：`previous = SetBackend('general')` 后可用
`SetBackend(previous)` 恢复。脚本中主动显示切换信息可用
`print(repr(SetBackend('general')))`；更新包代码后请重启现有 Python 会话。

推荐局部计算使用：

```python
with AlgebraBackend('general'):
    result = DiracTrace(GS('p') * GS('q'))
    components = DiracTrace(GS('p') * GS('q'), form='components')
```

退出 with 后（包括异常）自动恢复；设置按 Python 上下文隔离。
必须在构造算符链前切换。已生成的矩阵不会自动变回抽象链；两种非平凡算符混乘会报错。
已有抽象链在退出上下文后仍可求迹；显式转换请调用抽象链的 `.as_explicit()`。
不变的 Identity4 可以用在两种模式的质量项中。旋量的公共构造器统一使用 `U/V`，
共轭旋量使用 `Ubar/Vbar`：helicity 返回显式 4×1 矩阵，general 返回抽象外态。
因此同一段 `U(momentum, oh, mass=m)` 代码可以在两个后端使用。

general 默认返回 SP 内积、`G(mu, nu)` 度规或 Eps 四维反对称收缩等真正的符号对象；
`.doit()` 或 `form='components'` 可以展开有已知分量的量。没有数值赋值时仍为符号结果。
同一词链支持加减、标量乘除和非负整数幂。自由指标用 SymPy Symbol；
`DiracSimplify`、`DiracTrace` 和单参数 `Contract` 默认逐项缩并重复的符号指标，
然后按四维 Clifford 规则化简。整数 0..3 始终表示指定分量，不自动求和。
每对同名符号槽按 Minkowski 度规收缩；单次出现的自由指标保留。

```python
mu = Symbol('mu')
with AlgebraBackend('general'):
    contracted = Contract(GA(mu) * GS(p) * GA(mu), index=mu)
    print(contracted)  # (-2)*GS(p)
    print(DiracSimplify(GA(mu) * GS(p) * GA(mu)))  # 同一结果
```

`Contract(expr)` 自动处理所有成对指标；`Contract(expr, index=mu)` 只处理 mu，
保留不含 mu 的项，不会把常数项也参与分量求和。混合的 Metric、VectorComponent、
Gamma 和四维 Epsilon 均可缩并，支持继续缩并先前结果中留下的指标。
每项某指标出现超过两次会报错；显式选定只出现一次的指标也会报错。
`Contract(expr1, expr2)` 对两个符号表达式的乘积进行自动缩并。

保留 `Contract(left, right)` 的四分量函数/列表接口，两种模式均可使用。
`GluonPropagator(k, Epsilon=eps)` 返回洛伦兹指标矩阵，颜色单独处理；
可传 `mu=mu, nu=nu` 返回单个含抽象指标的传播子。洛伦兹度规矩阵不是 Dirac 矩阵。
general 不自动施加质量壳、Schouten/Gram 恒等式、一般张量约化或维数正规化规则。
运行演示：`python -m pqcd_algebra_PY.examples.backend_switch`。

### helicity 中的符号指标

helicity 也支持 `GA(mu)`：底层保存 `(gamma^0, gamma^1, gamma^2, gamma^3)`，
用符号 `mu` 选择其中一个 4×4 矩阵。无需预先声明自由／求和属性，只需创建 SymPy Symbol。
整数 `GA(0)` 至 `GA(3)` 和 `GA(5)` 仍返回原来的不可变显式矩阵。

```python
mu = Symbol('mu')
with AlgebraBackend('helicity'):
    G = GA(mu)
    assert G.subs(mu, 0) == GA(0)
    matrices = G.components        # 四个 4×4 矩阵的 tuple
    array = G.as_array()            # shape = (4, 4, 4)
    entries = G.as_explicit()       # 4×4 矩阵，矩阵元保留 mu
    p = Fv('p')
    print(DiracTrace(G*GS(p)))      # Component((4*p_0, 4*p_1, 4*p_2, 4*p_3), mu)
    print(DiracTrace(G*G))          # 16
    assert (Contract(G*GS(p)*G) + 2*GS(p)).applyfunc(Simplify) == Zeros(4)

    matrix = DiracSimplify(G*GS(p)*G)
    compact = HelicitySimplify(matrix)
    print(compact)                  # (-2)*GS(p)
    print(Latex(compact))        # -2\,\slashed{p}
    assert (compact.as_explicit() - matrix).applyfunc(Simplify) == Zeros(4)
```

`Component((a0, a1, a2, a3), mu)` 表示四分量中的第 mu 个，代入 `mu=0..3`
即可取得具体值；它是带指标的标量矩阵元，不是四维 Dirac 矩阵。
`Sigma(mu, nu)`、矩阵乘法、`Bilinear(u, GA(mu), u)` 和共轭支持该表示。
`DiracTrace`、`DiracSimplify` 和 `Contract` 按每个加法单项处理重复指标，
缩并通过真实的四分量求和计算，每对符号指标包含一个 `(+---)` 度规权重。
整数不自动求和；`contract=False` 保留未求和的槽。此规则要求带指标的表达式为
多项式，缩并时同名指标不能出现超过两次，也不能兼作质量、动量分量等标量参数。
Python 的 `dg[mu]` 仍要求整数；符号槽交给 `Contract` 处理度规权重，
固定下指标分量仍写 `dg[i]*GA(i)`。

`HelicitySimplify(expr)` 可把可识别的显式自由分量还原为 `Fv(p, mu)`；来自在壳旋量的
正能量分量使用该旋量的在壳约定，形式符号 `p_0` 本身仍是独立分量。
对 4×4 算符矩阵，它先执行矩阵元化简和指标缩并，再精确分解到完整的
四维 Dirac 基底。可识别的命名动量会重新合并成 `GS(p)`；这类返回值可继续求迹、
替换或用 `.as_explicit()` 转回矩阵。4×4 分解不接受 4×1 旋量；
矩阵上的自由 Lorentz 指标须先绑定或缩并。
由于结果是抽象表示，不应与 helicity 模式中新建的显式矩阵直接混乘。

general 仍使用原有的 Clifford 规则；两种非平凡算符表示不能混乘。
例子：`python -m pqcd_algebra_PY.examples.indexed_helicity`。

### general 自由指标分量与运动学替换

`DiracTrace(GA(mu)*GS(p))` 返回标量 `4*Fv(p, mu)`，LaTeX 显示为
`4 p^mu`。分量对象内部保留完整的四动量列向量及自由指标，名称仅用于显示；
它不是 Dirac 矩阵。可以先代入运动学再绑定指标，也可以反过来，结果相同。
对动量分量求导会保留依赖，内积及四维反对称收缩也支持相应的求导规则。

```python
p = Fv('p')
mu = Symbol('mu')
with AlgebraBackend('general'):
    current = DiracTrace(GA(mu) * GS(p))
print(current.subs(p[0], 5).subs(mu, 0))       # 20
print(D(current, p[0]).subs(mu, 0))      # 4
```

自由指标是离散的洛伦兹标签，不定义对标签本身的连续导数。若需要同名符号
表示未求和的分量槽，可指定 `DiracSimplify(expr, contract=False)` 或
`DiracTrace(expr, contract=False)`，之后绑定具体分量或调用 `Contract`。
两种化简路径都支持动量替换后重新展开：例如代入 `p -> q+r` 后，
`GS(p)-GS(q)-GS(r)` 会化简为零；代入零动量后 slash 也会归零。

四维规则与 FeynCalc 的实机对照见
[迭代验证](../../artifacts/review/feyncalc_iteration_20260920/README.md)。
这不等于支持 FeynCalc 的全部功能；现已提供下文的抽象外态与端点 Dirac 方程规则，
Schouten/Gram 恒等式、旋量 Fierz/Majorana 规则及圈图约化仍未实现。

## 导入和安装

只使用本代数包，不必安装本地项目：在 `CPQCD/src` 启动 Python，或将完整
`pqcd_algebra_PY/` 复制到计算脚本旁边即可导入。交互终端的当前目录应为包的上一级，
环境需要 Python >=3.10 和 SymPy 1.14.x；缺少依赖时执行
`python -m pip install "sympy>=1.14,<1.15"`。复制的版本不会随原目录自动更新。

如果需要从任意目录使用原项目，可选在 `CPQCD` 目录执行可编辑安装：

```powershell
python -m pip install -e .
```

这只安装本地包及 SymPy 依赖。若还需要符号工作流与报告功能，使用
`python -X utf8 run.py --install symbolic` 安装相应环境。
安装、解释器选择及新增运动学、抽象外态和 SU(N) 颜色的分步用法见
[使用教程 PDF](../../VSCODE_GUIDE.pdf)（2026-09-21）或
[Markdown 教程](../../VSCODE_GUIDE.md)。教程中的 14 段 Python 示例已实际执行验证。

然后在使用同一 Python 环境的脚本或 Jupyter 中导入：

```python
from pqcd_algebra_PY import GA, GS, SP, DiracTrace, Contract, HelicitySimplify
```

如果要在其他目录的 Python/Jupyter 中使用，在对应 Python 环境执行：

```powershell
python -m pip install -e 'E:\科研\RDLambda\CPQCD'
```

安装分发名为 `cpqcd-algebra`，导入名为 `pqcd_algebra_PY`。当前项目的可编辑安装会注册
src 下的各个包；单独导入 pqcd_algebra_PY 只依赖 SymPy，不加载 AI 工作流或读取模型配置。
包代码本身可独立使用；将脚本放在包旁边、从包的上一级目录启动 Python、可编辑安装
或明确配置模块搜索路径均可。单独复制的包没有项目级 pyproject.toml，不需对它执行 pip 安装。

## 第一个手写算例

在默认 helicity 模式下，DiracTrace 自动合并分量并提取公因子，无需另调用 DiracSimplify：

```python
from pqcd_algebra_PY import *
print(DiracTrace(GS('p') * GS('q')))
# 4*(p_0*q_0 - p_1*q_1 - p_2*q_2 - p_3*q_3)
print(DiracTrace(GS(p) * GS(q), form='vector'))
# 4*SP(p, q)
```

`SP(p, q)` 表示洛伦兹内积；`Fv(p, mu)` 表示动量分量。`Fv('p')` 仍可用于
显式创建四动量列向量；双参数 `Fv(p, mu)` 只接受 Lorentz 指标。
内积使用 `SP(p, q)`。`SP(p, q).doit()` 可展开为分量，支持分量替换。
helicity 的向量重写按 Fv 的分量命名自动识别动量，也可显式传 `momenta=(p,q,...)`。
使用独立符号分量，通过逐项精确重构检查后才输出内积形式。
此 helicity 重写支持有理式中分子、分母各自至多八次的度规收缩多项式；
含自由指标、不能用纯内积表示的 gamma5 迹等会报错，请使用默认分量形式。
此上限不适用于 general 的直接规则求迹。general 支持 Gamma5 迹的反对称收缩结果。
底层 `form='raw'` 在 helicity 保留未经化简的迹，在 general 请求分量结果，供内部程序使用。

命名四动量可以由字符串或符号自动推断：

```python
from pqcd_algebra_PY import Fv, GS, SP, DiracTrace

p, q, mu = Symbols('p q mu')
trace = DiracTrace(GS(p), GS(q))
component = Fv(p, mu)
inner_product = SP(p, q)
```

`Fv('p')` 创建含 p_0、p_1、p_2、p_3 四个独立实数符号的不可变列向量，
顺序为能量、x/y/z 动量。重复使用同一名称得到相同符号。
`GS(p)`、`SP(p, q)` 和 `Fv(p, mu)` 会自动把普通符号识别为命名动量；
独立 Python 脚本中 Python 仍要求先写 `p = Symbol('p')` 或使用字符串 `'p'`，
只有 CPQCD 交互终端会预定义常用的 `p、q、r、s、k` 动量标签。

旧的属性式 `Fv.p` 已移除。
Symbol 参数仅用于命名，其标量假设不传给分量；分量默认取独立实数。
此接口不指定质量、正能量、质量壳条件或动量守恒。
运动学赋值使用 `p.subs(...)` 返回新对象，不修改公共符号。
结果直接兼容 GS、SP、传播子和投影等现有接口；显式指定分量的写法仍可使用。

```python
from pqcd_algebra_PY import (
    GA, GS, SP, Identity4, DiracTrace, DiracSimplify, Contract
)

E, px, py, pz, m = Symbols('E px py pz m', real=True)
p = Matrix([E, px, py, pz])

# slash(p)^2 = p^2 I4，结果是零矩阵。
print(DiracSimplify(GS(p)*GS(p) - SP(p,p)*Identity4))

# Tr[(slash(p)+m) gamma^mu] = 4 p^mu。
current = Matrix([
    DiracTrace(GS(p)+m*Identity4, GA(mu)) for mu in range(4)
])
print(current)  # Matrix([[4*E], [4*px], [4*py], [4*pz]])

# gamma^mu slash(p) gamma_mu = -2 slash(p)。
contracted = Contract(lambda mu: GA(mu)*GS(p), lambda mu: GA(mu))
print(DiracSimplify(contracted + 2*GS(p)))  # 零矩阵
```

helicity 中 `GA(mu)` 的 mu 是 0、1、2、3 的具体分量，general 也支持符号指标；
`GA(5)` 是 gamma5。质量项可写成 `m*Identity4`，乘法使用 `*` 并保持次序。
SP 随后端选择显式或抽象内积；MinkowskiDot 始终是显式分量内积。

## 接口

### general 抽象外态与自旋求和

在 general 中，`U(p, s, mass=m)` / `V(p, s, mass=m)` 与 helicity 使用同一写法，
它们创建抽象自旋二分之一外态；`SpinorU/SpinorV` 仍是明确指定抽象对象的底层名称。
`s` 可以是独立符号或固定的 `oh/-oh`。
默认 `on_shell=True` 是该外态的局部声明；已知离壳、负能量或复动量会报错，无法确定的
符号条件保留为外态假设。`on_shell=False` 仅表示形式端点，不能使用 Dirac 方程、完备关系
或转为自由显式旋量。质量读取可使用运动学配置对象的 `mass.mass(p)`。

```python
from pqcd_algebra_PY import *

p, q = Fv('p'), Fv('q')
m = Symbol('m', positive=True)
s, t, mu = Symbols('s t mu')

with AlgebraBackend('general'):
    incoming = U(p, s, mass=m)
    outgoing = U(q, t, mass=m)
    current = Bilinear(outgoing, GA(mu), incoming)
    # Bilinear 的左实参自动作 Dirac bar，与原显式接口一致。
    residual = DiracSimplify(
        Bilinear(outgoing, GA(mu)*GS(p), incoming) - m*current
    )
    assert residual == 0

    amplitude = Bilinear(outgoing, GA(0), incoming)
    squared = amplitude * Conjugate(amplitude)
    result = SpinSum(squared, incoming, outgoing)
    averaged = SpinSum(squared, incoming, outgoing, average=(incoming,))
```

`SpinorChain(left, operator, right)` 与抽象 `Bilinear` 等价，左端也可传 `DiracBar(left)`。
以下两种写法在 general 中等价：

```python
current = Bilinear(u, GA(mu), u)
current = Ubar(u) * GA(mu) * u
```

`DiracBar(u) * GA(mu) * u` 也等价于第二种写法。`Ubar/Vbar` 和 `DiracBar` 都会生成
左端 Dirac 共轭；helicity 中它们则参与普通显式矩阵乘法。
`SpinorSimplify` 或 `DiracSimplify` 在匹配端点处应用 Dirac 方程；匹配动量不在端点时，
通过反对易关系移到端点。粒子和反粒子的质量符号分别处理，不把其他内部动量置于在壳状态。
同一链内支持原有洛伦兹缩并；`Contract` 也支持一项中单条旋量链及外部标量张量的缩并。
多条费米子链之间的 Lorentz 缩并需先 `SpinSum` 闭合为迹，或显式按分量求和；
`Contract` 不会把这种跨链缩并误认为已完成，也不自动执行旋量 Fierz 变换。

`Conjugate(chain)` 交换端点、反转算符次序并对系数取真正复共轭；`DiracAdjoint`
支持抽象算符并正确处理 gamma5。`SpinorCompleteness(state)` 给出两种自旋态的完备算符。
`SpinSum` 只对明确指定的外态求和，独立外线必须使用不同的自旋符号；每项中的相应标签
须成对出现于 ket/bar，固定螺旋度不允许误用完备求和。也支持只对部分外态求和，留下开放链，
以及展开振幅叠加后的干涉项。平均哪些外态必须通过 `average=(...)` 显式指定。

绑定具体自旋和运动学后，`SpinorToExplicit(expr)` 调用现有 helicity 的 U/V 和矩阵实现；
它用于显式评价或独立对照，抽象化简和求和不会调用显式矩阵。
新功能不改变 U/V 的既有返回值；抽象自旋二分之三外态、极化密度矩阵、Majorana 流、
一般旋量 Fierz/Gordon 基底约化不属于本接口。既有显式 U3/V3 自旋二分之三接口保持独立。

完整示例：`python -B -X utf8 -m pqcd_algebra_PY.examples.abstract_spinors`。

### 通用 SU(N) 颜色代数

颜色模块与 helicity/general 后端独立，可用于两种后端的系数；归一化固定为生成元两两
相乘的迹等于伴随 Kronecker delta 的一半，属于 SU(N) 基本表示。

| 接口 | 用途 |
|---|---|
| `ColorT(a, i, j)` | 带基本表示行列指标的生成元分量 |
| `ColorChain(a, b, ..., left=i, right=j)` | 保留顺序的开放生成元链 |
| `ColorTrace(a, b, ...)` | 有序颜色迹，按循环置换规范化 |
| `ColorDeltaF(i, j)` / `ColorDeltaA(a, b)` | 基本／伴随表示的 Kronecker delta |
| `ColorF(a, b, c)` / `ColorD(a, b, c)` | 反对称／对称结构张量 |
| `ColorSimplify(expr, nc=N)` | SU(N) 指标求和、Fierz、颜色迹与结构常数约化 |
| `ColorToExplicit(expr)` | 用现有 SU(3) 精确矩阵求已绑定指标的分量，供独立对照 |

```python
from pqcd_algebra_PY import *

a, b, c, d = Symbols('a b c d')
i, j, k, l = Symbols('i j k l')
N = Symbol('N', integer=True, positive=True)

fundamental = ColorSimplify(ColorT(a, i, j)*ColorT(a, j, k), nc=N)
adjoint = ColorSimplify(ColorF(a, c, d)*ColorF(b, c, d), nc=N)
fierz = ColorSimplify(ColorT(a, i, j)*ColorT(a, k, l), nc=N)
su3_total = ColorSimplify(ColorTrace(a, a), nc=3)
```

符号指标在每个加法单项中出现两次表示求和；单次出现是自由指标；整数表示固定分量，
采用零起始编号，不自动求和。基本表示与伴随表示不能复用同一符号；指标出现超过两次、
基本指标以错误行列方向配对、与标量参数重名或出现在不支持的非多项式张量表达式中都会报错。
有序链以端点连接保持矩阵次序；带全指标的生成元分量和旋量振幅同样是可交换标量。

短迹直接约化为 delta、d、f，长自由迹默认保留；`expand_traces=True` 可以继续展开，
结果中的内部 `Dummy` 指标仍表示颜色求和。nc 参数应是至少二的整数或代表这类整数的符号。
抽象化简不依赖 SU(3) 显式矩阵；可计算一般 SU(N)，但不提供任意群／任意表示、
重子 Epsilon 颜色张量或任意 Jacobi 等价式的统一规范形。
颜色与自旋可以分步求和，例如先 `SpinSum`，再对其结果执行 `ColorSimplify`。

完整示例：`python -B -X utf8 -m pqcd_algebra_PY.examples.sun_color`。

### 预先配置、按需调用的运动学函数

五个工厂函数各返回一个可重复调用的对象。配置只保存在该对象中，不修改全局状态、
后端或原始四动量；创建配置本身不改变已有表达式。

| 配置入口 | 用途 |
|---|---|
| `MassSimplify({p: m}, values={m: 2})` | 记录动量的质量，调用时替换指定质量参数；通过 `.mass(p)` 查询质量 |
| `OnShellSimplify({p: m, q: 0})` | 只对明确列出的动量施加质量壳条件，零质量表示无质量在壳态 |
| `ScalarProductSimplify({(p, q): s})` | 替换已知洛伦兹内积，自动识别交换次序和动量线性组合 |
| `MomentumSimplify({total: p + q})` | 消去指定的依赖动量；也可代入具体四分量 |
| `KinematicsCheck(mass, on_shell, inner, momentum)` | 检查所给配置的代数兼容性 |

```python
from pqcd_algebra_PY import (
    Fv, MassSimplify, OnShellSimplify, ScalarProductSimplify,
    MomentumSimplify, KinematicsCheck,
)

p, q, total = Fv('p'), Fv('q'), Fv('total')
m = Symbol('m', positive=True)
s = Symbol('s', real=True)

# 先配置，可以在本次计算中反复调用。
mass = MassSimplify({p: m, q: 0}, values={m: 2})
on_shell = OnShellSimplify({p: m, q: 0})
inner = ScalarProductSimplify({(p, q): s})
momentum = MomentumSimplify({total: p + q})
check = KinematicsCheck(mass, on_shell, inner, momentum)
report = check()

# expr 是已有的标量、显式矩阵或 general Dirac 表达式。
# result = mass(inner(on_shell(momentum(expr))))
# 也可只执行其中一步：result = on_shell(expr)
```

`MassSimplify` 的质量登记不施加在壳条件；没有 `values` 时，它不替换质量符号。
构造旋量时可使用 `U(p_on_shell, oh, mass=mass.mass(p))`。
`Fv(..., mass=...)` 仍只校验参数，不会自动向这些独立配置登记质量。

配置中的动量键须为 `Fv` 创建的命名四动量；质量和已知内积的值使用独立标量参数。
在壳与内积函数支持两种后端、矩阵逐元素及抽象算符链的系数化简，不选择能量正负分支，
不自动施加外态 Dirac 方程，也不把未登记的内部动量置于在壳状态。
带绑定变量的 `Integral`、`Sum`、`Product`、`Derivative` 和 `Lambda` 保持原样；若需化简
其内部表达式，应先明确约束是否适用于这些变量，再单独处理其被积函数或操作数。

对 helicity 展开的洛伦兹标量，先尝试已有的内积重写（分子、分母各至多八次动量多项式），
以便分开的规则可以继续组合。其余多项式/有理式使用分量关系约化；这种分量输出依赖
消元顺序，多次分别施加不同关系不保证得到联合约束下的最简形。general 的直接内积
替换不受八次上限影响。代入条件使分母为零时会报错，保留极点处方时可继续计算。

`check()` 返回 `consistent` 或 `undetermined` 及未确定条件；确定冲突时抛出 `ValueError`。
`consistent` 表示在输入关系作为假设的前提下，通过所实现的代数兼容检查，不是证明
这些条件存在实数、正能量的物理解，也不检查一般 Gram 约束。`check(expr)` 仅在没有
冲突或未确定的兼容条件时原样返回表达式。检查不会自动应用四个化简函数；需要时显式组合。

完整可运行示例：`python -B -X utf8 -m pqcd_algebra_PY.examples.kinematic_simplifiers`。

### 基础代数接口

| 类别 | 接口 | 定义和用途 |
|---|---|---|
| 命名四动量与分量 | `Fv('p')`、`Fv(p)`、`Fv(p, mu)` | 创建命名四动量或选择 Lorentz 分量，默认不施加运动学约束 |
| Dirac 矩阵 | `GA`, `GS`, `Sigma`, `Identity4/UU` | gamma、slash、i[gamma,gamma]/2、单位矩阵 |
| Lorentz 度规 | `G(mu, nu)`, `Metric/DG`, `dg` | `G` 是符号度规；`Metric/DG` 是显式对角矩阵 |
| 度规与动量 | `Metric/DG`, `dg`, `SP/MinkowskiDot`, `LowerIndex` | (+---) 度规、双线性内积和降指标 |
| 求迹与缩并 | `DiracTrace`, `Contract`, `GluonContractedTrace`, `DiracSimplify`, `HelicitySimplify` | 有序矩阵链的迹、指标缩并、逐元素化简及显式矩阵的形式重建 |
| 共轭与流 | `DiracBar`, `DiracAdjoint`, `Bilinear`, `ExplicitSpinSum` | Dirac 共轭、流、自旋求和 |
| 外态 | `U`, `V`, `Epsilon`, `U3`, `V3` | 自旋 1/2、矢量极化、自旋 3/2 外态 |
| 动量表示 | `P`, `P1`, `FromLightCone`, `ToLightCone` | 球坐标与光锥坐标转换；P1 是历史辅助向量 |
| 颜色与费米子符号 | `Su3Generators`, `ColorContraction`, `OrderedWickSign` | SU(3) 基本表示、颜色迹和给定场序配对的符号 |
| 介子投影 | `HeavyPseudoscalarProjector`, `LightPseudoscalarProjector` | 显式选择 LCDA、手征质量、光锥基矢和 twist-3 符号 |
| 传播子与顶点 | `QuarkNumerator`, `PropagatorDenominator`, `QuarkPropagator`, `GluonPropagator`, `QuarkGluonVertex` | 夸克、Feynman 规范胶子、剥离颜色的 qqg 顶点 |
| 系数提取 | `ProjectVector`, `ProjectTensor`, `TensorContraction` | 从指定基底提取系数并返回重构残差 |

固定约定：四动量排列 `(E,px,py,pz)`，矩阵为上指标，`gamma5=i*gamma0*gamma1*gamma2*gamma3`。`SP`、`Contract` 和 `TensorContraction` 不做复共轭；`DiracBar` 才执行厄米共轭。`Contract` 接受两组上指标 4x4 算符或两个返回这些算符的函数。

投影函数返回的是剥离 `i/sqrt(2Nc)` 的矩阵，默认重介子投影也不包含公共 LCDA（`phi=1`）；需要时显式传入。轻介子投影的默认 twist-3 张量项为负号。`QuarkNumerator` 和实分母不含传播子相位；完整 `QuarkPropagator`、`GluonPropagator` 已含各自的 i 因子。选择一种组装方式，避免与图计算的整体归一化账本重复计数。

## 手写 B→K 两图

完整、可运行的示例：`src/pqcd_algebra_PY/examples/btok_manual.py`。

```powershell
python -m pqcd_algebra_PY.examples.btok_manual
```

它只导入 SymPy 和本包，定义运动学与投影后，直接手写两条迹：

```python
def diagram_a(current):
    return prefactor * GluonContractedTrace(K * current * qa, B)

def diagram_b(current):
    return prefactor * GluonContractedTrace(K, qb * current * B)
```

这里 `qa,qb` 是已经包含质量项的传播子分子矩阵；示例采用分子中的 LO 大反冲近似。程序输出两图的 F1/F2/F+/F0/FT 分子系数，公共 phiB 与分母另行乘入。它不加载或调用自动图程序，所以可作为人工书写路径的回归基准。

## 自动程序如何使用同一套定义

```text
公共定义 pqcd_algebra_PY
    ↑                           ↑
人手写两图                 src/symbolic/graph_amplitude.py
    ↑                           ↑
自行给定运动学             生成的顶点、边、流、路由
                                ↑
                    本次 channel_spec.process_definitions 与 projectors
                                ↓
                src/symbolic/process_calculation.py 近似、投影、Fourier、组装
```

`src/symbolic/graph_amplitude.py::build_graph_amplitude` 接受生成图、动量基、介子投影、夸克质量及归一化。它验证图中的完整胶子与夸克边、守恒路由及主动线方向，沿图路径确定矩阵顺序，再调用本包求迹，返回近似前振幅和分母。

该图接口支持 qqbar 介子 LO 图协议。通道质量、LCDA、动量与 Wick 场序由每次任务输入提供，`src/symbolic/process_definitions.py` 读取；旧 B→K 定义移至 `src/symbolic/examples/btok_definitions.py` 作对照。算法没有扩展为任意粒子或圈图生成器。`src/symbolic/helicity.py` 保留为兼容导入入口，其定义只来自本包。

原有 B→K 报告命令继续有效：

```powershell
python -m symbolic.reporting.latex_report --btok --output-dir artifacts/test/BtoK_computed_report --compile
```

## 测试

在 CPQCD 目录执行：

```powershell
python -B -X utf8 artifacts/test/unit/run_tests.py
```

测试代码统一位于 artifacts/test/unit。test_algebra_package.py 包含手写/自动结果对照、
独立导入、Dirac 恒等式、传播子相位、分母和报告来源校验。
test_helicity.py 继续通过兼容入口检验旋量、极化和 Mathematica 缓存参考值。
# General 模式的转置与 C 矩阵

`DiracExpression` 支持 `.T`、`.transpose()` 和 SymPy 的 `transpose(expr)`。
公共接口 `DiracTranspose(expr)` 同时接受 general 对象和显式矩阵。
普通转置反转整条乘积顺序，不共轭标量系数，虚数单位 I 保持不变。

```python
from pqcd_algebra_PY import (AlgebraBackend, GA, GS, Fv, ChargeConjugation,
                          ChargeConjugateTranspose, DiracSimplify)

with AlgebraBackend("general"):
    C = ChargeConjugation()
    p = Fv("p")
    transposed = (GS(p) * GA(5)).T
    reduced = DiracSimplify(C * GS(p).T * (-C), contract=False)
    conjugated = ChargeConjugateTranspose(GS(p))  # -GS(p)
```

约定沿用项目 `note/reduction_20261012/reduce_amplitudes.py` 和
`note/Lambdab_Lambdagamma_reduced.tex`：C=i*GA(2)*GA(0)，C.T=-C，C^-1=-C，
C*GA(mu).T*C^-1=-GA(mu)，C*GA(5).T*C^-1=GA(5)。
`ChargeConjugateTranspose` 表示 C*M.T*C^-1，不表示复共轭或厄米共轭。
general 转置与化简只使用 Clifford 字，不调用 `as_explicit()`；
只有主动核对时才转换显式矩阵。转置本身不自动求和 Lorentz 指标。
CQ 中的 `.T` 已可编译为 `Transpose` 节点并读取/重新导出；
`C` 仍须由任务显式绑定为 `ChargeConjugation()`，不按名称自动注入。
这项能力不等同于完整重子振幅后端已实现。

