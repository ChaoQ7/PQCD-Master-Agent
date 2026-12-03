# B → P1 P2：P 波七形状因子定义

本文件保存完整矩阵元定义，供后续规划直接引用；不需要原 PDF 才能使用这些公式。
它不是预制硬核或数值结果，也不替代按原工具流程从图构造和化简振幅。

## 来源与范围

- Chao-Qi Zhang, Da-Cheng Yan, Zhou Rui, Ya Li, Hsiang-nan Li, Rui-Lin Zhu,
  *Four-body semileptonic decays of B mesons to P-wave light meson pairs in the perturbative QCD approach*。
- 用户提供文件：`P2_BtoPPll_v3.pdf`，47 页；式 (2.12)–(2.15) 在 PDF 第 7–8 页，式 (3.7) 在 PDF 第 15 页。
- PDF SHA256：`8231892f8511d17168872d87ffb054951bc6a99f983ee40bef74549129892bc9`。
- 2026-11-26 对照渲染页逐项核对式 (2.12)–(2.15)：整体 i、符号、分母、指标及基底范数。
- 适用于已选择的 P 波 ππ、Kπ、KK 跃迁；不是实际两体非轻子 B→P1+P2 的七个独立振幅，也不是自动提取任意 S/P/D 混合态的算法。

这些是本技能已知且可直接使用的定义。用户未指定另一来源而明确选择这组七项时，说明采用本约定即可；不要再次索要定义。

## 动量、指标与相位

定义

\[
p=p_1+p_2,\qquad q=p_B-p,\qquad s=p^2,\quad Q=q^2,
\quad \Delta=m_1^2-m_2^2,
\]
\[
R=p\cdot q=\frac{m_B^2-s-Q}{2},\qquad
\lambda_B=\lambda(m_B^2,s,Q)=4(R^2-sQ),
\]
\[
\bar p=\left(1-\frac{\Delta}{s}\right)p_1
       -\left(1+\frac{\Delta}{s}\right)p_2
       =p_1-p_2-\frac{\Delta}{s}p.\tag{2.14}
\]

在壳时 `p·pbar=0`。`p1`、`p2` 按实际子介子的指定顺序绑定；交换它们会使 `pbar` 变号，并同步改变相关角约定。
使用 `g=diag(1,-1,-1,-1)`、`sigma^{mu nu}=i[gamma^mu,gamma^nu]/2`。
原文没有在该式旁单列 epsilon 和 gamma5 的相对符号。为了和原文的 Q=0
关系 `F_perp_T=F_parallel_T` 对齐，报告约定采用
`gamma5=i*gamma0*gamma1*gamma2*gamma3`、`epsilon^{0123}=-1`。
这是一项明确的约定选择，不能声称原文逐字规定了该符号。

当前库的 `EpsilonVec`/`EpsilonGamma` 内部采用 `epsilon^{0123}=+1`。
保持库中投影矩阵和 DA 参数的物理内容不变，按同一个矩阵元换基：
`v_perp_report=-v_perp_internal`，所以
`F_perp_report=-F_perp_internal`、`F_perp_T_report=-F_perp_T_internal`；其余五项不变。
若把库的 epsilon 项也改写成报告记号，它的显式系数必须同时变号，才表示同一矩阵。
这是记号转换，不是给某一图补符号，更不是改数值来强行通过检验。
保留原始输出和转换记录；用户另定 epsilon/gamma5 时沿用其完整约定。
epsilon 缩并中的三个动量是降指标分量。张量流收缩的是同一个 `q_nu`，不能改用流的全入射动量 `-q` 而漏记负号。

原文以 `bar(q) Gamma b` 书写。实际计算必须按外态绑定场：含 b 的初态用该方向，含 anti_b 的初态用对应共轭场方向 `bar(b) Gamma q`。
例如 PDG 命名 B0=(anti_b d)，不能把它悄悄改为 (b anti_d)。共轭场、C 变换和子介子顺序的符号应在原图与外态投影中统一确定；不能把复数强相位简单复共轭，也不能从七项的名称猜相位。

## 四个协变基矢（式 2.13）

\[
v_t^\mu=\frac{q^\mu}{\sqrt Q},
\]
\[
v_0^\mu=\frac{2\sqrt Q}{\sqrt{\lambda_B}}
\left(p^\mu-\frac{R}{Q}q^\mu\right),
\]
\[
v_\parallel^\mu=\frac1{\sqrt s}
\left[\bar p^\mu-\frac{4R(q\cdot\bar p)}{\lambda_B}p^\mu
                   +\frac{4s(q\cdot\bar p)}{\lambda_B}q^\mu\right],
\]
\[
v_\perp^\mu=\frac{2i}{\sqrt s\sqrt{\lambda_B}}
\epsilon^{\mu\nu\rho\sigma}q_\nu p_\rho\bar p_\sigma.
\]

`v_perp` 本身含 **i**；不要再把它替换成实伪矢量而保持同一矩阵元系数不变。
原文的广义系数可依赖 `(s,Q,q·pbar)`；不能在未处理角依赖前宣称只有 `(s,Q)` 两个自变量。

## 七项矩阵元分解（式 2.12）

令 `J_V^mu=<P1 P2|bar(q) gamma^mu b|B>`，其余流同理，则

\[
iJ_V^\mu=F_\perp v_\perp^\mu,
\]
\[
-iJ_A^\mu=F_t v_t^\mu+F_0v_0^\mu+F_\parallel v_\parallel^\mu,
\]
\[
J_T^\mu\equiv\langle P_1P_2|\bar q\sigma^{\mu\nu}q_\nu b|B\rangle
   =F_\perp^T v_\perp^\mu,
\]
\[
J_{T5}^\mu\equiv\langle P_1P_2|\bar q\sigma^{\mu\nu}q_\nu\gamma_5 b|B\rangle
   =F_0^T v_0^\mu+F_\parallel^T v_\parallel^\mu.
\]

七项需覆盖 V、A、T、T5 四种流。`vector_current` 不包含 A，`tensor_current` 不包含 T5。
库的 T/T5 先产生未缩并的双指标张量；在物理基中显式完成 q 的缩并或使用等价完整张量基后映射系数。不能把双指标张量直接当成上述四矢量。

## 正交投影（式 2.15）

令

\[
\alpha=\frac{(m_1^2-m_2^2)^2}{4s^2}-\frac{m_1^2+m_2^2}{2s},
\quad D=\zeta(1-\zeta)+\alpha,
\quad 2\zeta-1=\sqrt{1+4\alpha}\cos\theta.
\]

四基互相正交且

\[
v_t^2=1,\quad v_0^2=-1,\quad
v_\parallel^2=-4D,\quad v_\perp^2=+4D.
\]

因此

\[
F_\perp=\frac{i\,v_\perp\cdot J_V}{4D},\qquad
F_\parallel=\frac{i\,v_\parallel\cdot J_A}{4D},
\]
\[
F_t=-i\,v_t\cdot J_A,\qquad F_0=i\,v_0\cdot J_A,
\]
\[
F_\perp^T=\frac{v_\perp\cdot J_T}{4D},\qquad
F_\parallel^T=-\frac{v_\parallel\cdot J_{T5}}{4D},\qquad
F_0^T=-v_0\cdot J_{T5}.
\]

必须在非退化运动学分解并回代核对全部分量；`Q=0`、`lambda_B=0` 或 `D=0` 处不能直接对这些含分母的公式逐项赋值。
协变投影只提取该矩阵元的系数。若使用已经指定 P 波的 LCDA，不因此自动再做角积分；若请求从一般角依赖提取独立的分波系数，必须另写角投影定义并检查执行能力，不能用单个角点冒充。

## Q→0 的有限组合（式 3.7）

\[
F'_0=\sqrt Q F_0,\qquad F'_t=\sqrt Q F_t,\qquad
F_0^{T\prime}=F_0^T/\sqrt Q.
\]

默认以完整名称展示有限输出：
`F_perp, F_parallel, F_0_prime, F_t_prime, F_perp_T, F_parallel_T, F_0_T_prime`。
单位依次为 `1, 1, GeV, GeV, GeV, GeV, 1`。
不得把原来 F0、Ft 的发散因子或 F0T 的显式零当作有限组合的数值。

以下为从上述定义推导的稳定计算恒等式，并非原文新增编号式。
若一般 Q 下 `-i J_A = a*p + b*q + c*pbar`，令 `S=q·pbar`，则

\[
F'_0=\frac{\sqrt{\lambda_B}}2\left(a+\frac{4RS}{\lambda_B}c\right),
\quad F'_t=Ra+Qb+Sc,\quad F_\parallel=\sqrt s\,c.
\]

若未缩并的赝张量定义为
`T5^{mu nu}=a Wedge(p,q)+b Wedge(pbar,q)+c Wedge(p,pbar)`，则

\[
F_\parallel^T=\sqrt s\,(Qb-Rc),\qquad
F_0^{T\prime}=\frac{\sqrt{\lambda_B}}2
\left[a+\frac{4S}{\lambda_B}(Rb-sc)\right].
\]

在一般运动学完成以上分解后再取 Q→0；检查 `F_0_prime=F_t_prime`、
`F_perp_T=F_parallel_T`（上面规定的报告相位、角与外态约定）。内部 +1 epsilon
与上述 gamma5 配对时，对应检查为 `F_perp_T=-F_parallel_T`；先换基再比较，不能混用。
不能推断 `F_perp=F_parallel`。

## LCDA、角因子和数值模型的边界

- 附录 A.4 给 L/T 的两介子投影，A.5–A.6 给 DA 形状与参数；实际计算读取当前 CQ 库，记录与论文版本的差异。
- 独立版的 `pipi_charged_P` 用同一套插件约定抽取约化系数。纵向 `F_0,F_t,F_0_T` 除以
  `cos(theta)=(2*zeta-1)/sqrt(1+4*alpha)`，保留附录 B 的 `sqrt(1+4*alpha)`。
  横向四项由协变基底吸收 `sqrt(zeta*(1-zeta)+alpha)`，LCDA 和基底使用同一平方根支。
  程序在代数点 `zeta=0` 执行这套抽取。此点的横向分量沿用复数平方根。约化形状因子的
  外部运动学只依赖 q² 和 s，常量在归一化角测度 `d cos(theta)/2` 下的积分因子为 1。
- `N_pair`、味道权重、GS/BW 线形是输入；该参考不固定这些值，不重复乘共振传播子，也不从论文表 2 拷贝数值充当重新计算结果。
- 定义和投影式可直接复用；附录 B 卷积公式仅可在用户明确选择文献公式路线时作为计算输入。用户要求从图重推时仍执行实际五阶段流程。
