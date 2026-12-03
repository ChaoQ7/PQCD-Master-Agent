# 哈密顿量库

与 `lcda/`、`feynman/` 同级。记录有来源的非轻子 Delta B=1、Delta C=0 四夸克相互作用。

## 文件

- `Hamiltonian.txt`：沿用用户指定的 name/type/factor/ckm/wilson/operator/q/source 八字段格式，含 b 的算符。
- `Hamiltonian_hc.txt`：同格式的 厄米共轭算符，后缀 `_hc`，适用于含 anti-b 的方向。
- `Hamiltonian_catalog.txt`：哈密顿量名称到算符文件、条目和 q 绑定的目录。
- `weak_parameters.json` 保存费米常数、CKM 中央值和四夸克 Wilson 演化方案的引用。
- `Wilson_historical_reference.json`：1995 年完整参考表；不是运行默认参数。

## 可引用的名称

| 名称 | 重夸克方向 | q |
|---|---|---|
| H_b_to_d | b | d |
| H_b_to_s | b | s |
| H_anti_b_to_anti_d | anti-b | d |
| H_anti_b_to_anti_s | anti-b | s |

规划原有字段可表达为：

```yaml
interaction:
  kind: hamiltonian
  names:
    - H_anti_b_to_anti_d
```

这是预期的名称查询约定；当前只安装数据，旧准备器尚未接入目录读取与 operator 字符串解析，不能声称上述 YAML 已可执行。
B0=d anti-b 对应 anti-b 方向；Bbar0=b anti-d 对应 b 方向。不同物理通道必须同时核对初末态、味道与算符。

## 归一化及表达式约定

每项系数是 `factor * ckm * wilson`；哈密顿量是目录中各项之和。GF/sqrt(2) 已在每条记录中，企鹅负号已在 ckm 中；禁止再乘一次。
GA[mu] 与 GA_lower[mu] 的 Lorentz 指标收缩。V±A 使用 gamma_mu*(1±gamma5)，没有 1/2。
alpha/beta 为颜色哑指标；q 是跃迁末味 d/s，f 是企鹅求和味。五味求和为 u,d,s,c,b；e[f] 是以正电子电荷为单位的夸克电荷，u/c=2/3，d/s/b=-1/3。
电弱企鹅的 (3/2)*e[f] 只计入算符一次；Q7–Q10 不是偶极算符 Q7gamma/Q8g。
operator 保存有序双线性公式，但尚未编译为现有后端接受的 AST/顶点规则。

## 来源及电荷共轭

BBL：Buchalla, Buras, Lautenbacher，Weak Decays Beyond Leading Logarithms，hep-ph/9512380v1。
原文 heffps 的 eq:dB1basis 与 heffpew 的 eq:dB1:1010basis 采用含 bar b 的方向，CKM=conjugate(Vpb)*Vpq；本库 Hamiltonian.txt 为其厄米共轭，以匹配用户原始文件。
Hamiltonian_hc.txt 从完整条目厄米共轭恢复原文方向，显式 conjugate(Ci)。本库基础 b 方向的 Ci 按通常实 Wilson 系数约定；若使用超出此约定的复系数，应重新绑定整体共轭关系。
厄米共轭后采用可交换的偶费米双线性顺序，并作颜色哑指标重命名；未执行四维 Fierz 变换来交换算符编号。
用户初始 DOI 10.1103/PhysRevD.76.074018 未独立复核，不作为本库已核验来源。

## 数值和范围

独立智能体按所选哈密顿量绑定费米常数、CKM 和库中已有的 Wilson 演化方案。历史参考表 C7–C10 存储 Ci/alpha_em，使用时须按记载的归一化和方案转换。
最初版本仅含 Delta C=0 四夸克项；下文扩展现已补入带电流、dipole、轻子项。四夸克 C1—C10 的分段数值演化现由工具内 numeric_evaluate/wilson 提供。
数据整理及结构核对不是振幅验证；没有修改旧工具入口或准备器。


## 扩展的 b 衰变类别（本次新增）

四夸克带电流补齐 b→c anti-u q 和 b→u anti-c q（q=d,s）以及共轭方向；半轻子 b→u/c l anti-nu（l=e,mu,tau）；FCNC 电磁/色磁偶极、带电轻子和中微子对。纯轻子 B+/- 湮灭使用带电流半轻子算符的相应强子矩阵元。
目录名称显式带 CC_cu、CC_uc、lnu、radiative、ll、nunu 后缀。原四个名称保持不变。

O7gamma/O8g 与原 O7/O8 分开命名；O9V/O10A 与四夸克 O9/O10 分开。BBL 偶极采用 e/(8*pi^2)、gs/(8*pi^2) 和 (1+gamma5)，哈密顿量 GF/sqrt(2)；不能再乘现代 -4GF 的归一化。
Sigma[mu,nu]=i[gamma^mu,gamma^nu]/2；F_lower 与 G_lower 为场强，色磁算符也包含非阿贝尔场强的多胶子项。偶极共轭的手征 (1+gamma5) 变成 (1-gamma5)，不是只交换夸克名称。
O9V/O10A 定义不在算符里放 alpha_em/(4*pi)；电磁归一化属于 BBL C9V/C10A，不能套用其他基底的同名数值。

radiative/ll 目录保留完整 lambda_u/lambda_c 四夸克项，并与 -lambda_t 的企鹅、偶极、半轻子算符组合；这是由原文不同章节组合得到的 full-CKM 库约定，不是照搬原文忽略 lambda_u 的简化式。尤其 b→d 不能沿用该忽略。四夸克贡献到 gamma/ll 仍需电磁插入和非局域矩阵元，库条目不代替它们。
O_nunu 使用原文 X(xt) 的顶夸克主导式。O_ll_Y 是原文 Y(xt) 给出的纯轻子短程替代表达，不能再加到包含 O10A 的 ll 哈密顿量中以免重复计数。X/Y 随采用的微扰处方定义，尚无数值默认值。
CC 中 d→s、u↔c 及轻子 e→mu/tau 扩展明确属于由 SM 味道结构推得的推广。半轻子树算符来自 SM W 匹配，并非原文逐字摘录；条目 source 字段保留原文出处。

### 覆盖边界必须如实保留

该库覆盖标准模型 leading-power/leading weak-order、低能 Delta B=1 b→u/c 或 b→d/s 的主要衰变哈密顿量类别，并非任意精度的“所有算符”。BBL 偶极忽略轻末夸克质量翻转项；没有加入高维算符、额外软光子/弱高阶修正、Higgs 诱导的微小标量项、BSM 标量/张量/右手流或轻子味破坏项。中微子式采用 top-dominant 近似。Delta B=2 混合不属于一次 b 衰变，未混入目录。重子或多体末态使用相同底层哈密顿量，仍需独立的强子化与矩阵元。
本次只是补数据，工具对玻色子/轻子端口和 Hamiltonian 字符串解析仍未接入；不能将目录覆盖称为计算后端全支持。


## 数值输入状态

算符文件保留符号 CKM 乘积、共轭和 Wilson 系数。独立 agent 从 `Hamiltonian_catalog.txt` 的 `weak_parameters` 读取绑定，再从 `weak_parameters.json` 取得费米常数、CKM 中央值和四夸克演化方案。每套弱有效哈密顿量有自己的 `constants: ["GF"]` 引用。CKM 采用 P2_BtoPPll_v3 式 (3.6) 的中央值，与已归档的计算一致。各哈密顿量只绑定实际算符用到的 CKM 元素。其他质量、电磁参数和没有运行处方的短程系数仍需要有来源的输入。`Wilson_historical_reference.json` 保留固定尺度的历史参考值。


## Wilson TXT 表

`Wilson_values_evolution.txt` 保留固定尺度历史表、LO nf=5 QCD 演化公式及偶极转换；该 TXT 不作为运行默认输入。

实际四夸克 C1—C10 演化位于 `../../tools/numeric_evaluate/wilson/`：X-amplitude 已计入 Ci，X-resummation 将其绑定为 Ci(t_g)，X-numerical 使用原 B2pik 的 t>4.8 五味/t≤4.8 四味程序逐点求值。profile.json 记录固定匹配输入、边界、来源及约1.1e-4的原阈值衔接误差。C7—C10 已含电磁因子，不能再乘 alpha_em；不能将四夸克 C7/C8 用作偶极 C7gamma/C8G。完整 NLO/QED 及其余扇区仍需相应程序。
