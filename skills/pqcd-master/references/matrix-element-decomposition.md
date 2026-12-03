# 矩阵元及其分解：统一规划规则

先确定所求矩阵元，再确定如何表示它。形状因子、S/P 波振幅、螺旋度振幅都是在明确基底和归一化下定义的系数名称，不是互斥的工具模式。沿用原 plan_template.yaml 和五步计算程序；strategy_reduction 生成策略，不增加计划字段或物理计算阶段。

## 物理对象与系数约定

统一写作 M = <f|X|i>，需要时再写 M = sum_a c_a B_a。X 从原 interaction.kind: operator/hamiltonian 和库名称绑定；外态从原 process/kinematics 绑定。不能因输出名称叫 F 或 A 就改变算符、外态、弱系数或相位。

- <X|J_Gamma|B> 的 Lorentz 系数通常称跃迁形状因子；<PP|J_Gamma|0> 的类时形状因子和它不是同一对象；双介子 DA 中已有的线形和归一化只计一次。
- <f|O_i|i>、<f|H_eff|i> 均使用同一矩阵元及分解结构。完整弱振幅需要所选哈密顿量、规定微扰阶与全部贡献的相干和。逐图系数或选定算符贡献不能标作完整振幅。
- plan.task.matrix_element.definition 明确书写上述对象；coefficient_policy: library 保留库中的 factor/ckm/wilson，unit 只去除这三个外部权重。算符定义内部的 3/2 e_q、偶极 e/(8 pi^2) m_b、gs、手征结构等总是保留。
- insertion_factor: '1' 表示矩阵元；'-I' 表示既定的振幅插入约定。不能因是否分解自动改变相位。原 vector_current/tensor_current 规则只支持 '1'；另有外部耦合或相位时要明确定义完整过程，不自动添加。
- kinematic_variables 可记录 q2、s12 等独立变量的物理定义；它是说明数据，实际动量及可执行替换仍必须由 kinematics/策略给出。所需数值点或范围由用户明确选择或授权，不能从其他通道、示例或库配置自动继承。

原 task.description.observable 保留为任务说明，不用解析自然语言决定算法。所有规划必须显式给 matrix_element 约定；缺失时报告输入不完整，不自动推断物理对象或相位。

## 程序生成的策略与分解

原策略两项改用 matrix_element_definitions 和 extraction_method：两项 null 表示保留矩阵元；填写两项表示提取给定基底的系数。output.items 使用 amplitude（矩阵元）、coefficients（分解系数）、convolution_formula、numerical_result；这些是产物选择，不是物理对象分类。

每条定义保留 interaction、current、matrix_element、decomposition、conventions、basis、coefficients；结果映射用 observables。current 的 vector/tensor/matrix/scalar 表示代数形状。matrix_element 与 plan.task.matrix_element.definition 一致；不同插入可以共用带 Gamma 等参数的整体定义，并用 interaction 确定具体插入。定义中的文字不自动生成额外动力学条件。

独立 agent 不手写上述条目。纯流根据实际投影调用内置形状因子定义，默认提取对应完整组；主动指定子集时按真实用户选择处理。弱哈密顿量/四夸克算符保留完整振幅，程序生成的两个分解字段为 null。pQCD 约化政策与形状因子抽取独立，由程序固定开启并在有实际图后判断适用性。

定义和执行方法未内置时应报告需补充程序定义；下面的多体与分波说明供理解物理边界，不能据此让模型临时填写另一套策略冒充已接通的执行器。

仅接受上述统一名称；原来的 form_factor_definitions/form_factors 与 output.items: form_factor 不再接受。

## 外态自旋决定可用基底

- 0 -> 0+0 的真正两体衰变只有相对 L=0。例如 B0 -> pi+ pi- 不能添加独立 P 波系数。
- 1/2 -> 1/2+0 可写 bar u_f (A+B gamma5) u_i，再根据明确的能量、质量、旋量归一化转换为 S/P 波。A/B 与物理 S/P 并非自动相等。
- 含矢量外态或更多自旋时，先确定总角动量耦合及允许的 helicity，再建立协变基或螺旋度基。代数 backend=helicity 只是显式矩阵运算，不等于完成物理螺旋度投影。
- B -> (pi pi)_S/P 是流插入到双介子子系统的跃迁：S/P 是 pion 对内部角动量，不是 B0 -> pi+ pi- 真正两体衰变的相对轨道分波。pair 的 L/T 投影是同一外态的分量。

## 多体运动学及分波

无自旋 1 -> 3 振幅可写 A(s12,s13)，s12+s13+s23=M^2+sum m_i^2。选择 12 配对，在固定 s12 下，以该对子静止系的明确螺旋角 z=cos(theta12) 定义

A(s12,z)=sum_l (2l+1) a_l(s12) P_l(z),
a_l(s12)=1/2 integral[-1,1] dz P_l(z) A(s12,z).

这里 a_l 是该定义下的分波振幅；不同文献可能采用不同的 (2l+1)、动量屏障因子和相位。阈值处角度或基底可退化，先保留一般运动学再取极限。固定 pair 质量不意味着固定角度；单一角点的标量值不能分离多个分波。

含自旋的三体/四体使用所选耦合方案的 Wigner D/d、螺旋度或协变张量，必须定义轴向、角度、相位和归一化；四体的双对子方案还包含两对子质量、各螺旋角和衰变面夹角。不要把无自旋三体 Legendre 公式原样套到全部过程。

配对/准两体近似属于物理假设，记录子系统、保留分波、能区、共振/非共振项、交叉道贡献及相干求和、相同粒子对称化。双介子 LCDA 描述特定区域内的子系统，并非任意多体运动学的全局替代。不同配对的等价表达不能重复计入；共振线形已在 DA 中时不再额外乘相同传播子。

## 方法与实际能力

- decomposition_type: covariant（默认）：已有 vector Gram、单基 tensor 收缩、显式 scalar/matrix component_solve；按同一条件检查全部分量重构。
- decomposition_type: partial_wave：必须给 angular_variables 的定义和 angular_projection 方法；配对/归一化在 conventions 及可选 pairing 等说明中写清。当前没有接通通用角积分执行器，第四工具处理该运算时说明缺口并保留前面产物；准备阶段不按通道预先禁用工具。不能用 component_solve 或单角点拟合冒充角分波提取。用户要求列为[未完成事项](unfinished.md)。
- decomposition_type: helicity：helicity_projection 表示真实外态螺旋度投影需求，当前通用执行器未接入，按能力明确停止。显式矩阵基底的协变系数仍可用 covariant 路径；给它们改名不等于物理 helicity 已投影。

通用多末态第四步已统一执行协变系数提取、Fourier、外态演化及卷积组装；数值编译由第五工具根据实际积分、数值定义和函数实现判断。普通嵌套积分及单纯形域可映射为高维单位超立方体，缺少数值模型、参数或特殊函数实现时准确报告具体缺项。工具各自只负责本步，不重算上游物理；本步基底重构是系数提取自身的检查。
