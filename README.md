# PQCD 独立智能体 1.1.5 — macOS 更新包（2026-12-03）

本包从当前正在使用的独立智能体目录完整打包，包含截至打包时已落盘的修改；版本号仍为 1.1.5，构建日期为 2026-12-03。本包同步本地源码中新增的积分后取模显示、复用已完成结果以及相关提示词和测试；物理计算内核与本地源码保持一致，不合入文献对照测试中的实验性改动。

解压到希望保留的目录。新机器先双击 `install.command` 配置依赖；已配置环境的本机可直接双击 `start.command`。模型配置：将 `.env.example` 复制为 `.env` 并填写自己的服务地址、模型名和密钥；原目录已有 `.env` 时可自行复制到新目录。本包不包含个人密钥、会话或缓存。现有运行数据默认继续使用 `~/PQCD_Master_Data`。

本次验证范围见 `validation/packaging_20261203.json`；安装时仍需网络下载依赖。macOS 安装入口支持 Apple Silicon 和 Intel。程序内保留既有 Windows 适配代码，但本次交付与验证面向 macOS。


只有一个计算流程：提出任务 → 逐项确认物理条件 → 生成物理计划 → calculation 约化补齐固定字段 → 策略约化工具生成策略 → 独立审查（AI B，另一份提示词与干净上下文）→ 按意见修改并复审 → 程序连续执行完整五步 → 输出全部中间结果和最终数值。

macOS 运行 install.command 配置依赖，再运行 start.command；Windows 对应 install.cmd 和 start.cmd。已有专用环境可复用。将 .env.example 复制为 .env 并填写自己的模型服务信息和密钥，配置仅供本机使用。

启动后输入计算要求。先确认实际初末态和物理过程，再只补缺少的数值点、代数引擎、Dirac 模式及非默认物理输入。形状因子默认由初末态及流自动确定，不再询问组合、定义或抽取方式；用户主动指定子集时沿用；每轮只问一项，已明确的选择不重复询问。完整数值交付已经确定，不再选择其他执行模式。

请求只给形状因子的绝对值时，终端结果表显示复数积分结果的模。完成后也可输入“给我绝对值”直接显示已有结果。

## 从初末态自动选择哈密顿量

公开 plan 的 task.calculation_type 必填且仅允许 form_factor 或 amplitude。程序直接按这个字段选择形状因子/衰变振幅路径，同一净味道变化不再作为二者的判定依据。粒子信息只填写 resources/planning/PARTICLES.md 的标准初末态名称，不填写夸克组分、味道变化、流或哈密顿量。其他运动学和数值输入仍保留；动量槽顺序见标准表。

公开 YAML 只接受计算程序实际使用的输入。task 仅含 calculation_type 和 process；不再填写 name、description、observable 或 task_mode。初末态路径为 task.process；`calculation.loops` 指定圈数，当前支持树级 `0`。程序根据实际算符和连通部分子图填入最低 `gs_power`。完整五步输出由程序固定，不填写 output.items；需要绑定数值时才添加 output.numeric_parameters。用户目标保留在对话和宿主任务记录，BR/CPV 等文字标签不会自动执行物理后处理。内部旧工具所需的兼容字段由程序生成。

固定约定集中在 `tools/calculation_reduction.py`：光锥坐标、[plus, minus, x, y] 顺序、初态静止系及内部标签、矩阵元归一化和输出项。公开 YAML 不填 coordinates/component_order，也无需空 vectors: []。初态总动量统一为 `(M/Sqrt(2), M/Sqrt(2), 0, 0)`，M 来自实际所选外态质量或用户明确覆盖值；介子和重子共用同一规则。工具核验部分子动量求和，恰好缺一条初态分量时按守恒补齐，其余物理分配保留输入。保存草稿自动调用，可用 `calculation_reduction` 预览；`calculation-reduction.json` 记录来源和核验结果。

形状因子的 q、可确定飞行方向的光锥参考对、类时且非零反冲处的纵向极化，以及由一个有序子动量和对子总动量确定的另一个子动量，也由 calculation_reduction 生成。公开 vectors 只保留独立物理分量，不再写生成公式或空列表。横向极化、未定对子内部运动及零反冲极化轴不会被猜测；约化记录会列出这些缺项。

粒子目录把标准粒子名映射到 LCDA 库条目。唯一条目时省略 `lcda`，只有多个投影时才需要选择。标准单重介子和单重重子的公开计划可省略整个初态运动学条目；calculation_reduction 自动生成一条或两条有独立积分坐标的轻旁观线，重夸克动量由守恒得到。默认初态总动量记为 `p_initial`，初态质量记为 `M_initial`。特殊初态可提供显式动量分配。

标准两体衰变也可省略两个末态的运动学条目。程序按 `task.process.finals` 列表顺序生成背对背的总动量、部分子动量和积分坐标，外态质量从库或已确认的质量近似读取。三体及以上需要明确给出末态运动学。选中的哈密顿量会提供费米常数、CKM 矩阵元和可用的 Wilson 演化处方，四夸克系数在各图的硬尺度求值。

程序按“标准名 → 组分 → N_f(final)-N_f(initial) → 过程类别 → 哈密顿量目录”生成内部计划。目录已有32套哈密顿量，selection 中记录净味道变化及非轻子/辐射/轻子类别。标准目录当前登记56个物理身份及别名，未登记粒子明确报告缺项，不伪装成另一个粒子。

例如 B0→pi+pi- 自动选 H_anti_b_to_anti_d，保留12个树/企鹅算符条目；Bbar0→D+pi- 自动选 H_b_to_d_CC_cu。强产生的夸克反夸克对净味道为零，不据末态某个味道删选算符。用户明确要求单算符贡献时保留这个要求。

physical-plan.draft.yaml 保存公开源，内部 plan.draft.yaml 和 strategy.draft.yaml 用于检查、审查及计算；flavor-selection.json 保存选择依据。resolve_process 可在计算前预览。匹配不到或不唯一时停止给出原因，不猜测哈密顿量；登记某类哈密顿量不等于该类所有后续计算都已经实现。

硬核默认在分子将卷积横动量取零，分母保留横动量。分子和分母均令 `m_u=m_d=m_s=0`，初态含 `b` 或 `anti_b` 时均以初强子质量替换硬核中的 `m_b`。只在另行指定可执行规则时填写 `calculation.approximations`。

## 策略约化工具

AI 只提交不含味道字段的公开 `plan`；程序生成的内部 `plan.yaml` 继续使用原五工具格式。程序调用
`tools/strategy_reduction.py`，根据实际初末态的库投影及插入的流/哈密顿量识别任务：

- 纯双线性流跃迁：调用内置的形状因子定义和抽取方式。当前包含赝标到赝标的
  Fplus/F0/FT，以及论文 P2_BtoPPll_v3 定义的 P 波双介子七项。
  真实用户主动指定子集时只保留该子集；否则由所选流确定对应的完整一组，不为组合另问一轮。
- 弱哈密顿量或四夸克算符：保留完整衰变振幅，不进行形状因子分解。
- 尚未内置的投影/流组合明确报错，不能由模型临时手写另一套抽取公式。

pQCD 的 `enabled` 和 `exchange_topologies` 固定为 true。X-amplitude 内原有约化程序
读取实际算符及 CXZ 图，按原判据决定哪些图可复用；未匹配图继续原计算。
这是既有标准 PP 拓扑约化处方，保留各图弱系数、味道权重和物理 LCDA，不额外乘二。

`strategy_reduction` 对话工具可预览结果；`save_plan_draft` 自动调用同一实现，
不接受模型提交 strategy。会话保存 `strategy.draft.yaml` 与 `strategy-reduction.json`，
审查后保存正式策略。策略、来源记录及用户任务均在计算前核对；程序更新后，未启动的
旧草稿须重新生成送审。已开始的旧运行仍按原冻结输入续接。

标准末态 `pipi_charged_P` 的七个约化形状因子只需给定 q²、双 pion 不变质量及线形所需输入。程序生成有序子动量、L/T 投影及角因子归一化，统一在代数点 ζ=0 求值。卷积只对 x1、x2、b1、b2 积分。q²=0 自动使用 F_0_prime、F_t_prime、F_0_T_prime 有限组合。定义及相位见 [两介子七形状因子](skills/pqcd-master/references/two-meson-seven-form-factors.md)。

## 计划 / 审查 / 修改（三角色）

三份提示词各自独立，不是同一段提示词反复使用：

| 角色 | 提示词 | 看到什么 | 产出 |
|---|---|---|---|
| AI A 计划 | `prompts/agent_plan.md`（+ 计算规范 SKILL.md） | 用户对话、库记录、原计划模板 | plan 草稿；strategy 由策略约化工具生成 |
| AI B 审查 | `prompts/agent_review.md` | 只有任务原文、两份 YAML、库记录摘要、绑定契约、程序检查报告、已确认选择；不含起草对话 | 严格 JSON：decision、findings、checks；核对物理定义、近似及归一化 |
| AI A 修改 | `prompts/agent_repair.md` | 审查意见（随草稿结果返回） | 逐条定位根因并改 YAML，再送审 |

审查输入包括原计划、程序生成的策略、策略来源记录、实际库及已确认用户条件。
AI A 只修改计划。若内置定义程序有错误，保留具体证据并停止，不让模型改写策略绕过问题。

送审前程序先跑一遍确定性检查 `spec_check.py`：YAML 结构契约（含 `matrix_element` 逐字一致、
`interaction` 一一对应、`output.items` 覆盖）、basis 名字闭包、twist 覆盖、
逐态库场槽 dry-run（含 C 共轭与相位回退）、`reference_vectors` 的光锥方向是否唯一、
以及符号都有数值时的 p²、p′²、q² 自洽与**基底 Gram 行列式**（为 0 即判 fail）。报告随 payload 交给 AI B；`spec_check.status=fail` 时
程序直接否决任何 `pass`。

`save_plan_draft` 在共享程序检查通过后同步触发 AI B 调用，审查结论写入会话目录的
`planning-review.json` 与 `planning-review.md`。只有 `decision=pass`、且提交的 YAML 与
受审版本逐字（sha256）一致时 `run_calculation` 才会启动；存在 blocking 项时程序直接拒绝。
审查默认复用计划模型；在 `.env` 填写 `OPENAI_REVIEW_*` 可换成另一个模型或服务，
`PQCD_REQUIRE_DISTINCT_REVIEW_MODEL=1` 可强制两者不同。

`run_calculation` 任何报错（准备失败或某步失败）都直接停止并打印错误，不会自动回到审查或重试；
要改 YAML 需要用户明确指示。

计划准备成功后，程序强制依次执行：费曼图、振幅、化简、Fourier/Sudakov 与卷积、数值积分。每步完成立即显示结果文件位置，并在运行目录的 results 文件夹保存对应完整记录；第五步输出数值及积分统计误差。某步失败立即停止，保留先前结果，不会跳过失败或伪造数值。

输入 /exit 可保存退出，/status 查看状态。需要续接时运行 start.command --resume 会话目录（Windows 使用 start.cmd）；未完成流水线自动从未完成步骤继续，成功步骤不重算。修改物理目标会创建新运行。程序不提供直接 YAML、仅规划、仅解析或仅生成程序入口。

所有实际计算文件保存在运行目录。results/01_X-diagram.json 至 results/05_X-numerical.json 是五步记录，results/calculation.json 是完整汇总。原始 PDF、Python、TeX、数值 JSON 和 C++ 积分程序按工具输出保留。数值误差是积分统计误差，未包含模型和理论不确定度。

环境和历史计算默认位于 PQCD_Master_Data，个人 .env 和已有结果不会被升级覆盖。模型请求使用你配置的服务；软件验证使用模拟服务，不代表物理独立验证。Windows 包仍需在 Windows 目标机器进行环境验收。
