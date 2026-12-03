# 振幅工具的 Python 交接

主执行链在第 2–4 步使用工具自动生成的 Python 文件：

- `X-amplitude`：写入 `exec/amplitudes.py`。
- `X-simplify`：输入原 `plan.yaml` 和第二步的 `amplitudes.py`，直接收缩其中的逐图张量，在同一符号引擎内化简，写入 `exec/amplitudes.simplified.py`。
- `X-resummation`（Fourier、Sudakov 与卷积组装）：读取已化简表达式和传播子分母，完成本阶段的投影、Fourier 与演化组装；不复核上游振幅。

这些是计算工具生成的符号构造代码，不是 LLM 编写的计算脚本。加载器要求文件位于 runs 中，并与已有 execution.json 的 artifact_hashes 中的摘要匹配。直接格式执行模块构造符号对象；第三步共享格式按索引分块构造本次所需对象。两阶段符号引擎必须一致。

第二步的 Python 直接导出 AMPLITUDES、SYMBOLIC_AMPLITUDES、LCDA_EXPANSIONS、KINEMATICS、INTEGRATION_MEASURE 和 CONVOLUTIONS，不再生成 PAYLOAD／OBJECTS 封装或配套 amplitudes.json。第三步验证规划 YAML 与振幅的内容绑定，不重新读取 CXZ、图清单或库文件；execution.json 仅供运行管理和文件校验。第三步也直接导出 AMPLITUDES（逐图计算表达式）、DENOMINATORS（逐图传播子分母）与 GRAPH_RECORDS（逐图表达式展示和推导记录），不再写 PAYLOAD／OBJECTS，也不生成 amplitudes.simplified.json。第四步直接加载这些计算对象，旧文件由加载器兼容读取。第四步输出 sudakov.py，直接导出 CONVOLUTIONS、LCDA_COMPONENTS、TOTALS、FOURIER_KERNELS、HARD_SCALES、EVOLUTION_FACTORS 和 INTEGRATION_LIMITS；GRAPH_RECORDS 保留完整逐图记录，CALCULATION 与 NUMERICAL 保留约定和数值配置。数学字段为 SymPy 对象，文件仅依赖 SymPy，两种计算引擎均可导出；导入不求值积分，不生成配套 sudakov.json。第五步直接读取 Python 进行 C++ 转换，公式快照使用 stage_four.py，重新生成入口同样直接读取 Python。旧振幅文件加载接口保留；缺少 KINEMATICS 的旧原始振幅需重新生成。

第二步仍自动生成 amplitudes.note.tex。TeX 不作为第三步计算输入；任务停在第二步时，AI 仍必须按 SKILL.md 对照规划和图集审阅修订、编译并检查 PDF，再交付。

C++计算路径在计算传播子前先展开四动量各分量，避免非规范嵌套展开表达式；生成的 Python 使用显式符号和精确整数构造，避免通过异常的 args 路径丢失分数系数。

## 计算接口名称

- C++计算：原 native 接口，使用 SymEngine 和 FLINT。
- Python计算：原 SymPy 接口。

上述是展示名称；内部配置值 native、sympy 保留以兼容现有调用。

独立代数入口 pqcd_algebra 允许 AI 直接编写代码调用现有代数包，无需衰变流程。关联运行时可用 LoadAmplitudes() 读取上述文件；独立运算不推进五步状态。

第三步的标准共享格式为 `pqcd.simplified_amplitudes.python.v3`：一个 Python 文件内保存公共 `HARD_TENSORS` 与逐图 `GRAPH_REFERENCES`，公共硬张量只写一次。原逐图导出名仍可按图读取；读取时仅恢复权重与线性组合，不重新收缩。母程序和 TeX 按公共张量/图分批写出，释放已写出的收缩和渲染缓存。对整个读取映射作有意修改前，先显式物化为字典。第四步对外入口不变。详细定义见 [工具接口](../../skills/pqcd-master/references/tool-interfaces.md)。
