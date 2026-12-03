# 通用计划的共享检查

独立版沿用 `tools/planning_validation.py` 的共享结构、数学和库绑定检查，并核对程序内置的默认形状因子组。检查对象是实际结构化输入；模型描述、审查结论和历史数值不能覆盖程序失败。

## 任务与库模型分开

实际物理态用价部分子、味道叠加及相对权重确定；LCDA 名称只是模型引用。独立宿主从用户原文和真实问答冻结 `task_contract`，不采信草稿自称的选择。插件可以在 `pqcd_validate` / `pqcd_prepare` 传同格式契约：

```yaml
process:
  initial: {name: <physical_name>, constituents: [<flavor>, <flavor>]}
  finals:
    - {id: final1, name: <physical_name>, constituents: [<flavor>, <flavor>]}
observables: [<user_explicitly_requested_subset>] # 可选；未指定时按内置流定义的完整组计算
q2_points_GeV2: [<selected_point>]
```

独立版的公开计划使用标准名称。混合态的组分由目录写入内部计划，名称缺项时先补目录。上例是供检查器使用的宿主契约。显式子集只来自真实用户，默认形状因子组由程序确定。外态质量近似和覆盖来自实际用户选择或已授权的默认政策。

## 结构与数值入口

下面展示检查器读取的内部格式。独立版公开计划只提交当前所需的约束和数值输入，标准初态质量约束由宿主补齐。字段名、类型、状态/动量 ID、图阶数和策略结构均受检查。

```yaml
kinematics:
  constraints:
    mass_squared: {initial: <mass_squared>, final1: <mass_squared>}
    q2: <selected_point>
output:
  numeric_parameters:
    q2_GeV2: <selected_point>
    symbols: {<symbol>: <value>}
```

`constraints` 会与实际动量比较；它不是质量来源证明。外态质量角色由实际数值模型的参数角色元数据提供，数值来自所选库记录；模型不能编一个质量并把约束也改成同值来自证。未定义质量角色时需要明确来源，不猜共振峰质量就是外态质量。质量为零的外态近似与形状因子定义中的物理质量分开。

单次计划绑定一个点。扫描必须逐点生成、验证并运行，不能把一个 `q2_points_GeV2` 列表当成已完成扫描。

## 实际数学检查

- 所有强子总动量由部分子求和，且不依赖内部积分变量。
- `fraction` 与选定线在实际光锥定义方向的比例一致，两个横向坐标也须一致。plus/minus 方向使用同一规则。
- 计算实际 p²、p′²、q²，与约束及用户冻结点比较。数值任务的必要符号未定会失败；解析任务可保留明确条件。
- 显式参考矢量按实际坐标验证 n²=v²=0、n·v=1 和方向。方向可由总动量唯一确定，也可显式绑定合法参考对。
- 基底使用真实向量求秩，实际数值点也检查退化；q=p−p′ 时不能把三者当独立基。标量不变量用 SP 或已绑定标量，不能写向量 `p**2` 冒充标量。
- 场槽和 DA 参数使用实际 LCDA 绑定器；相互作用流与图预检依据实际规则、部分子、顶点和耦合幂次，不使用通道放行名单。

检查报告标出 `pass`、`fail`、条件或未检查项及证据。基底重构通过不能证明物理形状因子的命名、整体相位或归一化定义正确；规划者和独立审查仍须核对这些推导。

## 宿主入口

独立版：`lookup_library` 按名称返回模型；`search_reference` 定位规范/源码；`solve_kinematics` 返回符号两体运动学分量，质量/q²的数值仅放参数入口；`numeric_check` 单独回代检验，不能把其中的小数分量写死进规划；`save_plan_draft` 只接收 plan object，宿主调用 strategy_reduction 生成 strategy 后保存两份 YAML，先作共享检查再独立审查。`run_calculation` 使用已冻结的草稿。

插件版：`pqcd_validate` 返回相同的程序报告；`pqcd_prepare` 在冻结输入前强制执行相同检查。计算五步的物理程序和 LCDA 不由这个规划检查改写。

没有用户手选的 observables 时，数值检查器会核对策略是否精确等于内置程序生成的默认组；只有这个条件成立才不要求补选形状因子。实际过程和数值 q² 仍需来自真实用户输入，显式子集仍作严格一致性检查。
