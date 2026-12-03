# 费曼图标准格式：外态、顶点、连通

默认外置图文件为 `feynman.cxz`，采用 UTF-8 YAML 文本；全部图保存在这个文件中，
用 `---` 分隔。每张图的文档顶层严格只有 `states`、`vertices`、`rules`。
也兼容原有单图 YAML 或等价 JSON。
不包含 `unresolved`、复核信息、显式颜色、传播子清单或旧的 `edges`。
配套 `feynman.inputs.json` 保存实例编号、各图在 CXZ 中的文档序号（从 0 起）、
过程定义、物理配置和 LCDA 文件引用；它是输入清单，不是第四个图部分。
后续程序只需指定 `feynman.cxz`，自动读取同目录的输入清单与外置物理定义。
外置 LCDA 为 `feynman.lcda.cq`，内容采用 JSON 外态数组和 Python 表达式；
同一 twist 的各加项放在数组中。旧 LCDA JSON 文件不再接受。
移动文件时需连同配套文件移动；仅过程输入生成的图可以绘制，生成振幅还需完整物理输入。

`F` 表示费米流离开节点的端点，`ΔF` 表示费米流进入节点的端点；外态端点也用这个
方向约定。`B` 是玻色子端点。撇号保留为组分名称的一部分。费米流箭头不属于顶点。
端点名称全图唯一，每个端点必须恰好连接一次；不能用动量标签充当端点名称。

外态使用 `id: initial / final1`，组分直接保存端点数组。
`structure` 的有序语法为 `F * φ_i * ΔF` 或 `F' * φ_f * ΔF'`，读取时解析并校验一次。
`φ_i/φ_f` 绑定到本外态的 `lcda` 投影器 ID，投影器从外置 LCDA 文件读取。
此语法对应当前已实现的双部分子 LCDA 场序；其他组合不能仅改字符串就宣称支持。

顶点组分用 `ports` 保存端点数组。`rule_id` 明确注册费曼规则；不能根据 `SC1` 等
实例名称猜测规则。`quark_gluon` 的 `coupling` 为 `g_s`；单流形状因子中的
`vector_current / tensor_current` 为 `1`，不是有效四费米顶点的 `G_F/sqrt(2)`。
`g_s` 是耦合角色名，具体符号绑定在过程定义中；完整相位与颜色由固定规则提供。

`rules` 每项只有 `lhs`、`rhs` 和 `status: active`，两端连到同一条线；交换 lhs/rhs
不改变图，方向由端点的 F/ΔF 组分确定。固定程序沿连接追踪主动线和旁观者线，
生成内部传播子、Dirac/颜色指标并从守恒关系求解动量，随后生成振幅或绘图。

```yaml
states:
  - id: initial
    components:
      F: [a_i]
      ΔF: [b_i]
      B: []
    structure: "F * φ_i * ΔF"
    lcda: B
  - id: final1
    components:
      F': [a_f]
      ΔF': [b_f]
      B': []
    structure: "F' * φ_f * ΔF'"
    lcda: K
vertices:
  - id: SC1
    components:
      F': {ports: [a_s]}
      ΔF': {ports: [b_s]}
      B': {ports: [c_s]}
    rule_id: quark_gluon
    coupling: g_s
  - id: J
    components:
      F: {ports: [a_J]}
      ΔF: {ports: [b_J]}
      B: {ports: []}
    rule_id: vector_current
    coupling: 1
  - id: SC2
    components:
      F': {ports: [a_c]}
      ΔF': {ports: [b_c]}
      B': {ports: [c_c]}
    rule_id: quark_gluon
    coupling: g_s
rules:
  - {lhs: b_i, rhs: a_s, status: active}
  - {lhs: b_s, rhs: a_J, status: active}
  - {lhs: b_J, rhs: a_f, status: active}
  - {lhs: a_i, rhs: b_c, status: active}
  - {lhs: a_c, rhs: b_f, status: active}
  - {lhs: c_s, rhs: c_c, status: active}
```

上例仅演示 CXZ 的端点连接表示。实际图集合由原规划 YAML 的初末态、相互作用及微扰阶数确定，不限制为 B→K 或双线性流。

## 统一画图入口

准备原 `plan.yaml` 和 `strategy.yaml` 后调用 `X-diagram(run_id)`。需要命令行时，使用同包的通用桥接入口：

```sh
python PLUGIN/codex/tools.py prepare /绝对路径/plan.yaml --strategy /绝对路径/strategy.yaml --analytic-only
python PLUGIN/codex/tools.py step RUN_ID X-diagram
```

`PLUGIN` 为实际插件根目录，`RUN_ID` 使用准备结果。只画图时在原计划中声明 `output.items: [diagrams]`。

输出 `feynman.cxz`、图集清单及统一 `feynman.pdf`。后续工具读取保存的图，不重新枚举替换连接。

LCDA 投影器可显式提供如下 `color`（只存在于 LCDA 文件中）：

```yaml
color:
  group: SU3
  ports: {F: i, ΔF: j}
  tensor: {op: Delta, args: [i, j]}
  normalization: "1"
```

当前颜色后端支持 SU(3) 色单态双部分子投影。旧 LCDA 没有 `color` 时沿用已注册的
色单态默认值；显式颜色归一化参与计算，不能把已有投影归一化再次计入这里。
不支持的颜色张量会报错，不会忽略。完整 LCDA 的 matrix、amplitude、normalization
定义均保留在外部文件中；生成器不为未知强子编造模型。
