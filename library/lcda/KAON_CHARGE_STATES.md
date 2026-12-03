# K/K* 数值源矩：仅第五步转换

物理态仍明确选择 K_minus、K_plus、K_zero、K_bar_zero；K* 对应 Kstar_{minus,plus,zero,bar_zero}_{L,T}。这些选择与原有部分子味道绑定、完整 DA 参数映射不变。旧通用条目仅供追溯。

每个数值 CQ 的 numerical_conversion 登记 enabled、固定 processor 标识、reference、target、moment_orders。parameters 存原始来源参考值，不存上次转换结果。source_moments.py 放在 LCDA 库内，由第五步数值读取器按固定白名单标识调用；CQ 不执行任意文件路径或命令。

第五步每次 select：读取原始 CQ → 深复制 → 按来源约定应用数值覆盖 → 若登记启用则调用 source_moments.py → 仅在副本中按真实目标味道改变奇数源矩 → Python 或 C++ 使用转换后的数值。禁用或未登记的条目直接读取。s anti_u、s anti_d 保持；u anti_s、d anti_s 奇数源矩反号，偶数源矩保持。

不修改原始 CQ，不改变辅助函数、DA 公式、分数、投影、场序及相位。每次从原始来源重新处理，不记转换次数或已转换状态，不采用已转换副本作为下次来源。导出数据库仍保存来源参数；已生成 C++ 函数包含本次计算数值。重新生成再次从来源副本转换，不累积变号。

前四步无需新增调用。x 或 1-x 的完整分数映射仍由已有绑定负责。参数覆盖使用来源参考约定，例如来源 a1=+a 对 K_plus 得到 -a。

来源方向沿用用户确认的 K-/K*-、s 夸克参考。2026-11-20 按用户提供的 ZIP 1.0.2／三个独立文件恢复单介子模型、数值和误差。K 来源 a1=+0.33±0.08 已按 t=2*x-1 对齐，source_alignment_factors 为空；不再沿用旧 −0.06 的预变号。四个 K 电荷态都存 +0.33，select 时按味道生成 ±0.33。cp、ct 不随味道变号。K* 数值与此次提供文件一致，转换机制不变。双介子文件未修改。

共同来源与生成维护仍由 sources/KAON_COMMON_SOURCE.cq、tools/generate_kaon_states.py 管理；维护生成的是原始来源参数的各物理态条目，真正目标奇数矩转换仅在第五步发生。
