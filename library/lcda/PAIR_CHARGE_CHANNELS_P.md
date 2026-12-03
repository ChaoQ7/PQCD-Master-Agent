# 具体电荷态的双介子 P 波 LCDA

Kpi 的 I=1/2 约化模型新增八组有序末态，每组 L/T。CG 直接乘在 LCDA_2M_P.cq 的 projector normalization 中，对全部 twist 一次生效。NLCDA_2M_P.cq 的标量公式和参数保持，不再乘一次。PAIR_CHARGE_CHANNELS_P.cq 记录完整表、选择的外态相位与参考归一化。

| 条目根名 | 有序末态 | 相对约化态系数 |
|---|---|---|
| kplus_piminus | K+ pi- | sqrt(2/3) |
| kzero_pi0 | K0 pi0 | -1/sqrt(3) |
| kplus_pi0 | K+ pi0 | 1/sqrt(3) |
| kzero_piplus | K0 pi+ | -sqrt(2/3) |
| kminus_piplus | K- pi+ | sqrt(2/3) |
| kbarzero_pi0 | Kbar0 pi0 | -1/sqrt(3) |
| kminus_pi0 | K- pi0 | 1/sqrt(3) |
| kbarzero_piminus | Kbar0 pi- | -sqrt(2/3) |

实际名加 _P_L 或 _P_T。p1 永远属于 K，p2 属于 pi；分数 z 与介子分数 zeta 独立。表中符号定义本组外态相位，不是由宽度比例测得；共轭通道使用相同实系数。如果匹配其他文献的相位，须整套匹配。质量仍须按具体末态输入，不从通道名自动替换质量。

这些 Kpi 条目要求传入未含电荷 CG 的 I=1/2 约化时间样形状因子；若传入具体电荷通道形状因子，则不可使用这套含 CG 投影。a1 来源味道转换与CG独立。具体Kpi条目通过 numerical_conversion 调用 source_moments.py：s anti-u/d 保持来源奇数矩，u/d anti-s 将来源奇数矩变号；偶数矩保持。原始CQ存+0.45/+0.61，每次第五工具读取时生成新副本；参数覆盖先作用于原始来源参数。随后原有绑定独立对完整DA执行z或1-z代入。

原始 pipi/kpi/kk 六个参考记录保持不变。另新增 piplus_piminus_P_L/T ，系数为1；kplus_kminus_P_L/T按下述修订在整体投影包含1/sqrt(2)。其他 pipi、kk 电荷通道未在此表生成：它们的源流味权重、共振同位旋及原始形状因子归一化尚需单独匹配；不能只凭“是双介子”套 Kpi 的 1/3 或 2/3。

维护入口：tools/generate_pair_channels.py。运行时无新增工具接口；第五工具复用已有 source_moments.py 入口，CG 已在 CQ 投影中。n_pair 仍按原模型定义外部应用一次，不等于 CG 系数。

## 2026-11-20：K+K-系数修订

按用户确认的FFs_center.py约定，kplus_kminus_P_L/T的整体投影乘1/sqrt(2)，覆盖所有twist，只应用一次；源形状因子不得再含该电荷系数，n_pair仍独立。通用kk_P_L/T保持原样，其他KK通道不据此推断。此前本文件关于K+K-系数1及沿用物理参考的说明已由本段取代。标量DA、来源参数、Kpi变号、pi+pi-系数均保持。旧结果不自动更新；使用具体电荷条目的计算应重新生成程序。
