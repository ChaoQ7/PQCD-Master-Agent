# 双介子 S 波电荷与归一化

与 P 波相同，电荷系数保存在 PAIR_CHARGE_CHANNELS_S.cq，并已计入 LCDA_2M_S.cq 的整体 normalization。NLCDA_2M_S.cq 不重复乘 CG。

| 条目根名 | 末态 | CG |
|---|---|---|
| kplus_piminus | K+ pi- | Sqrt(2/3) |
| kzero_pi0 | K0 pi0 | -1/Sqrt(3) |
| kplus_pi0 | K+ pi0 | 1/Sqrt(3) |
| kzero_piplus | K0 pi+ | -Sqrt(2/3) |
| kminus_piplus | K- pi+ | Sqrt(2/3) |
| kbarzero_pi0 | Kbar0 pi0 | -1/Sqrt(3) |
| kminus_pi0 | K- pi0 | 1/Sqrt(3) |
| kbarzero_piminus | Kbar0 pi- | -Sqrt(2/3) |

实际名称加 _S，Kpi 使用未含 CG 的 I=1/2 LASS 输入。π+π-、K+K-使用各自物理参考线形，附加系数为 1；S 波 KK 不使用 P 波 phi 的 1/Sqrt(2)。

f980 的完整味道组合及单味分量另见 S_WAVE_CONVENTIONS.cq；味道权重通过原 YAML 的 flavor_components 在振幅中计入一次，不放进 DA。z 属于夸克，t=2*z-1，S 波不调用 P 波 source_moments.py。定义和模型来源见 S_WAVE_LCDA.md。
