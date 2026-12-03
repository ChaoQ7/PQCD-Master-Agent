# Wilson 演化

`running.hpp` 保存 RDLambda/PQCD资料/PQCD/B2pik/Bdecay5.0/wilson 的原始四夸克 C1—C10 公式和数值字面量，封装为 `pqcd_wilson::WilsonC(i,t)`。`profile.json` 记录完整参数与来源指纹。

- t>4.8 GeV：五味 Wilsonw；t≤4.8 GeV：以原表边界作四味 Wilsonb 演化，不冻结系数。
- 固定使用原程序的匹配输入和 alpha_em=1/132；电弱企鹅 C7—C10 已含电磁因子，不再乘一次 alpha_em。
- 此处 C7/C8 是四夸克电弱企鹅，不是 C7gamma/C8G；不替代其他算符、NLO 或完整 QED 演化。
- 保留原程序 aa≥1 处方、有限小数和阈值衔接误差；4.8 GeV 两侧最大绝对差约 1.1e-4。

X-amplitude 已计入库中的 GF/CKM/Ci。X-resummation 只将已有 Ci 替换为 WilsonC(i,t_g)，不增加第二份弱作用系数。X-numerical 逐积分点求值；Python 检查通过编译同一个头文件调用同一实现。导出的独立 C++ 程序携带此目录，不依赖 RDLambda 的绝对路径。

原 YAML 的 output.numeric_parameters 可选 wilson: {scheme: b2pik_lo_nf5_nf4}；省略时对实际存在的四夸克 Ci 使用此已记录处方。显式在 symbols 给出的 Ci 保持用户固定数值，unit 系数策略不引入 Wilson 因子。其他 Wilson 符号仍须有对应数值定义，不能套用这套四夸克演化。
