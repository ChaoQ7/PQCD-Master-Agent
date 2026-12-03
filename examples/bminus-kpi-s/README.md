# B− → (K−π0)S 输入与数值程序生成示例

使用独立的 `kminus_pi0_S` 条目、轴矢量流和原五工具接口。native/helicity 已验证从 prepare 到 numerical_program 生成。未执行积分，未定义或提取跃迁形状因子，不是参考数值结果。

z 属于 s 正夸克；本 YAML 的 x2 属于 anti_u，场序绑定自动使用 z=1−x2，不再改 B1/B3。CG=1/√3 已含于投影，不在 YAML 再乘。

n_s=(0,1,0,0)、v_s=(1,0,0,0) 采用 plus/minus/x/y 顺序；对子沿 minus 方向。omega=1.425 GeV 进入 S 波投影和线形。外态动量采用忽略 omega²/mB² 的领先幂运动学；需要有限质量运动学时应完整重写动量和物理分解，不能把此流程测试当作该精度的结果。

读取 plan.yaml/strategy.yaml，调用 pqcd_prepare(engine='native',algebra_backend='helicity',analytic_only=true)，再依次执行五工具。本例只请求 numerical_program，因此第五步不编译或运行积分。
