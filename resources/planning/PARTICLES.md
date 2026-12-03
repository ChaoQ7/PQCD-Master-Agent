# 独立 agent 标准粒子名称

公开计划的 `task.process` 使用本表的标准名称。别名由程序归一化。
AI 不在 plan 中填写 constituent、flavor_components、interaction 或 matrix_element；这些字段由程序生成。
显式 `partons` 按下表槽顺序填写 `momentum/components`。标准单重介子和重子可以省略初态运动学，程序按所选 LCDA 生成动量。只有目录给出多个 LCDA 候选时才需要选择投影。右栏是程序查库使用的记录名，可由多个电荷态共用。

组分是所列价 Fock 分量，不表示完整强子波函数。中性叠加态各项必须有相同净味道才可自动选同一哈密顿量。

| 标准名称 | 别名 | 程序槽顺序 | LCDA 候选 |
|---|---|---|---|
| B- | B_minus | b, anti_u | B |
| B+ | B_plus | anti_b, u | B |
| B0 | B_zero | anti_b, d | B |
| Bbar0 | B0bar, anti_B0 | b, anti_d | B |
| Bs0 | B_s0, Bs_zero | anti_b, s | Bs |
| Bsbar0 | Bs0bar, anti_Bs0 | b, anti_s | Bs |
| Bc- | Bc_minus | b, anti_c | Bc |
| Bc+ | Bc_plus | anti_b, c | Bc |
| D0 | D_zero | c, anti_u | D |
| Dbar0 | D0bar, anti_D0 | anti_c, u | D |
| D+ | D_plus | c, anti_d | D |
| D- | D_minus | anti_c, d | D |
| Ds+ | D_s+, Ds_plus | c, anti_s | Ds |
| Ds- | D_s-, Ds_minus | anti_c, s | Ds |
| pi+ | pi_plus | u, anti_d | pi |
| pi- | pi_minus | d, anti_u | pi |
| K+ | K_plus | u, anti_s | K_plus |
| K- | K_minus | s, anti_u | K_minus |
| K0 | K_zero | d, anti_s | K_zero |
| Kbar0 | K0bar, K_bar_zero, anti_K0 | s, anti_d | K_bar_zero |
| rho+ | rho_plus | u, anti_d | rho_L, rho_T |
| rho- | rho_minus | d, anti_u | rho_L, rho_T |
| Kstar+ | K*+ | u, anti_s | Kstar_plus_L, Kstar_plus_T |
| Kstar- | K*- | s, anti_u | Kstar_minus_L, Kstar_minus_T |
| Kstar0 | K*0 | d, anti_s | Kstar_zero_L, Kstar_zero_T |
| Kstarbar0 | Kstar0bar, K*0bar | s, anti_d | Kstar_bar_zero_L, Kstar_bar_zero_T |
| phi |  | s, anti_s | phi_L, phi_T |
| Jpsi | J/psi | c, anti_c | Jpsi_L, Jpsi_T |
| p | proton | u, u, d | p |
| anti_p | pbar | anti_u, anti_u, anti_d |  |
| Lambda | Lambda0 | u, d, s | Lambda |
| anti_Lambda | Lambdabar, anti_Lambda0 | anti_u, anti_d, anti_s |  |
| Lambda_b | Lambda_b0, Lambdab | b, u, d | Lambda_b |
| anti_Lambda_b | Lambdabbar, Lambda_bbar | anti_b, anti_u, anti_d |  |
| Lambda_c | Lambda_c+, Lambdac | c, u, d | Lambda_c |
| anti_Lambda_c | Lambda_c-, Lambdacbar | anti_c, anti_u, anti_d | anti_Lambda_c |
| Xi_b0 |  | b, u, s | Xi_b |
| Xi_b- |  | b, d, s | Xi_b |
| Xi_c+ |  | c, u, s | Xi_c |
| Xi_c0 |  | c, d, s | Xi_c |
| pi0 | pi_zero | 1/Sqrt(2): u, anti_u / -1/Sqrt(2): d, anti_d | pi |
| rho0 | rho_zero | 1/Sqrt(2): u, anti_u / -1/Sqrt(2): d, anti_d | rho_L, rho_T |
| omega |  | 1/Sqrt(2): u, anti_u / 1/Sqrt(2): d, anti_d | omega_L, omega_T |
| e- |  | e |  |
| e+ |  | anti_e |  |
| mu- |  | mu |  |
| mu+ |  | anti_mu |  |
| tau- |  | tau |  |
| tau+ |  | anti_tau |  |
| nu_e |  | nu_e |  |
| anti_nu_e | nubar_e | anti_nu_e |  |
| nu_mu |  | nu_mu |  |
| anti_nu_mu | nubar_mu | anti_nu_mu |  |
| nu_tau |  | nu_tau |  |
| anti_nu_tau | nubar_tau | anti_nu_tau |  |
| photon | gamma | photon |  |
| pipi_charged_P | piplus_piminus_P | d, anti_d | piplus_piminus_P_L, piplus_piminus_P_T, piplus_piminus_P_LT |

`pipi_charged_P` 是有序 `pi+(p1) pi-(p2)` 的 P 波复合末态，沿用中性 d 流分量的库约定。L/T 是同一个复合末态的不同投影。标准约化形状因子自动选用合并的 `piplus_piminus_P_LT`。

未列明或电荷不明确的名称不能猜测；补充标准目录后使用。模型候选为空只代表本目录未登记可计算的强子 LCDA，不能宣称后端已支持。
