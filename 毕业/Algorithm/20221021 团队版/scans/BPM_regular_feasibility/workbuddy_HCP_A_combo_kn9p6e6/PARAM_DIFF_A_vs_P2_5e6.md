# A 线参数差异表（相对 03_HCP_P2_sigt_5e6）

| 字段 | P2 sig_t=5e6 | A combo | 说明 |
|---|---|---|---|
| v | 2.2 | 2.2 | 不变（保留面粘结） |
| kn | 5e7 | 9.6e6 | 对齐 d50 实测材料行 |
| kt | 5e7 | 3.84e6 | =kn/2.5 |
| sig_t | 5e6 | 5e6 | 不变 |
| tau_s | 5e6 | 15e6 | =3*sig_t |
| rho/mu/zeta/cfl/dx | 原值 | 原值 | 不变 |
| 几何/颗粒/BC/dt/vy | 原值 | 原值 | 不变 |
| *step | 5000000 | 5000000 | 同量级对照 |

INP: `A_HCP_combo_kn9p6e6_kt3p84e6_sigt5e6_taus15e6.inp`

本轮为组合参数对照；未做 kn/kt/tau 单变量拆分；未改 v=1.0。
不覆盖 `workbuddy_V100_inp_pack` 与 `out-03_HCP_P2_*`。
