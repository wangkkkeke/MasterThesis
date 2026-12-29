# ADR027 — Phase P: C2 Force-Channel Physical Closure Diagnosis

**状态：** COMPLETE  
**日期：** 2026-08-13  
**配置：** 固定 O1（y-center ON · C2 ON · k_ch/kn/ks 冻结）  
**红线：** 不调参 · 不 Proxy · 不峰值拟合 · 不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseP/`

---

## 0. 一句话

> **BREAKPOINT_S3_CENTER_DISP** — Attach moves; center outward ux still noise — transmission die-out.

## 1. 链路（focus = first_break）

| Stage | 含义 | pass |
|-------|------|-----:|
| S0 | C2 |F| | 1 |
| S1 | attach accel | 1 |
| S2 | attach outward ux | 1 |
| S3 | **center** outward ux | 0 |
| S4 | center horiz |du| | 0 |
| S5 | sep + tension | 0 |

## 2. first_break 数值

| 项 | 值 |
|----|---:|
| step | 32142 |
| c2_sum_abs_fx | 7.627581e+02 |
| attach_ux_out | 1.048521e-09 |
| center_ux_out | 3.804277e-14 |
| deep_ux_out | 5.385548e-10 |
| du_axial_mean | 4.063326e-14 |
| eng_mean | 8.126659e-12 |
| fn_mean | 1.218755e-05 |
| n_sep/n_app/n_zero | 7/4/0 |

## 3. 断点解释

- **主断点（first_break）：** `S3_CENTER_DISP`
- Attach moves; center outward ux still noise — transmission die-out.
- 接触前典型断点：`S1_ATTACH_ACCEL`（C2 力仍弱 / attach ux 未起来）
- 后期样本 step=57142 断点：`NONE_FULL_CHAIN_OK`（cen_ux=9.030e-12 du=-1.082e-11 fn=4.739e-06 n_sep=3）

Phase O 所见「fn 略正、盘心未分离」与本相 **S3** 一致：C2 已在 attach 产生力与（加载后）位移，但盘心 outward ux / |du| 在 first_break 仍处噪声底；闭合出现在更晚步，且不宣称 M2。

## 4. 总判

| focus | first_break |
| focus_step | 32142 |
| first_break_step | 32142 |
| focus_load | 3.29149599e+03 |
| c2_sum_abs_fx | 762.758132 |
| c2_mean_ax | 31.7437511 |
| attach_ax_mean | 153.22169 |
| attach_ux_out_mean | 1.04852056e-09 |
| deep_ux_out_mean | 5.38554838e-10 |
| center_ux_out_mean | 3.80427749e-14 |
| du_axial_mean | 4.06332559e-14 |
| eng_mean | 8.12665907e-12 |
| fn_mean | 1.21875521e-05 |
| n_sep | 7 |
| n_app | 4 |
| n_zero | 0 |
| S0_C2_FORCE | 1 |
| S1_ATTACH_ACCEL | 1 |
| S2_ATTACH_DISP | 1 |
| S3_CENTER_DISP | 0 |
| S4_CENTER_BOND_DU | 0 |
| S5_CENTER_SEP_AND_TENSION | 0 |
| fn_tension_like | 1 |
| pre_contact_breakpoint | S1_ATTACH_ACCEL |
| first_S2_without_S3_step | 32000 |
| late_step | 57142 |
| late_breakpoint | NONE_FULL_CHAIN_OK |
| late_center_ux | 9.0297672e-12 |
| late_du | -1.08172252e-11 |
| late_fn | 4.73915178e-06 |
| late_n_sep | 3 |
| breakpoint | S3_CENTER_DISP |
| verdict | BREAKPOINT_S3_CENTER_DISP |
| meaning | Attach moves; center outward ux still noise — transmission die-out. |
| implies_M2 | NO |
| retuned_k | NO |
| proxy | NO |

---

*Phase P diagnosis only. No M2. No k retune.*
