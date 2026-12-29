# ADR027 — Phase J: I1 Residual First-break Competition

**状态：** COMPLETE（只读诊断）  
**日期：** 2026-08-13  
**冻结对照：** Phase I **I0 / I1**（不重跑）  
**红线：** 不改代码/参数/默认 · 不做 immortal sweep · 不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseJ/`  
**工具：** `tools/phase_j_residual_competition.py`

---

## 0. 一句话

> **SUPPORT** — On I1, breakable race is narrow: mid util≈0.995 vs outer-core≈0.83; absolute center r/Rd<0.20 util≈0. Mid wins before deepest center loads — residual is load/bond competition timing, not mid Z deficit; Hondros center-peak location still unmatched.

## 1. 问题

外缘 immortal（I1）后首裂从 0.728 → **0.538**，为何仍未进入盘心/`r/Rd≤0.40`？

## 2. I0 vs I1 摘要

| 项 | I0 | I1 |
|----|---:|---:|
| first_break r/Rd | **0.728** | **0.538** |
| util_outer_max | 0.972 | 1.359 |
| util_mid_max | **0.000** | **0.995** |
| util_core_max | 1.223e-05 | **8.314e-01** |
| Z_fb / Z_cen | 3.33 / 4.00 | 3.50 / 4.00 |
| early12 mean r/Rd | 0.633 | 0.406 |

## 3. I1：mid（0.40–0.55）vs core（<0.40）

| 指标 | mid | core | mid/core |
|------|----:|-----:|---------:|
| util_max | **0.995** | **0.831** | **1.20** |
| util_horiz_max | **0.995** | 0.831 |  |
| n_tensile | 25 | 38 |  |
| Z_mean | 3.80 | 3.67 |  |
| |f| 邻域 | 125.6 | 0.6 |  |

首裂邻域 util≈0.556；盘心邻域 util≈2.616e-02。

> 注意：core 带 util_max≈**0.83** 已进入竞争（I0 时 core≈0）；不是「盘心全死」，而是 **mid 以窄优势抢先达 Ft**。

## 4. 径向拉伸 util 剖面 vs Hondros

经典 Hondros / 巴西盘：**水平拉应力峰值在盘心**（`r/Rd→0`），M2 期望带 `r/Rd≤0.40`。

| r/Rd bin | n_tensile | util_max | util_horiz_max | Hondros 期望 |
|----------|----------:|---------:|---------------:|-------------|
| 0.00-0.20 | 8 | **0.000** |  | PEAK_TENSION |
| 0.20-0.40 | 30 | **0.831** | 0.831 | PEAK_TENSION |
| 0.40-0.55 | 25 | **0.995** | 0.995 | LOWER |
| 0.55-0.75 | 34 | **1.359** | 1.359 | LOWER |
| 0.75-1.00 | 22 | **0.326** | 0.326 | LOWER |

| I1 首裂 r/Rd | **0.538**（不在 Hondros 优先带） |
| 0.20–0.40 util_max | **0.831**（外盘心已竞争） |
| 0.00–0.20 util_max | **2.180e-07**（绝对盘心仍未加载） |
| 位置一致？ | **NO** — 峰值在 mid；最内层仍空 |

## 5. 可断候选键（I1，排除 immortal 外缘）Top

| rank | r/Rd | util | ∠x° | Zmin | band |
|-----:|-----:|-----:|----:|-----:|------|
| 1 | 0.538 | 0.995 | 0.0 | 3 | mid |
| 2 | 0.361 | 0.831 | 0.0 | 3 | core |
| 3 | 0.361 | 0.830 | 0.0 | 3 | core |
| 4 | 0.500 | 0.674 | 0.0 | 4 | mid |
| 5 | 0.447 | 0.673 | 0.0 | 3 | mid |
| 6 | 0.447 | 0.672 | 0.0 | 3 | mid |
| 7 | 0.538 | 0.668 | 0.0 | 3 | mid |
| 8 | 0.538 | 0.663 | 0.0 | 3 | mid |

rank1=mid(≈0.54)；rank2–3=outer-core(≈0.36)。**窄赛跑，非数量级碾压。**

## 6. 判读

- 堵住外缘后，可断竞争打开：early12 mean r/Rd **0.633→0.406**。
- **第二竞争面**在 mid≈0.54，以 ~1.2× 优势压过 outer-core≈0.36。
- **绝对盘心** `r/Rd<0.20` util≈0 → Hondros 峰值位置仍未进入 DEM 拉断竞争。
- mid Z（3.80）不低过 core（3.67）→ **不是 mid 局部 Z 塌陷**；更像载荷沿加载轴外→内传递时 mid 先达 Ft。
- 首裂邻域 |f| ≫ 盘心邻域 → 力链仍偏端侧，与 Hondros 盘心峰值对照不一致。

## 7. 总判

| 因子 | 值 |
|------|----|
| frozen_cases | PhaseI_I0_I1 |
| I1_fb_rRd | 0.538491 |
| mid_util_wins_race | YES |
| narrow_mid_vs_core_race | YES |
| outer_core_competing | YES |
| inner_center_unloaded | YES |
| util_mid_max | 0.994570 |
| util_outer_core_0.20_0.40_max | 0.831360 |
| util_inner_0.00_0.20_max | 2.180e-07 |
| fb_outside_hondros_band | YES |
| mid_Z_deficit_vs_core | NO |
| Z_mid_mean | 3.800 |
| Z_core_mean | 3.667 |
| cascade_mean_rRd_I0_to_I1 | 0.633->0.406 |
| cascade_moved_inward | YES |
| primary_attribution | mid_beats_outer_core_race_inner_center_unloaded |
| verdict | SUPPORT |
| meaning | On I1, breakable race is narrow: mid util≈0.995 vs outer-core≈0.83; absolute center r/Rd<0.20 util≈0. Mid wins before deepest center loads — residual is load/bond competition timing, not mid Z deficit; Hondros center-peak location still unmatched. |
| implies_more_immortal | NO |
| implies_kn_retune | NO |
| hondros_location_match | NO |
| next | decide_JA_domain_geometry_vs_JB_why_inner_center_unloaded |

> **外缘压制后，残余首裂是 mid 与 outer-core 的窄竞争，mid 抢先；最内盘心仍未加载。自由面非唯一根因；Hondros 盘心峰值位置尚未再现。**

## 8. 明确不做

- 不继续 immortal / 不扩 Ft 壳。
- 不改 kn / strip / RSA / y / 默认。
- 不宣称 M2 PASS。
- 下一步若改几何域（J-A）或追问「为何 r/Rd<0.20 仍空载」（J-B 续），须另令。

---

*Phase J read-only. I0/I1 frozen.*
