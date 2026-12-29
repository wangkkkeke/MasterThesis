# ADR027 — Phase H: Free-surface / DEM Finite-domain Attribution

**状态：** COMPLETE（只读归因）  
**日期：** 2026-08-13  
**冻结对照：** Phase G **G1**（上下间隙/接触已对称）  
**红线：** 不改 y / strip / RSA / kn / gap_tol / ramp  
**OUT：** `Result/BR2_Projection_PhaseH/`  
**工具：** `tools/phase_h_free_surface_attribution.py`

---

## 0. 一句话

> **SUPPORT** — On load-symmetric G1, first break and near-Ft tensile util concentrate at outer r/Rd with lower local Z; cascade starts at rim — discrete free-boundary / finite-domain effect, not top-bottom load asymmetry.

## 1. 首裂局部几何（G1）

| 项 | 值 |
|----|----|
| r/Rd | **0.728** |
| d_free_surface | **0.0136** (bin=rim2) |
| d_plate | 0.0150 |
| Z_fb_local / Z_cen_local | 3.33 / 4.00 |
| gap_delta (G1) | 0.0000000000000000e+00（已对称） |

## 2. 配位 Z vs 到自由面距离

| bin | n | Z_mean | Z_min |
|-----|--:|------:|------:|
| rim1 | 10 | 2.60 | 2 |
| rim2 | 24 | 3.58 | 2 |
| mid | 12 | 3.67 | 3 |
| core | 66 | 3.67 | 3 |

## 3. Bond 拉伸利用率 vs r/Rd（主证据）

| rband | n_tensile | util_mean | util_max |
|-------|----------:|----------:|---------:|
| outer | 52 | 0.1421 | **0.972** |
| mid | 4 | 0.0000 | **0.000** |
| core | 9 | 0.0000 | **0.000** |

| util_outer_max / util_core_max | **0.972 / 1.223e-05** |
| early12 mean r/Rd / dfs | **0.633** / 0.0184 |

级联从 `r/Rd≈0.73` 外缘启动，向内扩展 — 非盘心萌生。

## 4. 力 / 方向（首裂帧邻域）

| 项 | 首裂邻域 | 盘心邻域 |
|----|--------:|--------:|
| |f| | 166.9 | 0.0 |
| mean fx | -2.5 | -0.0 |
| mean fy | 152.1 | 0.0 |

外缘水平拉伸键（∠x<30°）util_max=0.972；盘心水平键 util_max=1.223e-05。

## 5. 与已排除因素

| 因素 | 状态 |
|------|------|
| 上下板接触不对称 | G1 已修复；本 Phase 仍见外缘优先 |
| y 布球偏心 | G1 已修复 |
| strip-edge 唯一根因 | Phase D 已否 |
| 自由面/有限域 DEM 网络 | **SUPPORT** |

## 6. 总判

| 因子 | 值 |
|------|----|
| frozen_case | PhaseG_G1 |
| load_top_bottom_symmetric | YES |
| fb_outer_free_surface | YES |
| local_Z_deficit_vs_center | YES |
| outer_util_gt_core | YES |
| cascade_from_outer | YES |
| primary_attribution | DEM_free_surface_finite_domain_effect |
| verdict | SUPPORT |
| meaning | On load-symmetric G1, first break and near-Ft tensile util concentrate at outer r/Rd with lower local Z; cascade starts at rim — discrete free-boundary / finite-domain effect, not top-bottom load asymmetry. |
| implies_kn_retune | NO |
| implies_more_y_center | NO |
| implies_strip_widen | NO |
| next | finite_domain_or_free_surface_mitigation_order_only |

> **在 G1 上下传力已对称的前提下，首裂偏端应归因于 DEM 离散网络在圆盘外缘/自由面处的有限域效应（外缘近 Ft 拉伸利用率 + 局部配位偏低 + 外→内级联），而非加载上下不对称。**

## 7. 明确不做

- 不继续调 y / strip / kn / gap / RSA / 速度。
- 下一步若改：须另令（有限域/自由面缓解），本 Phase 仅归因。

---

*Phase H attribution only. G1 frozen.*
