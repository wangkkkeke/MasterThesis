# ADR027 — Phase M: Projection→DEM Center Tensile Kinematics

**状态：** COMPLETE（只读）  
**日期：** 2026-08-13  
**冻结：** G1（主）/ I1（确认）· Projection · NEVER · CAP-N′ · Bond-led  
**红线：** 不改 packing/strip/kn/ks/gap_tol/速率/默认；不做峰值拟合  
**OUT：** `Result/BR2_Projection_PhaseM/`  
**工具：** `tools/phase_m_center_kinematic_flip.py`

---

## 0. 一句话

> **M-FLIP@FEM→DEM / SUPPORT** — Sign flips FEM→DEM: attach-touch FEM du_axial>0 while DEM<0; center DEM horiz all approach (0 sep / 13 app) with 8/13 FEM↔DEM FLIP. Architecture: n_attach=36 edge-only, n_proxy=0, deep interior FREE unattached — Projection does not impose center horizontal extension on DEM. Deepest FEM mean can also be compress (strip-sampled field), but edge attach already shows continuum extension not followed by DEM motion.

## 1. 诊断链

```text
FEM u(节点) → 插值到球位
        → Projection Attach（仅条带外缘, n_attach=36）
        → DEM FREE 粒子位移（盘心无 attach）
        → 盘心水平 Bond ΔL/L0 / fn
```

## 2. 架构事实（G1）

| 项 | 值 |
|----|----|
| n_attach | **36** |
| n_proxy | **0** |
| deep 无 attach 粒子 | **76** |
| 驱动逻辑 | 深部 DEM（along < half_width−R）**跳过** attach |

## 3. 符号翻转（I1 首裂帧，运动学更清晰）

| 级 | 盘心 r<0.20 水平键 | mid 0.40–0.55 |
|----|-------------------:|---------------:|
| FEM du_axial_mean | **-9.521e-08** | 2.805e-07 |
| DEM du_axial_mean | **-1.358e-08** | 1.034e-07 |
| DEM 分离/靠近 | 0/**13** | 17/0 |
| FEM↔DEM FLIP | **8** / 13 |

### 径向 DEM 符号剖面（I1）

| rbin | n | du_dem | du_fem | sign_dem | sign_fem | fn_mean |
|------|--:|-------:|-------:|---------:|---------:|--------:|
| 0.00-0.15 | 9 | -1.463e-08 | -6.848e-08 | -1 | -1 | -4.389e+00 |
| 0.15-0.25 | 12 | 2.683e-10 | 7.552e-08 | 1 | 1 | 1.887e-02 |
| 0.25-0.35 | 10 | 5.365e-08 | 9.736e-08 | 1 | 1 | 1.602e+01 |
| 0.35-0.45 | 14 | 9.506e-08 | 1.753e-07 | 1 | 1 | 2.856e+01 |
| 0.45-0.55 | 9 | 1.114e-07 | 1.905e-07 | 1 | 1 | 3.347e+01 |
| 0.55-0.70 | 10 | 1.451e-07 | 2.190e-07 | 1 | 1 | 4.382e+01 |
| 0.70-1.00 | 28 | -3.227e-07 | -1.786e-06 | -1 | -1 | -9.522e+01 |

| DEM 符号翻转 bin | **0.15-0.25**（DEM compress→tension） |

## 4. Attach 缘 vs 深部

| role (I1) | n | du_dem | du_fem | dem靠近 | FLIP |
|-----------|--:|-------:|-------:|--------:|-----:|
| deep-deep | 57 | -4.135e-08 | -1.198e-06 | 17 | 23 |
| attach-touch | 35 | -7.103e-08 | 7.391e-07 | 12 | 12 |

## 5. 断点

| 位置 | 含义 | 本 Phase |
|------|------|----------|
| M-FLIP@FEM_FIELD | FEM 本身无中心拉伸 |  |
| M-FLIP@FEM→DEM | FEM 有伸、DEM 靠近（Attach 未传入心） | **ACTIVE** |
| M-FLIP@BOND | DEM 分离但键力仍压 |  |

## 6. 总判

| 因子 | 值 |
|------|----|
| frozen | G1 primary; I1 confirm; Projection NEVER CAP-N Bond-led |
| G1_n_attach | 36 |
| G1_n_proxy | 0 |
| G1_n_deep_particles | 76 |
| I1_center_n_horiz | 13 |
| I1_center_du_fem_mean | -9.520640e-08 |
| I1_center_du_dem_mean | -1.357538e-08 |
| I1_center_n_fem_sep_app | 8/5 |
| I1_center_n_dem_sep_app | 0/13 |
| I1_center_n_dem_fem_FLIP | 8 |
| I1_attach_touch_du_fem | 7.390796e-07 |
| I1_attach_touch_du_dem | -7.102886e-08 |
| I1_attach_edge_FEM_ext_DEM_comp | YES |
| I1_deep_deep_du_fem | -1.197524e-06 |
| I1_deep_deep_du_dem | -4.135298e-08 |
| I1_flip_rbin_DEM | 0.15-0.25 |
| I1_flip_r_how | DEM compress→tension |
| architecture | G1 frozen: Projection ON, NEVER, CAP-N', Bond-led, n_proxy=0, n_attach=36; deep DEM interior has no PC attach (driver skips along < half_width - R). |
| branch | M-FLIP@FEM→DEM |
| verdict | SUPPORT |
| meaning | Sign flips FEM→DEM: attach-touch FEM du_axial>0 while DEM<0; center DEM horiz all approach (0 sep / 13 app) with 8/13 FEM↔DEM FLIP. Architecture: n_attach=36 edge-only, n_proxy=0, deep interior FREE unattached — Projection does not impose center horizontal extension on DEM. Deepest FEM mean can also be compress (strip-sampled field), but edge attach already shows continuum extension not followed by DEM motion. |
| implies_kn | NO |
| implies_packing | NO |
| implies_immortal | NO |
| implies_peak_fit | NO |
| next | strip_interior_coupling_or_accept_no_center_tension_kinematics_另令 |

> **符号翻转发生在 FEM 场 → DEM 盘心运动学之间：Projection Attach 只作用在条带外缘，盘心 FREE 深部不附着；因此连续体中心拉伸不会变成盘心水平键伸长。Bond 本构链（Phase L）一致，不是符号 bug。**

## 7. 明确不做

- 不改 packing / strip / kn/ks / gap_tol / 速率 / 默认。
- 不做 immortal / 峰值拟合。
- 不宣称 M2 / Hondros PASS。

---

*Phase M read-only. G1/I1 frozen.*
