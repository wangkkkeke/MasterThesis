# ADR027 — Phase L: Projection→DEM Center Tensile Path

**状态：** COMPLETE（只读）  
**日期：** 2026-08-13  
**冻结：** I1 / G1 / Phase K  
**红线：** 不改代码/参数/默认/packing/immortal  
**OUT：** `Result/BR2_Projection_PhaseL/`  
**工具：** `tools/phase_l_center_tensile_path.py`

---

## 0. 一句话

> **L-A / SUPPORT** — Consistent compress chain: particle approach → dL<0 → fn<0. Center lacks horizontal tensile kinematics. Interior spheres are FREE (no PROXY map); Projection attach is interface-only — continuum center tension is not kinematically imposed on DEM strip interior.

## 1. 诊断链

```text
粒子相对位移 du_axial → Bond (L-L0)/L0 → Bond fn 符号 → FEM/Projection 场
```

## 2. 运动学设定（I1）

| 项 | 值 |
|----|----|
| MOTION_FREE | **112** |
| MOTION_PROXY | **0** |
| hostTet 有效 / 无效 | 36 / **76** |
| 含义 | 盘心球为 FREE；Projection attach 在界面，**不**对盘心做 PROXY 位移映射 |

## 3. 盘心水平键链（r/Rd<0.20）

| 级 | 指标 | 值 |
|----|------|----|
| 1 位移 | n / du_axial_mean | 13 / **-1.358e-08** |
| 1 位移 | 分离 / 靠近 | 0 / **13** |
| 2 伸长 | eng_mean / 正/负 | **-2.715e-06** / 0/13 |
| 3 力 | fn_mean / 拉/压 | **-4.087e+00** / 0/**13** |
| 一致 | kin↔stretch 错 | 0 |
| 一致 | stretch↔force 错 | 0 |
| FEM对照 | dem↔fem kin 错 | 4 |

## 4. mid 对照（0.40–0.55 水平键）

| 项 | 值 |
|----|----|
| du_axial_mean | 1.034e-07 |
| eng_mean | 2.074e-05 |
| fn_max | **4.973e+01** |
| 拉/压 | 17 / 0 |

## 5. 径向水平键剖面

| bin | n | du_axial | eng | fn_mean | kin靠近 | fn压 | FEM uxR-uxL |
|-----|--:|--------:|----:|--------:|--------:|-----:|------------:|
| 0.00-0.20 | 13 | -1.358e-08 | -2.715e-06 | -4.087e+00 | 13 | 13 | nan |
| 0.20-0.40 | 24 | 4.831e-08 | 9.668e-06 | 1.445e+01 | 2 | 2 | 3.7853363635714286e-07 |
| 0.40-0.55 | 17 | 1.034e-07 | 2.074e-05 | 3.108e+01 | 0 | 0 | 1.1176561625e-06 |
| 0.55-0.70 | 10 | 1.451e-07 | 2.923e-05 | 4.382e+01 | 0 | 0 | 1.8812384138928572e-06 |
| 0.70-1.00 | 28 | -3.227e-07 | -6.358e-05 | -9.522e+01 | 14 | 12 | -1.601165608583307e-06 |

## 6. 断点定位

| 分支 | 含义 | 本 Phase |
|------|------|----------|
| L-A | 粒子已靠近→伸长/力一致受压（运动学断点） | **ACTIVE** |
| L-B | 粒子分离但 stretch/fn 仍压 |  |
| L-C | stretch 与 force 符号冲突 |  |
| L-D | 盘心路径正常，仅离散竞争 |  |

## 7. 总判

| 因子 | 值 |
|------|----|
| frozen | I1+G1+PhaseK |
| I1_fb_rRd | 0.538491 |
| n_FREE | 112 |
| n_PROXY | 0 |
| hostTet_valid | 36 |
| hostTet_invalid | 76 |
| inner_n_horiz | 13 |
| inner_du_axial_mean | -1.357538e-08 |
| inner_n_kin_sep | 0 |
| inner_n_kin_app | 13 |
| inner_eng_mean | -2.714884e-06 |
| inner_fn_mean | -4.087195e+00 |
| inner_kin_stretch_mismatch | 0 |
| inner_stretch_force_mismatch | 0 |
| inner_dem_fem_kin_mismatch | 4 |
| mid_fn_max | 4.972850e+01 |
| fem_inner_ux_R_minus_L | nan |
| fem_mid_ux_R_minus_L | 1.1176561625e-06 |
| branch | L-A |
| verdict | SUPPORT |
| meaning | Consistent compress chain: particle approach → dL<0 → fn<0. Center lacks horizontal tensile kinematics. Interior spheres are FREE (no PROXY map); Projection attach is interface-only — continuum center tension is not kinematically imposed on DEM strip interior. |
| implies_kn | NO |
| implies_immortal | NO |
| implies_JA | NO |
| next | if_L-A_then_DEM_strip_loadpath_or_Projection_interior_coupling_另令 |

> **Phase K 的「盘心水平键受压」在 Phase L 中定位到：位移→伸长→力 链内部一致；断点在盘心水平拉伸运动学未能形成（FREE 盘心无 PROXY 映射，Projection 仅界面耦合）。**

## 8. 明确不做

- 不改 kn / immortal / strip / packing / 默认。
- 不宣称 M2 / Hondros PASS。
- 下一步若查 strip 传力或界面 Projection 如何影响盘心运动学，须另令。

---

*Phase L read-only. I1/G1 frozen.*
