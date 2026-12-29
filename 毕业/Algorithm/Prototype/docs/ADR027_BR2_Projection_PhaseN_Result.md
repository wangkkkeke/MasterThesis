# ADR027 — Phase N: DEM Internal Kinematic Transmission Architecture

**状态：** COMPLETE（只读架构诊断）  
**日期：** 2026-08-13  
**冻结：** G1 架构 / I1 运动学 · Projection · NEVER · CAP-N′ · Bond-led  
**红线：** 不改 kn/packing/strip/gap/速率/默认；不做 immortal/峰值拟合；不切 Proxy；不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseN/`  
**工具：** `tools/phase_n_internal_kinematic_architecture.py`

---

## 0. 一句话

> **N-FLIP@IFACE→DEEP / SUPPORT** — First actionable FEM→DEM flip is on ATTACH→hop1 horizontal bonds (within_ATTACH horiz n=0: attach shell has no internal horiz bonds). FEM axial extension on interface→deep links coexists with DEM approach on a large flip subset; deep FREE then only Bond-integrates (N1). n_attach=36 edge-only, n_proxy=0 — no interior kinematic map.

> **不接受**「盘心无拉伸运动学」为终局；共生目标要求修好 FEM→Interface→DEM 内部链。

## 1. 当前实际链（N1）

```text
FEM
 │  Projection Attach（弹簧 A–B，NEVER）
 ▼
36 个 interface/attach DEM（FREE + 界面弹簧）
 │  无位移/速度场约束传入深部
 │  仅靠 Bond / 接触 / 惯性
 ▼
76 个 deep FREE DEM
 │
 ▼
盘心水平 Bond
```

| 项 | 值 |
|----|----|
| n_attach | **36** |
| n_deep FREE | **76** |
| n_proxy | **0** |
| 内部 u 映射 | **无**（N1 确认） |

## 2. 目标链（N2）

```text
FEM端 ── Projection/Interface ── DEM裂纹区 ── Projection/Interface ── FEM端
              ↑ 传入运动学              ↑ 传出反力
              DEM 保持独立动力学积分（非 Proxy）
```

## 3. Attach→Deep 跃迁剖面（I1）

| hop | role | n | FEM outward | DEM outward | flip_frac |
|----:|------|--:|------------:|------------:|----------:|
| 0 | ATTACH | 36 | -2.152e-07 | -1.299e-07 | 0.11 |
| 1 | DEEP_h1 | 36 | -9.444e-07 | -6.548e-08 | 0.33 |
| 2 | DEEP_h2 | 38 | -2.650e-06 | -1.924e-08 | 0.58 |
| 3 | DEEP_h3 | 2 | -1.925e-05 | 0.000e+00 | 0.00 |

### 层间水平键

| 段 | n | du_fem | du_dem | FEM分/靠 | DEM分/靠 | FLIP |
|----|--:|-------:|-------:|---------:|---------:|-----:|
| within_ATTACH | 0 |  |  |  |  |  |
| ATTACH→hop1 | 35 | 7.391e-07 | -7.103e-08 | 35/0 | 23/12 | 12 |
| within_hop1 | 0 |  |  |  |  |  |
| hop>=2_deep | 21 | -4.796e-06 | -3.482e-08 | 2/19 | 11/7 | 11 |

> `within_ATTACH` 水平键 **n=0**：外缘 attach 壳沿 x 无内部水平键；进入深部的唯一水平通道是 **ATTACH→hop1**（FEM du=+7.4e-7 全部分离，DEM mean 仍为靠近，FLIP=12/35）。

| 首次翻转 hop | **1** |
| 翻转类型 | **IFACE→DEEP** |

## 4. 翻转位点判定

| 位点 | 含义 | 本 Phase |
|------|------|----------|
| Projection attachment（hop0） | 界面球已 FEM+/DEM− |  |
| interface → internal（hop1） | 传入深部时翻转 | **ACTIVE** |
| DEM 内部 Bond/network（hop≥2） | 网络内翻转 |  |

## 5. 候选内部耦合（保持 DEM 独立；禁 Proxy）

| id | DEM独立 | Proxy? | 状态 |
|----|---------|--------|------|
| N1_status_quo | YES | NO | CURRENT — FAILS center tensile kinematics (Phase M/N) |
| C1_attach_corona_widen | YES | NO | CANDIDATE — may improve interface, may not fix deep center |
| C2_interface_force_channel | YES | NO | CANDIDATE |
| C3_continuum_strain_body_force | YES | NO | CANDIDATE — must not become displacement map |
| C4_two_way_strip_path | YES | NO | CANDIDATE — matches symbiotic goal |
| X_all_sphere_FEM_map | NO | YES | REJECTED — destroys symbiotic DEM independence |

**明确拒绝：** `X_all_sphere_FEM_map`（全球位移映射 = Proxy 换皮）。

## 6. 总判

| 因子 | 值 |
|------|----|
| frozen | G1 architecture + I1 kinematics; Projection NEVER CAP-N Bond-led |
| n_attach | 36 |
| n_deep_FREE | 76 |
| n_proxy | 0 |
| N1_confirmed_no_interior_u_map | YES |
| within_ATTACH_horiz_n | 0 |
| ATTACH_to_hop1_n | 35 |
| ATTACH_to_hop1_du_fem | 7.390796e-07 |
| ATTACH_to_hop1_du_dem | -7.102886e-08 |
| ATTACH_to_hop1_n_flip | 12 |
| ATTACH_to_hop1_fem_sep_app | 35/0 |
| ATTACH_to_hop1_dem_sep_app | 23/12 |
| I1_att_n_FLIP | 4/36 |
| I1_deep_n_FLIP | 34/76 |
| first_flip_hop | 1 |
| first_flip_kind | IFACE→DEEP |
| branch | N-FLIP@IFACE→DEEP |
| verdict | SUPPORT |
| meaning | First actionable FEM→DEM flip is on ATTACH→hop1 horizontal bonds (within_ATTACH horiz n=0: attach shell has no internal horiz bonds). FEM axial extension on interface→deep links coexists with DEM approach on a large flip subset; deep FREE then only Bond-integrates (N1). n_attach=36 edge-only, n_proxy=0 — no interior kinematic map. |
| accept_no_center_tension | NO |
| implies_Proxy_all_map | REJECTED |
| implies_kn_packing_strip | NO |
| implies_immortal_peak_fit_M2 | NO |
| next | choose_non_Proxy_candidate_C1_C4_另令_do_not_implement_yet |

> **36 个外缘 Attach 没有把 FEM 拉伸运动学正确交给 76 个 deep FREE；N1=仅界面弹簧+内部自由 Bond 动力学，不足以形成盘心水平拉伸。下一实现须走非 Proxy 的 C1–C4 候选（另令），先设计再改代码。**

## 7. 明确不做

- 不调 kn/ks · 不改 packing/strip/gap_tol/速率/默认
- 不做 immortal · 不做 P–δ 峰值拟合 · 不宣称 M2
- **不切回 Proxy / 不给全部 DEM 球规定 FEM 位移**
- 本 Phase **不实现**候选机制

---

*Phase N architecture diagnosis only. No implementation.*
