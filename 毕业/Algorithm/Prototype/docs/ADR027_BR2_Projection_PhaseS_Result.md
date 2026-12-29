# ADR027 — Phase S: DEM Internal Force-Topology Diagnosis

**状态：** COMPLETE  
**日期：** 2026-08-13  
**配置：** BR2=固定 O1；SMOKE=同拓扑 ATTACH 外向脉冲  
**红线：** 不改产品默认 · 不调 packing/strip/kn/ks/加载 · 不做 M3/M2  
**OUT：** `Result/BR2_Projection_PhaseS_BR2|SMOKE/` + `PhaseS/`

---

## 0. 一句话

> **BOUNDARY_LOAD_FORM** — SMOKE (ATTACH outward pulse) transmits hop0->hop1->hop2 with same-sign abs_ux (8.332e-07->4.999e-07->1.579e-07). BR2 O1 at first_break: cross_0_1 Fx_out +/-/net=1.193e+02/-2.169e+02/-9.751e+01 (inward-dominated on hop1). DEM topology can carry outward load; BR2 Projection/C2 boundary load form produces ATTACH->hop1 cancel/reversal.

## 1. 力矩阵（BR2 first_break）

| 项 | 值 |
|----|---:|
| cross_0_1 Fx_out +/−/net | 1.193e+02 / -2.169e+02 / **-9.751e+01** |
| |net|/(|+|+|−|) | 0.290 |
| within_1 Fx_out +/−/net | 4.743e-07 / -4.743e-07 / 0.000e+00 |
| hop1 bond Fx_out net | -9.751e+01 |

## 2. 网络路径/回路

| within_1 H/V/O | 0/34/0 |
| within_1 LR-opp | 0 |
| cross_0_1 LR-opp | 0 |
| attach–h1–h1 triangles | 0 |

## 3. SMOKE（仅 ATTACH 外向脉冲）

| hop | ux_out | abs_ux |
|----:|-------:|-------:|
| 0 | 8.332e-07 | 8.332e-07 |
| 1 | 4.999e-07 | 4.999e-07 |
| 2 | 1.579e-07 | 1.579e-07 |

| smoke transmits to hop1 | YES |

## 4. 判据映射

| 结果 | 本判 |
|------|------|
| 局部网络本身无法传递净外向力 | NO |
| smoke 能传但 BR2 不能 | YES |
| 当前 Bond 拓扑抵消 | partial |
| 换拓扑仍全抵消 | NOT_TESTED（本阶段单拓扑） |

## 5. 下一步

改 Projection→DEM 边界施力方式（保持 DEM 拓扑）

---

*Phase S diagnosis only. No mitigation experiments. No M2/M3.*
