# ADR027 — Phase T: Projection→DEM Boundary Load Form

**状态：** COMPLETE  
**日期：** 2026-08-13  
**构型：** T0=当前C2 · T1=外向合力重分配 · T2=径向分解  
**冻结：** packing/BAND/y-center/kn/ks/gap_tol/load/CAP-N'/Proxy/k_ch  
**红线：** 不优化首裂/峰值 · 不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseT_T0|T1|T2/` + `PhaseT/`

---

## 0. 一句话

> **ALL_FORMS_FAIL** — T1/T2 both fail to recover cross_0_1 net>=0 / hop path. Problem deeper than simple C2 redistribution/radial form (ATTACH boundary topology/force balance).

## 1. 硬门对照

| 构型 | c01_net | G1 ATTACH | G2 net>=0 | G3 hop1 | G4 hop2 | G5 proxy | ALL |
|------|--------:|-----------|-----------|---------|---------|----------|-----|
| T0 | -9.751e+01 | PASS | FAIL | PASS | PASS | PASS | NO |
| T1 | -2.788e+02 | PASS | FAIL | PASS | PASS | PASS | NO |
| T2 | -1.118e+03 | PASS | FAIL | PASS | PASS | PASS | NO |

## 2. hop abs_ux @ first_break

| 构型 | hop0 | hop1 | hop2 |
|------|-----:|-----:|-----:|
| T0 | 5.101e-08 | 1.054e-08 | 1.057e-09 |
| T1 | 1.021e-07 | 3.728e-08 | 9.317e-09 |
| T2 | 4.219e-07 | 2.188e-07 | 6.421e-08 |

## 3. 解释链落点

T0 复现负净力。T1/T2 均失败 → 问题深入 **ATTACH 边界拓扑/力平衡**，不是简单重分配可解。

## 4. 下一步

深入 ATTACH 边界拓扑/力平衡（非参数扫描）

---

*Phase T boundary load form only. No M2.*
