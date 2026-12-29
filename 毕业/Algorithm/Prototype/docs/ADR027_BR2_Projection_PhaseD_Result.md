# ADR027 — BR2 Projection Phase D (DEM Strip Widen)

**状态：** COMPLETE  
**日期：** 2026-08-13  
**仅改：** DEM 条带 `BAND_HALF`（D0=0.0125 → D1=0.0225）  
**冻结：** Projection · PC NEVER · CAP-N′ · Builder · Bond-led · 材料 · kn/ks · ramp · gap_tol · Ft · Proxy 默认  
**OUT：** `Result/BR2_Projection_PhaseD_D0|D1/` + `Result/BR2_Projection_PhaseD/`  

---

## 0. 一句话

> **NECESSARY_NOT_SUFFICIENT** — Edge Z improved but first_break still ~outer; boundary weak zone necessary but not sufficient.

## 1. 对比表

| 指标 | D0 (baseline strip) | D1 (widen +2·spacing) |
|------|--------------------:|----------------------:|
| BAND_HALF | 0.0125 | 0.0225 |
| n_sphere / n_bond | 112 / 199 | 182 / 335 |
| edge Z | 2.889 | 3.371 |
| load-end Z | 3.091 | 3.125 |
| strip_clip slots | 36 | 34 |
| boundary_weak_pair | 1 | 0 |
| fb on strip_edge | 1 | 0 |
| first_break r/Rd | **0.710** | **0.841** |
| first_break (x,y) | (0.0100, 0.0341) | (-0.0100, -0.0409) |
| M1 | PASS | PASS |

## 2. 关键判据

| 检查 | 结果 |
|------|------|
| edge Z 恢复 | YES |
| boundary_weak_pair 下降/消失 | YES |
| r/Rd 向中心迁移 | NO |
| 达 M2 盘心带 (r/Rd≤0.40) | NO |
| M1 保持 | YES |

## 3. 结论边界

- 不宣称峰值对齐 Proxy。
- 不改 kn / gap_tol / RSA；本轮仅 strip 几何。
- M2/M3 正式验收仍另令。

---

*Phase D only. Frozen stack otherwise.*
