# ADR027 — Phase G: Y-centering / Equalize Plate Gaps

**状态：** COMPLETE  
**日期：** 2026-08-13  
**仅改：** G1 在 SC+clip 后对球做 `dy=-(ymin+ymax)/2`  
**冻结：** BAND=0.0125 · Projection · NEVER · CAP-N′ · Builder · Bond-led · kn/ramp/gap/Ft  
**OUT：** `Result/BR2_Projection_PhaseG_G0|G1/` + `Result/BR2_Projection_PhaseG/`  

---

## 0. 一句话

> **PASS_SYMMETRY_PARTIAL_MIGRATION** — Y-centering fixed contact/reaction asymmetry; first_break end-bias may remain (free-surface etc.).

## 1. 对比

| 指标 | G0 | G1 |
|------|---:|---:|
| y_shift | 0.0000000000000000e+00 | 9.1229182759271221e-04 |
| gap_top/bot after | 3.4122918275927144e-03 / 1.5877081724072900e-03 | 2.5000000000000022e-03 / 2.5000000000000022e-03 |
| gap_delta | 1.8245836551854244e-03 | 0.0000000000000000e+00 |
| top/bot reachable | 0/1 | 1/1 |
| first bot cd | 0/4 @1.60000000e-03 | 2/2 @2.50000000e-03 |
| first top | NEVER | 2.50000000e-03 |
| elastic cd_top/bot | 0/4 | 0/0 |
| R_bot/R_top | **6.53** | **0.79** |
| first_break r/Rd | **0.710** | **0.728** |
| M1 | PASS | PASS |

## 2. 结论边界

- 本 Phase 验证 Phase F 根因：y 不对称 → 接触/反力不对称。
- 不宣称 M2 PASS；不调 kn；不加宽 strip。

---

*Phase G only.*
