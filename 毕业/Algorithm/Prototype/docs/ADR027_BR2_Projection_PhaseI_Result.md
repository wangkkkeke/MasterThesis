# ADR027 — Phase I: Free-surface / Finite-domain Mitigation

**状态：** COMPLETE  
**日期：** 2026-08-13  
**基线：** Phase G G1（y 对心）  
**仅改：** I1 外缘键 `r/Rd≥0.55` → `Ft=FT_STRONG`（immortal shell）  
**冻结：** BAND · Projection · NEVER · CAP-N′ · kn/ramp/gap · y-center ON  
**OUT：** `Result/BR2_Projection_PhaseI_I0|I1/` + `Result/BR2_Projection_PhaseI/`  

---

## 0. 一句话

> **PASS_MITIGATION_PARTIAL** — Outer immortal shifted first break inward vs I0 but not yet r/Rd<=0.40; free-surface path confirmed as major bias.

## 1. 对比

| 指标 | I0 (G1) | I1 (outer immortal) |
|------|--------:|--------------------:|
| outer_immortal | 0 | 1 |
| first_break r/Rd | **0.728** | **0.538** |
| (mx,my) | (0.0100, -0.0350) | (-0.0100, 0.0250) |
| step | 32358 | 33064 |
| M1 | PASS | PASS |
| elastic R_bot/R_top | 0.79 | 0.79 |

## 2. 判读

- 本 Phase **不是**改 kn/默认，而是检验：堵住自由面键后首裂是否内移。
- 若内移：强化 Phase H「外缘自由面优先路径」因果。
- 不宣称产品默认应 immortal 外缘；缓解策略产品化须另令。

---

*Phase I mitigation trial only.*
