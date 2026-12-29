# ADR027 — Phase R: ATTACH→hop1 Force-Cancel Topology

**状态：** COMPLETE  
**日期：** 2026-08-13  
**配置：** 固定 O1 全冻结；只读  
**红线：** 不调参 · 不改耦合 · 不 Proxy · 不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseR/`

---

## 0. 一句话

> **R6=YES** — ATTACH has outward motion/force; hop1 net outward force cancelled; cross_0_1 sep/app=17/17 (bal=1.00); pair_oppose=8; hop1 bond+/- cancel particles=4/36; source=拓扑+力平衡.

## 1. 门禁 R1–R6

| 门 | 结果 |
|----|------|
| R1 ATTACH 净外向 | PASS |
| R2 hop1 净外向 | FAIL |
| R3 cross_0_1 力平衡 | FAIL（FAIL=抵消成立） |
| R4 hop1 方向抵消 | YES |
| R5 位移衰减来源 | 拓扑+力平衡 |
| R6 解释 S3 | YES |

## 2. ATTACH vs hop1

| 量 | ATTACH | hop1 |
|----|-------:|-----:|
| n | 36 | 36 |
| Fx_out_mean | -8.660e-01 | -1.002e-01 |
| Fx_bond_out_mean | 2.709e+00 | -2.880e+00 |
| ax_out_mean | -3.464e+03 | -4.009e+02 |
| ux_out_mean | 1.049e-09 | 8.535e-10 |
| abs_ux_mean | — | 1.054e-08 |
| bond± 成对抵消球数 | — | 4/36 |

## 3. cross_0_1 逐键

| 项 | 值 |
|----|---:|
| n | 34 |
| sep/app/zero | 17/17/0 |
| bal | 1.00 |
| horiz/oblique/vert | 34/0/0 |
| LR opposite-x | 0 |
| pair_oppose ends | 8 |
| fn≠0 & ends oppose | 8 |
| du_mean | -9.642e-09 |
| fn_mean | -2.868e+00 |

## 4. hop1 入射键方向

| roles | {'cross_0_1': 34, 'cross_1_2': 38, 'within_1': 34} |
| classes | {'horiz': 70, 'oblique': 0, 'vert': 36} |

## 5. 决策暗示

下一步优先：**DEM 内部传力机制**（钉死 ATTACH→hop1 网络抵消），而非先改条带耦合；仍不调 kn/packing/strip。

---

*Phase R diagnosis only. No M2. No retune.*
