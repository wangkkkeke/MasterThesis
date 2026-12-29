# ADR027 — Phase W: ATTACH Topology Replacement

**状态：** COMPLETE
**日期：** 2026-08-13
**配置：** 固定 O1/T0；V0=全辐条；W1=每侧只留 1 根 min-r S 辐条
**红线：** 不新建 199 candidate 外 pair；不改 packing/kn/加载；不判 M2
**OUT：** `Result/BR2_Projection_PhaseW_V0/` `..._W1/`

---

## 0. 因果句

> W1 connected with 2 spokes (not 36) but remaining spokes still net inward/compression; C1 multiplicity alone does not cure

## 1. 拓扑差（ledger）

| | V0 | W1 |
|---|---|---|
| S KEEP | 36 | 2 |
| S DROP | 0 | 34 |
| L KEEP | 163 | 163 |
| hop1 / max_hop | 36 / 3 | 2 / 11 |
| cross_0_1_n | 34 | 2 |

## 2. 硬门 W1–W6

| gate | V0 | W1 |
|---|---|---|
| W1_attach_hop1 | PASS | PASS |
| W2_hop1_hop2 | PASS | PASS |
| W3_cross01_defined | PASS | PASS |
| W4_not_single_spoke | BASELINE | PASS |
| W5_cross01_net | NET_IN | NET_IN |
| W6_center_sep_app | SEP | SEP |
| overall | CONNECTED | CONNECTED |

## 3. 数值

| | V0 | W1 |
|---|---|---|
| c01_net | -9.751e+01 (force_matrix) | -2.127e+01 (from_prebreak_hop_cross) |
| prebreak c01 n/fn/sep/app | 36 / 1.913e-01 / 18/18 | 2 / -1.063e+01 / 0/2 |
| hop0/1/2 ux | 1.049e-09 / 8.535e-10 / 2.685e-10 | -4.627e-07 / 1.006e-07 / 7.702e-09 |
| center du / sep/app | 3.790e-14 / 6/3 | 2.234e-08 / 3/0 |
| proxy | 0 | 0 |

## 4. 结论

W1 connected with 2 spokes (not 36) but remaining spokes still net inward/compression; C1 multiplicity alone does not cure。
不补 packing。不判 M2。

*Phase W topology replacement. No M2.*
