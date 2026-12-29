# ADR027 — Phase AD: Joint Boundary State (CLOSED)

**状态：** COMPLETE — BOUNDARY_STATE 分支封口
**日期：** 2026-08-13
**红线：** packing / Bond 拓扑 / kn / Proxy 冻结；不判 M2
**OUT：** `Result/BR2_Projection_PhaseAD_AD0/` `AD1/` `AD2/`

---

## 0. 因果句

> Joint C2+spring clamp/redistribute can make F_interface very large (+336 / +689) but c01_net stays negative (-187 / -150). BOUNDARY_STATE alone does not clear ATTACH→hop1 inward transmission.

## 1. 结果

| | AD0 | AD1 | AD2 |
|---|---|---|---|
| F_interface | +22.7 | +336 | +689 |
| c01_net | -214.5 | -187 | -150 |
| AD_pass | 0 | 0 | 0 |

## 2. 封口

已排除：C2 不够大、spring 抵消、Boundary 分配不当。
STOP：继续 clamp / redistribute / 力形式试验。
OPEN：Phase AE — ATTACH→hop1 参考几何 / ΔL 符号。

*Phase AD CLOSED. No M2.*
