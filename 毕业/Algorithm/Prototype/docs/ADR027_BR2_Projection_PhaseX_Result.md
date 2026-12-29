# ADR027 — Phase X: ATTACH-hop1 Min Topology Rearrange

**状态：** COMPLETE
**日期：** 2026-08-13
**配置：** 112 球、199 candidate=bond 冻结；X0 普查；X1 用现有周向/斜向边替换径向
**红线：** 不新建 pair；不改 packing/kn/加载；不判 M2
**OUT：** `Result/BR2_Projection_PhaseX_X0/` `..._X1/`

---

## 0. 因果句

> 199 candidates contain 0 vert/oblique ATTACH-nonATTACH edges; all ATTACH-hop1 bonds are horiz radial. Cannot rearrange without new pairs. FAIL_NO_ALT.

## 1. 拓扑普查

| | X0 | X1 |
|---|---|---|
| RADIAL ATTACH-nonATTACH | 36 | 36 |
| ALT vert/obl ATTACH-nonATTACH | 0 | 0 |
| DROP | 0 | 0 |
| hop1 / max_hop | 36 / 3 | 36 / 3 |
| cross_0_1 n / horiz | 36 / 36 | 36 / 36 |

## 2. 硬门 X1–X5

| gate | X0 | X1 |
|---|---|---|
| X1_attach_hop1 | PASS | PASS |
| X2_hop1_hop2 | PASS | PASS |
| X3_alt_used | BASELINE | FAIL |
| X4_not_all_radial | BASELINE | FAIL |
| X5_cross01_net | NOT_RUN | NOT_RUN |
| overall | CENSUS | FAIL_NO_ALT |

## 3. 结论

199 candidates contain 0 vert/oblique ATTACH-nonATTACH edges; all ATTACH-hop1 bonds are horiz radial. Cannot rearrange without new pairs. FAIL_NO_ALT.
不补 packing。不判 M2。加载未跑（无替代边）。

*Phase X rearrange. No M2.*
