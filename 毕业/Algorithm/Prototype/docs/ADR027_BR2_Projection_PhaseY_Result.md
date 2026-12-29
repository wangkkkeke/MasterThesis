# ADR027 — Phase Y: CAP-N′ Wide Candidate → Topology / Smoke

**状态：** COMPLETE
**日期：** 2026-08-13
**配置：** 112 球冻结；CAP-N′ 发现；Y2 最小子集建键；Y3 smoke
**红线：** 不改 packing/gap_tol/kn；不全量 λ→Bond；不判 M2
**OUT：** `Result/BR2_Projection_PhaseY_Y0/` … `_Y3/`

---

## 0. 因果句

> CAP-N' λ<=1.42 finds ALT ATTACH-hop1 (oblique); minimal subset drops all 36 radial and stays connected; but cross_0_1 net still inward (-2.145e+02). Wider candidate space alone does not cure R/U cancel.

## 1. Y0 发现

| TOUCH | λ≤1.005 | λ≤1.42 |
|---|---|---|
| 199 | 199 | 377 |

λ≤1.005 相对 TOUCH **无扩展**。λ≤1.42 增加对角邻接。

## 2. Y1 拓扑审计（λ≤1.42 图）

| ATTACH→hop1 径向 | ATTACH→hop1 周向/斜向 |
|---|---|
| 36 | 70 |

Y1 门（有几何替代边）：**PASS**

## 3. Y2 最小 Builder 子集

| DROP 径向 | KEEP ALT | n_bond | hop1 / max_hop | cross_0_1 horiz/obl/vert |
|---|---|---|---|---|
| 36 | 70 | 341 | 38 / 2 | 0/70/0 |

连通：**PASS**；非单一径向：**PASS**

## 4. Y3 力链 smoke

| cross_0_1 net | 判 | proxy |
|---|---|---|
| -2.145e+02 | NET_IN | PASS |

## 5. 结论

CAP-N' λ<=1.42 finds ALT ATTACH-hop1 (oblique); minimal subset drops all 36 radial and stays connected; but cross_0_1 net still inward (-2.145e+02). Wider candidate space alone does not cure R/U cancel.

overall=**TOPO_OK_FORCE_IN**。不进 BR2 宣称。不调 packing。

*Phase Y CAP-N'. No M2.*
