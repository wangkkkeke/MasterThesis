# ADR027 — Phase AJ: 最小 C01 传力反事实

**状态：** COMPLETE（诊断反事实，非产品治疗）
**日期：** 2026-08-13
**基线：** AD0 / AI（CAP-N′ 拓扑冻结）
**红线：** packing / Bond 拓扑 / kn/ks / gap_tol / strip / loading / Projection / Proxy / C2 form / ATTACH spring 均不改
**做法：** 70 根 C01 边全留；仅当 rest 几何为 oblique_down 且 `fn<0` 时 **不把 Bond 力加到粒子**（`bond_fn` 仍记录）
**OUT：** `Result/BR2_Projection_PhaseAJ/` `Result/BR2_Projection_PhaseAJ_AJ1/`
**工具：** `tools/phase_aj_c01_counterfactual.py`

---

## 0. 因果句

> 只关掉 C01 斜向下压缩的传力（不删边），hop1 `ux_out` 在 first_break 由 −2.34e-9 翻成 **+9.24e-10**；hop2 同步翻正。AI 的来源判定被反事实确认：hop1 内向由 **down-oblique compression 传力** 造成，不是缺边、不是 C2/spring。

## 1. AJ0 只读账本（AD0/AI，不求解）

| 量 | AD0 | 去掉 24 根 down-comp Fout |
|---|---|---|
| c01_net | −214.5 | **+31.9** |
| hop1 Fout | −85.1 | **+161.2** |

账本预测：该组力足够翻转符号。

## 2. AJ1 求解器（拓扑不变）

| | AD0 | AJ1 |
|---|---|---|
| n_bond | 341 | 341 |
| n_mark down-oblique C01 | — | 36（runtime 仅 skip `fn<0`） |
| first_break step | 32011 | 32011 |
| hop1 ux_out | **−2.34e-9** | **+9.24e-10** |
| hop2 ux_out | −4.51e-10 | **+2.64e-11** |
| stored-fn c01_net | −214.5 | −288.9（未施加的压缩仍写入 dump） |
| **applied** c01_net | −214.5 | **+34.2** |
| AD_3 hop1_ux | 0 | **1** |
| AD_4 hop2_ux | 0 | **1** |
| AD_pass | 0 | 0（因 stored-fn c01 仍负，不宣称产品过门） |

## 3. 结论

verdict=**AJ_HOP1_UX_FLIP_BY_ZERO_DOWN_COMP_TRANSMIT**

> 最小传力反事实 **必要且充分** 于 hop1/hop2 水平外向运动学翻转。不是产品默认；skip-force 不是治疗路径。

STOP：把 AJ1 开关做成产品；删 down 键；改 packing/kn/C2/spring；判 M2。
OPEN（另令）：在保留全部 C01 边与真实 Bond 力的前提下，如何避免 down-oblique 压缩把内向力打到 hop1（连续运动传递，而非置零）。

*Phase AJ counterfactual. No M2. Not a product cure.*
