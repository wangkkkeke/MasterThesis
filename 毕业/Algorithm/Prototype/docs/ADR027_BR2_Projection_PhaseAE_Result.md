# ADR027 — Phase AE: ATTACH→hop1 Reference Geometry

**状态：** COMPLETE — AE PASS
**日期：** 2026-08-13
**数据：** Z1 全部 70 根 ATTACH→hop1（`u3_cross_0_1_pairs.csv`）
**红线：** 不改 Bond/packing/kn/Proxy；不跑完整 BR2；不判 M2
**OUT：** `Result/BR2_Projection_PhaseAE/report/`

---

## 0. 因果句

> All 70 ATTACH→hop1 rest geometries elongate under pure outward ATTACH displacement; bond_compute_force gives tension and hop1 outward force. Reference L0/geometry is NOT inverted. The AD residual NET_IN is not a single-bond reference-config bug.

## 1. AE1 纯几何

ATTACH 外移 `δ·sx`（δ=1e-5），hop1 固定：

| | 结果 |
|---|---|
| n_pairs | 70 |
| dL > 0 | **70** |
| dL < 0 | 0 |
| AE1 | **PASS** |

## 2. AE2 单步力学

同一位移 + `bond_compute_force`：

| | 结果 |
|---|---|
| fn > 0 (tension) | **70** |
| fout_hop1 > 0 | **70** |
| AE2 | **PASS** |

硬门 `ΔL>0` / `fn>0` / `fout_hop1>0`：**全 PASS**。

## 3. 解读

| 假设 | 判定 |
|---|---|
| 参考构型使外向 ATTACH 先压缩 | **否**（AE FAIL 未发生） |
| 单键力核/几何与 FEM 外向一致 | **是** |

结合 AD：`F_interface` 可到 +689 而 `c01` 仍负 → 断点在**多键同时受载下的力平衡 / 巴西竖向运动学与斜向键竞争**，不是单键 L0 反号。

## 4. 结论

overall=**AE_PASS_REF_GEOM_OK**。

STOP：Boundary clamp 分支；单键参考构型嫌疑。
OPEN（另令）：多键力平衡 / BR 竖向运动学下 ATTACH→hop1 压缩竞争（仍不改 packing/kn/Proxy）。

*Phase AE geometry. No M2.*
