# ADR027 — Phase AH: Multi-hop Kinematics FEM→ATTACH→hop1→hop2→CENTER

**状态：** COMPLETE（只读）
**日期：** 2026-08-13
**数据：** AD0 first_break step=32011；Particle/Bond/Mesh VTK；`bond_topology.csv`
**红线：** 不改 packing / Bond / kn/ks / gap_tol / strip / loading / Projection / Proxy / C2·ATTACH 力公式；不判 M2；不做治疗
**OUT：** `Result/BR2_Projection_PhaseAH/report/`
**工具：** `tools/phase_ah_multihop_kinematics.py`

---

## 0. 因果句

> FEM/ATTACH 层运动学仍与巴西场同号（uy_match=1；hop0 ux_out>0），连续运动学首次失真发生在 ATTACH→hop1：`cross_0_1` 净压缩（fn_sum≈−303，50/18）并把 hop1 的 ux_out 翻成内向。中心水平键在 first_break 仍以拉伸为主（7/9）；仅 2 根 `cross_1_2` 已受压，属下游症状，不是首次失真层。

## 1. 拓扑范围

| 项 | 值 |
|---|---|
| max_hop | **2**（无 hop3+） |
| 链 | FEM → ATTACH(hop0) → hop1 → hop2/CENTER |
| 中心水平键 | 9 根：`cross_1_2`×6 + `within_2`×3 |

## 2. 各 hop 粒子运动学

| hop | n | ux_out_mean | ur_mean | ut_mean | FEM ur | uy_match |
|---|---|---|---|---|---|---|
| 0 ATTACH | 36 | **+4.89e-9** | -6.40e-8 | ~0 | -3.38e-7 | **1.000** |
| 1 | 38 | **-2.34e-9** | -5.88e-9 | ~0 | -6.41e-7 | 0.947 |
| 2 | 38 | -4.51e-10 | -4.00e-10 | ~0 | -6.44e-7 | 0.895 |

**FIRST ux_out 符号翻转：hop0 → hop1。**

## 3. 各 role 键运动学（du·n / stretch / fn）

| role | alive | du_n_mean | dL_geom_mean | fn_sum | fn+/fn− |
|---|---|---|---|---|---|
| **cross_0_1** | 68/70 | **-1.50e-8** | **-1.50e-8** | **-303.3** | 18/50 |
| within_1 | 36/36 | -1.63e-9 | -1.63e-9 | -17.1 | 10/26 |
| cross_1_2 | 110/110 | -2.24e-9 | -2.24e-9 | -72.8 | 42/68 |
| within_2 | 91/91 | -4.74e-10 | -4.74e-10 | -12.6 | 33/58 |

**FIRST path-role 净压缩：`cross_0_1`（路径上最早一层）。**

注：Bond VTK 的 L/L0 同精度截断；`dL` 取 `stretch*L0`，几何对照用粒子 VTK `dL_geom`（与 AG 一致）。

## 4. 中心水平键（理论应拉伸）

| | n |
|---|---|
| 总数 / 存活 | 9 / 9 |
| 实际拉伸 | **7** |
| 实际受压 | **2**（均为 `cross_1_2`，hop1↔hop2） |
| `within_2` 受压 | **0** |

→ 中心键“理论拉伸→实际受压”的**最早出现 hop 界面** = **hop1→hop2（cross_1_2）**；但幅值 ~1e-6，相对 `cross_0_1` 的 −303 可忽略。

## 5. 结论

verdict=**AH_FIRST_DISTORT_HOP0_TO_HOP1**

first_distort_layer=**ATTACH→hop1（cross_0_1）**

> FEM→DEM 连续运动学首次失真层级 = **hop0→hop1**，不是 hop1→hop2，也不是盘心 `within_2`。与 AG（巴西竖向在斜向键上的方向选择）同层闭合。

STOP：改 packing / kn / Boundary clamp / 删键 / 调 C2 form / 判 M2。
OPEN（另令）：在**不改冻结红线**前提下，处理 ATTACH→hop1 连续运动传递（Phase N 遗留的条带内部路径），而非中心键修补。

*Phase AH multihop kinematics. No M2. No cure.*
