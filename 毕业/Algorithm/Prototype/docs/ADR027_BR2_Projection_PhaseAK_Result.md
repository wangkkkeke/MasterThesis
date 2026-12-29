# ADR027 — Phase AK: FEM→DEM Internal Kinematic Path — Counterfactual + Design Gate

**状态：** COMPLETE（AK-1 诊断；非产品、非 Proxy）
**日期：** 2026-08-13
**红线：** packing / Bond topology / kn/ks / 加载 / Proxy=0 / CAP-N′ 冻结；不删键；不判 M2
**做法：** 诊断 driver 仅对 hop1 施加由界面 FEM 外推的巴西水平伸长 `u=eps·x`（条带内无 FEM 节点；`eps` 取界面 `|ux/x|`）。hop2/center 仍 FREE。
**OUT：** `Result/BR2_Projection_PhaseAK/` `Result/BR2_Projection_PhaseAK_AK1/`
**工具：** `tools/phase_ak_kinematics_gate.py`

---

## 0. 因果句

> 给 hop1 正确的巴西水平运动学后，hop2 `ux_out` 翻正，盘心水平键 9/9 分离、`fn_mean=+2.09`。Bond 网络能承载水平拉伸。问题锁定为 **FEM→DEM 条带内部运动学未建立**，不是网络本身。

## 1. AK-1 结果（first_break）

| 量 | AD0 | AK1 |
|---|---|---|
| hop1 ux_out | −2.34e-9 | **+2.80e-8**（驱动） |
| hop2 ux_out | −4.51e-10 | **+3.54e-9** |
| center sep/app | 8/10 | **12/7** |
| center horiz 9 键 | 7 sep / 2 app | **9/0 sep** |
| center fn_mean | −0.26 | **+2.09** |
| c01_net | −214 | −260（竖向选择仍在；非本门） |

AD_3/4/5 = 1/1/1。AD_pass 仍 0：iface/c01 不是本阶段门。

## 2. 结论

verdict=**AK_NETWORK_CARRIES_BR_TENSION**

> 当前 DEM Bond 网络本身 **能** 传入并保持 Brazilian 水平拉伸。AJ 删/跳过压缩键不是因为网络坏了，而是 hop1 运动学错了。

STOP：再 AJ 跳过压缩键 · immortal · kn/packing/strip/gap/loading · C2 form 扫描 · 改 Bond · 把 hop1 位移绑定做成产品 Proxy。
OPEN（另令）：**C4 双向条带传力/等效应变路径**（非位移绑定），让 FEM 连续场穿过 ATTACH 进入 hop1 而不把球变成 Proxy。

*Phase AK-1 diagnostic. No M2. Not a product cure.*
