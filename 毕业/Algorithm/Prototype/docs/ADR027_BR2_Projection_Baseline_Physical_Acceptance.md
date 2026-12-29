# Projection BR2 Baseline Physical Acceptance — Phase A

**状态：** **Phase A COMPLETE — M1 PASS / M2 FAIL / M3 INCOMPLETE**（2026-08-12）  
**计划：** `docs/ADR027_BR2_Projection_Baseline_Physical_Acceptance_Plan.md`  
**驱动：** `driver/driver_br2_projection_baseline_a.c`  
**OUT：** `Result/BR2_Projection_Baseline_A/`  
**固定参：** Projection+NEVER · Bond-led · kn=E·sp · ks=0 · Ft=50 · U_MAX=2.5e-3 · T_RAMP=5e-4 · DT=1e-8  
**纪律：** 未调参、未追 Proxy 峰；Phase B 未开。

---

## 0. 三层门（分开判）

| 层 | 结果 | 含义 |
|----|------|------|
| **M1 架构门** | **PASS** | 破坏在 DEM 内；`iface_breaks=0`；PC NEVER |
| **M2 裂纹门** | **FAIL** | 首裂**不在**圆心附近；虽沿条带竖直走廊扩展 |
| **M3 力学门** | **INCOMPLETE** | 已有 P–δ + `σ_t,eq=2P/(πDT)`；无直径 Hondros 场硬门 |

> 中间结果有价值：Projection 架构目标成立，但**当前基线尚未达到“中心萌生”的裂纹验收。**

---

## 1. 四问答案

| # | 问题 | 答案 |
|---|------|------|
| 1 | first_break 是否 DEM 内部 | **是**（region=0；iface=0） |
| 2 | 首裂距圆心 | **r=3.55e-2，r/Rd=0.710**；(x,y)=(1.00e-2, 3.41e-2) — **偏加载端，非盘心** |
| 3 | 是否竖直直径方向 | 断键 **100%** 落在 \|x\|≤BAND 走廊；路径沿条带竖向，但**萌生点偏外** |
| 4 | P–δ vs 解析 | 曲线含 `sigma_t_eq`；peak_load=1.397e5 → peak_σ_t,eq≈1.78e8；**绝对 Hondros 场未做 → M3 INCOMPLETE** |

硬观察量：

* `iface_corridor_breaks = 0`  
* `first_break` DEM  
* VTK：`Crack_step_*.vtk`（含 first_break 帧 32813）  
* `curve/force_displacement.csv`（含 `sigma_t_eq`）  
* `report/first_break.csv`

---

## 2. 对你 / 老师说法的含义

* **不是**“Projection 又在界面先裂”——界面仍为 0。  
* **是**“DEM 内首裂靠近加载端（\|y\| 大），不是盘心”。  
* 因此老师关于 **kn/ks 偏小** 或 **加载过快** 导致外漂/接触异常的猜想，**有理由作为 Phase B**，但须另令；本基线已固定参照。

---

## 3. 与 Proxy 对比（提醒）

Proxy 默认 PF 先裂 → 你已否决作裂纹验收。  
本基线：DEM 内破坏成立（M1），中心萌生未成立（M2）。

---

## 4. 下一步（计划已冻结，未执行）

**Phase B — DEM 内首裂位置归因**（参数敏感性，非优化）：  
`docs/ADR027_BR2_Projection_PhaseB_FirstBreak_Sensitivity_Plan.md`

```text
B2 加载速度（先做）→ B1 kn/ks → M3 Hondros（并行）
```

判读：支持 / 部分支持 / 不支持 —— 不预设老师假设成立。

---

*Phase A closed as evidence. Default code path unchanged in this step; acceptance narrative prefers Projection over PF-first Proxy.*
