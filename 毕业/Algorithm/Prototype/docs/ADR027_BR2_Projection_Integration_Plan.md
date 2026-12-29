# ADR027 — BR2 Projection Integration / Physical Acceptance（计划）

**状态：** **Accepted — PA PASS completed**（2026-08-10）  
**结果：** `docs/ADR027_BR2_Projection_Integration_PA.md` · `Result/BR2_Projection_PA/`  

下一问题（另令）：Projection vs Proxy **物理一致性对照**  
（`docs/ADR027_BR2_Projection_vs_Proxy_Compare_Plan.md`）。  
**不**删 Proxy、**不**改默认。

---

## 0. 与 P5.2 的边界

| P5.2（已收口） | 本阶段 |
|----------------|--------|
| Projection 有力 / 无 Proxy 可跑 | DEM 局部与 FEM 远场连接 + **破坏位置** |
| enable 门控 | 完整证据链八门 |

**5.2 PASS ≠ 本阶段自动通过；本阶段已另跑正式 strip 几何并通过。**

---

## 1. 验收靶心（已用门禁 6–7 对齐）

```text
FEM       DEM        FEM
───────┬────────┬───────
       │  DEM fracture / crack   ← PASS (region=0, iface_breaks=0)
```

---

## 2. DoD

* [x] 算例身份与网格源冻结（`disk_br15.msh`）  
* [x] `n_proxy` / Projection 模式写入报告  
* [x] first_break / crack 空间分类硬门禁  
* [x] PC 与 PP break 分表（PC NEVER；bond_break.csv）  
* [x] 反力曲线与平衡检查入库（松门槛显式）  
* [x] **未**把「有 PC 力」当成唯一通过条件（八门全过）  

---

## 3. 执行令（已执行）

> 执行 **BR2 Projection Integration / Physical Acceptance**：…  

---

*Plan completed with PA PASS.*
