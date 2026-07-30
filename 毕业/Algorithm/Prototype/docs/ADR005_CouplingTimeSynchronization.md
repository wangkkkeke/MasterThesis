# ADR005 — Coupling Time Synchronization（Prototype 文档集）

**类型：** Architecture Decision Record（Prototype / RN011 文档集编号）  
**状态：** Accepted（设计冻结）  
**日期：** 2026-07-22  
**路径：** `Prototype/docs/ADR005_CouplingTimeSynchronization.md`

**全局 Canonical：** 见 `毕业/Algorithm/ADR008_CouplingTimeSynchronization.md`  
（Algorithm 根目录 ADR005 已占用 Mass/Size/Clip；本文件为 Prototype 侧同主题条目。）

---

## 一句话决策

Proxy→FEM 耦合反力必须在同一时间层进入 FEM 显式积分；禁止默认使用“Bond(n) → FEM(n+1)”滞后消费。

## 证据摘要

| 阶段 | 结论 |
|------|------|
| J1 | `e_v=0`，`P_map ≡ P_proxy`（空间映射 PASS） |
| J3 | 单 Tet+Proxy+Free 仍爆（与 Brazilian 无关） |
| K0 | lag：能量爆炸 |
| K1 | sync：能量有界 |

## 正式规格

见 `../CouplingAlgorithm_v2.md`（Symbiotic Explicit Coupling Loop v2）。

## 实现约束

- 暂不无 Sync 静默覆盖旧 driver；经 `coupling_set_time_mode()` 开关切换。  
- 验证顺序：J3 → Cantilever → BR1。  
- 通过前：默认保持 LAG，便于对照；通过后：默认 SYNC。

## 验证快照（2026-07-22）

- J3/`coupling_step`：LAG 爆炸 / SYNC 有界 — **因果锁定成立**。  
- BR1 SYNC：Check 8 No Energy Birth — **PASS**；平衡/界面门禁未全绿。  
- 默认模式：**仍为 LAG**（不全绿前不翻默认）。
