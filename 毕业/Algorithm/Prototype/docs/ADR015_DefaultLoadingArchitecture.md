# ADR015 — Default Loading Architecture

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted (Frozen)** — 2026-07-23  
**日期：** 2026-07-23  
**路径：** `Prototype/docs/ADR015_DefaultLoadingArchitecture.md`

```text
Status: Accepted (Frozen)

Purpose:
  Define Prototype's default loading architecture (how benchmarks are loaded).

Not:
  A single-benchmark validation record (that is ADR014).
```

---

## Purpose

定义 Prototype 的**默认加载架构**，而不是讨论某一个算例。

| ADR | 职责 |
|-----|------|
| **ADR015** | **Architecture** — 决定“怎么加载” |
| **ADR014** | **Validation** — 证明“这样加载能通过 BR1.5 验证” |

一句话：

> ADR015 是 Architecture；ADR014 是 Validation。

---

## Default Loading

默认验证加载：

```text
Rigid Plate Contact
```

用于：

* BR1
* BR2
* Mode I
* Beam
* 后续所有准静态 / 接触加载验证

实现实例（当前）：`contact_plate` + Rigid `PlateBody`（无球、仅接触）。

---

## Reference Loading

保留：

```text
Analytical Wall
```

定位：

```text
Reference Only
```

作用：

* 历史结果对照
* 回归测试
* 与旧版本比较

**不是默认验证方式。**

统一命名：

| 名称 | 角色 |
|------|------|
| Analytical Wall / BR1-Wall | Reference Only（Legacy） |
| Rigid Plate Contact / BR1.5 | Default + Validation Baseline |

---

## Frozen Interfaces

冻结下列加载侧接口（名称级规范；具体 API 可随实现演进，职责不可混入 Solver）：

```text
LoadGenerator
PlateBody
ContactManager
```

| 接口 | 职责 |
|------|------|
| **LoadGenerator** | 选择并驱动加载模式（默认 Plate；可扩展 Hammer / Roller / Multi-point） |
| **PlateBody** | 刚体加载体几何与运动学（Tet 可选；**禁止布球**；不参与共生耦合） |
| **ContactManager** | RigidBody → Contact → Specimen（FEM 节点 / DEM Free）；不写 Identity/Bond |

扩展规则：

* Impact Hammer、Roller、Multi-point Loading **一律从 `LoadGenerator` 扩展**
* **不得**为此修改 Solver / SYNC / Identity / Bond 职责边界

原则（继承 ADR014）：

> Rigid Body participates in contact only, not in symbiotic coupling.

---

## Out of Scope

ADR015 **不负责**下列内容（避免与验证 ADR / Generator ADR 重叠）：

| 排除项 | 归属（示例） |
|--------|----------------|
| Contact 罚算法细节 / 摩擦调参 | Contact 实现 / 算例笔记 |
| Bond 算法 | ADR012 Interaction |
| DEM Generator / Global packing | ADR010 + Generator |
| **Boundary Completion** | Generator 实现细节（未来可单独 ADR016 / Generator Strategy） |
| InterfaceBond / PF 拓扑 | ADR012 |
| Transmission Chain 验证 | **ADR014** Phase 2 |
| BR1-class 收敛 / gap_u / dt×h 扫描 | **ADR014** Phase 3 + scan 报告 |
| SYNC / LAG 时间格式 | ADR005 |

Boundary Completion **不得**写入 ADR015。

---

## Relationship

```text
ADR015
(Default Loading Architecture)
        │
        │  规定：默认用 Rigid Plate Contact
        ▼
ADR014
(BR1.5 Validation)
        │
        │  证明：该加载下传力链 + BR1-class 门禁
        ▼
Phase 2 PASS (Transmission Chain)
Phase 3 PASS (BR1-class)
dt×h scan: stable window documented
```

读文档时：

* **ADR015** → “怎么加载”（架构规范）  
* **ADR014** → “这样加载能否通过验证”（证据与门禁）

---

## Applicable Benchmarks

后续基准应默认走 ADR015 加载入口，而不是各写一套解析 Wall：

```text
BR1 / BR2 / Mode I / Beam / Future contact-based benchmarks
        │
        ▼
LoadGenerator (default = Rigid Plate Contact)
        │
        ▼
ContactManager → Specimen
```

Wall 路径仅在显式要求 Reference 对照时启用。

---

## Evidence (pointer only)

验证证据集中在 ADR014，不在此重复展开：

* `docs/ADR014_ContactLoadingFramework.md`
* `Result/BR1_5/phase2_contact_check.txt`
* `Result/BR1_5/phase3_br1_check.txt`
* `Result/BR1_5/scan/SCAN_dt_h_Report.md`（Numerical Stability Window）

---

## Related

* `ADR014_ContactLoadingFramework.md` — Validation  
* `FREEZE_v0.2_ARCHITECTURE.md` — Generator / Identity / Interaction / Solver 冻结  
* `ADR_INDEX.md`
