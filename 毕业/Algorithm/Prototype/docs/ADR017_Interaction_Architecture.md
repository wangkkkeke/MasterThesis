# ADR017 — Interaction Architecture: Result-Based Coupling Design

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Proposed** — v1.0  
**评审：** **Review PASS**（2026-07-28；待 Target BR2 垂直切片后晋升 Accepted）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/ADR017_Interaction_Architecture.md`

```text
Status: Proposed
Version: v1.0
Review: PASS (2026-07-28)

Promotion to Accepted:
  Target BR2 vertical slice (Representation → Interaction Result → Assembly) PASS

Purpose:
  Freeze Interaction-layer data flow, responsibility boundaries, and decoupling
  between Contact / Bond / Boundary and Solver Assembly.

Not:
  C API names, SoA field layouts, enums, contact search algorithms, or
  Boundary geometry discretization details (deferred to later ADRs / engineering).

Related:
  - Architecture Freeze v1.0 (Data / proto_soa.h)
  - ADR018 SoA Compliance Rule (Proposed)
  - BR2_Symbiotic_Interface_Diagnosis.md §7.9 (Architecture Freeze)
  - ADR005 Coupling Time Synchronization
  - ADR012 Interaction Policy
  - ADR015 Default Loading Architecture
  - ADR016 Prototype Loading Architecture (BR2 baseline)
```

---

## 1. Context

### 1.1 What is already frozen

| Layer | Status | Document |
|-------|--------|----------|
| **Data Architecture (SoA)** | **Frozen** — v1.0 | `proto_soa.h`, Algorithm Specification §3 |
| **Loading motion / Driver orchestration** | **Frozen** | ADR015, ADR016 |
| **Interaction Policy (Bond kinds, PF/FF)** | **Frozen** | ADR012 |
| **Interaction Architecture (responsibilities)** | **Not frozen** | **This ADR** |

BR2 NoBC Elastic 对照（`contact_diagnostics.csv`）表明：在当前实现下，关闭 Boundary Completion 后 **Contact 层无法建立传力链**（`contacts=0`, `Reaction≈0`）。根因不是 PF/Bond/DEM 本构，而是 **Interaction 层直接依赖 Particle 子集并写 Solver DOF**，且 **Boundary 未作为 Interaction graph 中的实体**。

`BR2_Symbiotic_Interface_Diagnosis.md` §7.9 已从诊断文档冻结了架构原则（公理、Rule、职责）。本 ADR 将其提升为 **Prototype 级 Interaction Architecture 决策记录**，供后续工程实现与算例扩展引用。

### 1.2 Problem statement

Legacy path（`contact_plate.c` 等）将下列职责合并在 Contact 内：

1. 几何搜索与判定  
2. 本构响应（罚刚度等）  
3. **直接修改** `node_f*` / `sphere_f*`  
4. 针对 Plate 的**特殊分支**（`PlateContact` 配置 + FREE-only DEM 遍历）

后果：

* NoBC 时载荷链在 Contact 层中断；BC 成为事实上的载荷入口。  
* 无法统一容纳 FEM face、DEM particle、Rigid Boundary、InterfaceBond 等相互作用。  
* Mode I / 断裂后新自由面接触将迫使 Contact 模块无限膨胀。

---

## 2. Architectural principles (inherited from §7.9)

本节引用 §7.9，不在此重复推导。ADR017 **采纳**下列冻结原则作为决策前提：

### 2.1 Physical axioms

**Axiom 1 — Boundary Definition**

> Boundary 是 Body 与外部环境发生相互作用的物理外露几何。Boundary 不属于任何具体物理过程（如 Contact），而是 Body 的几何属性。

**Axiom 2 — Boundary Evolution**

> Boundary 始终由当前 Body 的外露几何唯一确定；当 Body 的几何拓扑发生变化时，Boundary 随之更新。

**Scope**

> Body 的定义、识别、分裂、合并不属于 Boundary 系统；Boundary 默认 Body 已存在。

### 2.2 Architecture rules

**Rule 1 — Dependency Rule**

> Contact 的唯一合法几何输入（Geometric Input）为各 Body 的 Boundary Representation；Contact 不得直接依赖 Particle、Element 或其他求解器内部对象。

**Rule 2 — Responsibility Rule**

> Contact 的职责止于几何相互作用（Interaction Result）；不得直接修改任何求解器自由度；Interaction Result 到求解器自由度的转换由独立的 **Interaction Assembly** 层负责。

**Representation note**

> Boundary 是几何概念；Representation 是计算机中的离散表达。两者一一对应，但不是同一个对象。

**Layer communication**

> 任何上层不得直接绕过相邻抽象层访问更底层对象。

### 2.3 Architecture validation (acceptance at design review)

> 任何新的 Interaction 实现，若需要直接访问 Particle、Element 或 Solver DOF，则视为违反本架构，应重新进行架构评审，而不是通过实现绕过约束。

---

## 3. Decisions

### Decision 1 — Interaction modules do not directly modify Solver state

**废弃（Legacy）：**

```text
Contact
  |
  +--> node_force[]
  |
  +--> sphere_force[]
```

**采纳（Target）：**

```text
Contact / Bond / Boundary Interaction
              |
              v
     Interaction Result Layer
              |
              v
       Force Assembly Layer
              |
              v
 FEM DOF / DEM DOF update (residual / integration)
```

Interaction 模块**不得**在时间步内直接写入 FEM 节点力数组或 DEM 球力数组。Solver 仅通过 Assembly 消费已装配的力/约束贡献。

---

### Decision 2 — Interaction Result is the sole exchange layer between Interaction and Solver

所有**相互作用**（不限于 Contact）在进入 Solver 之前，必须经 **Interaction Result** 表达。

**允许的来源（概念层，非穷举 API）：**

| Source | Examples |
|--------|----------|
| **Contact** | Sphere–Sphere; Sphere–Boundary; FEM–Boundary; FEM–FEM (future) |
| **Bond** | Particle Bond (FF); InterfaceBond (PF) |
| **Boundary** | Rigid surface interaction (Plate, Wall, future actuator) |

**Interaction 层负责：**

* detection（谁与谁作用）  
* geometry（接触几何量：法向、间隙、接触点等）  
* constitutive response（罚函数、键本构、约束量等）  
* **generation of interaction measures**（写入 Interaction Result）

**Interaction 层不负责：**

* FEM residual assembly  
* DEM time integration  
* velocity / displacement update  
* 直接修改 Solver SoA 力数组

**Interaction Result（概念组成，不冻结字段名）：**

| 组成部分 | 含义 |
|----------|------|
| **Contact Geometry** | 接触点、法向、侵入/间隙等 |
| **Interaction Measure** | 力、力矩、势、冲量、约束量等（**力只是其中一种**） |
| **Metadata** | 参与实体引用（Body / Boundary / Representation 句柄）；**不含** Node/Sphere/Tet 内部索引作为 Contact 的输入依赖 |

---

### Decision 3 — Boundary is an Interaction entity, not a loading shortcut

**冻结：**

> **Boundary is not a loading option; Boundary is a physical interaction entity.**

**Legacy 心智模型（废弃为 Target 路径）：**

```text
PlateContact (config)
    |
    | special-case branch
    v
Contact 直接扫 FREE Particle
```

**Target 心智模型：**

```text
RigidBody (Body, Scope 外输入)
      |
Boundary (Axiom 1–2)
      |
Boundary Representation
      |
Interaction Search
      |
Interaction Result
```

Plate、Wall、future actuator 等统一进入 **Representation 层** 作为 Boundary 的离散描述；Contact **不**因「是 Plate」而获得特殊粒子遍历逻辑。

这直接解释 BR2 NoBC：`Boundary` 未进入 Interaction graph 时，即使几何邻近（GeomProbe），**机械接触**仍可为零。

---

### Decision 4 — Assembly is the isolation layer between Solver and Interaction

新增逻辑层（概念名，**非**冻结目录或文件名）：

```text
interaction/   → 产生 Interaction Result
assembly/      → 将 Interaction Result 映射到 Solver DOF
```

**Assembly 职责：**

* 读取 Interaction Result  
* 根据参与实体类型，将作用量写入正确的 Solver 通道，例如：  
  * Sphere → `sphere_f*`（或等价 DEM 力通道）  
  * Node → `node_f*`（或等价 FEM 力通道）  
  * RigidBody → reaction / 运动学约束通道（**不**默认装配进可变形体 DOF）

> **RigidBody interaction contribution is not assembled into deformable solver DOF unless explicitly defined by a future constraint formulation.** Plate 有运动输入与 reaction 测量，但不是 FEM Node DOF。  
* **唯一**允许接触 Solver SoA 力数组的 Interaction 管线出口

Contact / Bond **不得**绕过 Assembly。

---

## 4. Frozen data flow

```text
                 FEM Solver
                    ^
                    |
               Force Assembly
                    ^
                    |
          Interaction Result (SoA, concept)
                    ^
        +-----------+-----------+
        |           |           |
    Contact       Bond      Boundary
    Search        Model     Interaction
        |           |           |
        +-----------+-----------+
                    ^
                    |
           Representation Layer
    (Sphere / Node / Boundary / RigidBody representations)
                    ^
                    |
              Body (input; Scope 外)
```

**读图规则：**

* 数据**向上**汇聚为 Interaction Result；**向下**仅 Assembly 触及 Solver DOF。  
* Representation 层只描述几何；不承载 Solver 积分状态。  
* Bond 与 Contact 在 Interaction Result 层**汇合**，避免 PF/FF 与 Plate 各走特殊分支。

---

## 5. Relationship to existing ADRs

| ADR | Relationship |
|-----|----------------|
| **ADR012** | Bond **本构策略**仍冻结；ADR017 规定 Bond **输出**须经 Interaction Result → Assembly，不改变键断裂准则本身。 |
| **ADR015 / ADR016** | **Motion / Driver / Reaction 测量**仍冻结；ADR017 **细化** Contact 职责：Legacy `contact_plate` 写力路径与 ADR016 模块表冲突处，以 **Legacy** 标记，新算例不得扩展。 |
| **ADR005** | 时间同步（LAG/SYNC）不变；Assembly 消费 Interaction Result 的时机须与 ADR005 一致（具体调度属工程设计，本 ADR 不冻结）。 |
| **§7.9** | 本 ADR 的规范来源；冲突时以 **ADR017 + §7.9** 为准。 |

ADR017 **不撤销** ADR015/016 的「默认 Rigid Plate Contact 加载」决策；它规定 **实现该加载的 Interaction 管线**应演进为 Result-Based，而非继续在 Legacy Contact 内堆分支。

---

## 6. Legacy path

下列实现保留为 **Legacy Interaction Path**，仅供已有冻结算例回归与对照：

| Artifact | Role |
|----------|------|
| `contact/contact_plate.c` | Plate penalty → 直接写 `node_fy` / `sphere_fy` |
| `contact/contact_wall.h` | Wall penalty → 直接写 FEM/DEM 力（Reference 路径） |
| `dem_boundary_completion.c` | 当前事实上的 **Boundary Representation 实现**（非 Boundary 定义）；见 ADR018 §7.2 |

**Legacy 约束：**

* **不**新增功能；**不**扩展 FEM face contact；**不**扩展 DEM corridor contact 新分支。  
* **不**在新算例（含 BR2 NoBC 修复、Mode I、3D benchmark）上依赖 Legacy 路径的新逻辑。  
* 修复 NoBC / 新接触类型须在 **Target Interaction Architecture** 下新建模块，而非修改 Legacy 语义。

---

## 7. Benchmark mapping (BR2 / Mode I)

### 7.1 BR2 (Target)

```text
Plate (RigidBody)
  → Boundary Representation
  → Contact Search
  → Interaction Result
  → Reaction / Force Assembly
  → FEM + DEM Solver
```

### 7.2 Mode I (Target)

```text
InterfaceBond  ──┐
DEM contact    ──┼──► Interaction Result ──► Unified Assembly ──► Solver
FEM boundary   ──┘
```

PF/FF/Bond、FEM face、DEM particle、Plate **共用** Interaction Result → Assembly，**禁止**为 Mode I 单独增加「写 DOF 的 Contact 分支」。

---

## 8. Explicitly not frozen in ADR017

以下留待后续 ADR 或工程设计，**本 ADR 不做决定**：

1. Interaction Result 的 SoA 字段数量、命名、容量策略  
2. Contact search 算法（N²、网格、宽相法等）  
3. Neighbor search 与 Representation 重建频率  
4. 并行 / GPU 数据布局  
5. Boundary geometry discretization（Sphere / Face / Node list / Surface mesh）  
6. Penalty vs Lagrange vs constraint 具体离散格式  
7. `proto/` 目录树与文件名  

---

## 9. Acceptance criteria (ADR017 complete when…)

| Criterion | Requirement |
|-----------|-------------|
| Contact 不直接写 DOF | Target 路径必须满足；Legacy 仅回归 |
| Interaction Result 层存在 | 概念 + 管线位置冻结；实现可分期 |
| Boundary 可参与 Interaction graph | Representation → Contact → Result |
| FEM/DEM 不依赖 Contact 内部实现 | 仅依赖 Interaction Result + Assembly |
| Legacy Contact 可冻结为 Legacy | 文档标记 + 禁止扩展 |

**Data Architecture：** SoA v1.0 仍为前置条件（见 ADR018，待写）。

---

## 10. Consequences

### Positive

* 解释并修复 BR2 NoBC 类问题有统一架构语言（Rule 1/2，Boundary entity）。  
* Mode I、断裂后自由面、FEM–DEM 混合接触可扩展而不膨胀 `contact_plate.c`。  
* Solver、Interaction、Representation 可独立演进与测试。

### Negative / cost

* 短期需 **Phase 0.5** 架构重构（Representation、Interaction Result、Assembly），不能仅靠算例参数修补。  
* Legacy 与 Target 双路径并存期间，文档与驱动须显式标注所用路径。

### Recommended next steps

1. **ADR018** — SoA Compliance Rule（含 Observation Buffer 例外）  
2. 工程设计 — Boundary Representation 数据组织（在 ADR017 约束下，不修改本 ADR 原则）  
3. Target 路径最小垂直切片（例如 BR2 Elastic Plate–Specimen）验证 Interaction Result → Assembly

---

## 11. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Proposed** | 初稿；架构约束 only；无 C API |

---

**End of ADR017**
