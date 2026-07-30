# ADR021 — Interaction Assembly Design

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Proposed** — v1.0  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/ADR021_Interaction_Assembly_Design.md`

```text
Status: Proposed
Version: v1.0

Purpose:
  Freeze the responsibility and data flow of converting Interaction Result
  into Solver contributions — who may write DOF, and how EntityRef maps
  to solver channels.

Not:
  FEM assembly algorithms, DEM integration schemes, timestep selection,
  mass update, LAG/SYNC scheduling (ADR005), C API, or specific mapping tables.

Related:
  - ADR017 Interaction Architecture (Proposed, Review PASS)
  - ADR018 SoA Compliance Rule (Proposed, Review PASS)
  - ADR019 Boundary Representation Design (Proposed, Review PASS)
  - ADR020 Interaction Result Data Design (Proposed, Review PASS)
  - ADR005 Coupling Time Synchronization
  - BR2_Symbiotic_Interface_Diagnosis.md §7.9
```

---

## 1. Context

### 1.1 Upstream ADRs

| ADR | 冻结内容 |
|-----|----------|
| **ADR017** | Interaction **不写 DOF**；止于 Interaction Result |
| **ADR018** | Solver 状态与 Interaction Result 分域；SoA + typed ID |
| **ADR019** | Contact 几何输入仅为 Boundary Representation |
| **ADR020** | Interaction Result 是 Interaction 与 Assembly 的 **唯一契约** |

### 1.2 Gap this ADR closes

ADR020 冻结了 **交换对象**；本 ADR 冻结 **谁消费 Result、如何写入 Solver**。

Legacy 路径：

```text
Contact ──────────► node_f / sphere_f
Bond    ──────────► sphere_f
```

Target 路径：

```text
Contact  ──┐
Bond     ──┼──► Interaction Result ──► Assembly ──► Solver state
Boundary ──┘
```

若缺少 Assembly 层冻结，BR2 垂直切片设计时容易：

* Contact 再次直接写 `node_f*`  
* Bond 旁路 Result 写 `sphere_f*`  
* Plate reaction 与 FEM residual 混在同一模块  

本 ADR 只回答：**谁可以把 Result 变成 DOF**；不设计 FEM 单元装配算法、DEM 积分或时间步策略。

### 1.3 World boundary

```text
Interaction world                    Solver world
─────────────────                    ────────────
Contact, Bond, Boundary              node_f[], sphere_f[]
         │                                    ▲
         ▼                                    │
Interaction Result ──► Assembly ──────────────┘
         (ADR020)         (this ADR)
```

Interaction 模块 **不需要**知道 `sphere_f[]` 数组地址或 FEM shape function；Assembly **不需要**判断接触间隙或 Bond 断裂准则。

---

## 2. Layer position

```text
Boundary Representation (ADR019)
        |
        v
Contact / Bond / Boundary Interaction (ADR017)
        |
        v
Interaction Result SoA (ADR020)
        |
        v
Interaction Assembly  ← this ADR
        |
        v
FEM / DEM Solver DOF (proto_soa.h)
        |
        v
Solver update (ADR005)
```

**读图要点：**

* Assembly 是 Interaction Result 与 Solver 状态之间的 **唯一写入门**。  
* Solver 时间推进（积分、SYNC、LAG）归 **ADR005**；本 ADR 只冻结 **Result → DOF 贡献** 的职责与顺序关系。  
* Reaction / constraint 通道也是 Assembly 输出的一种，不是 Contact 私有副作用。

---

## 3. Decisions

### Decision 1 — Assembly is the only Solver write gateway

**Statement**

> **Assembly 是将 Interaction Result 转换为 Solver 状态更新的唯一模块；禁止 Contact、Bond、Boundary Interaction 或 Driver 直接写入 Solver 自由度累加器。**

**禁止：**

```text
Contact  ──► node_fx
Bond     ──► sphere_fx
Driver   ──► node_fy  (载荷应经 Interaction → Result → Assembly)
```

**允许：**

```text
Contact  ──► Result
Bond     ──► Result
Boundary ──► Result
                |
                v
            Assembly ──► node_f / sphere_f / reaction channel
```

**与 ADR017 Rule 2 对齐**

ADR017 Responsibility Rule：**Contact 止于 Interaction Result**。本 Decision 补全下游：**Assembly 始于 Interaction Result，终于 Solver 贡献**。

**Driver 边界**

Driver 负责调度与观测；**不得**为便利在 Driver 内对 `node_f*` / `sphere_f*` 做相互作用力装配。Legacy BR2 Elastic 中 `contact_plate_apply` 直写力数组属于 **待替换路径**，非 Target 范式。

---

### Decision 2 — Assembly performs entity-to-DOF mapping

**Statement**

> **Assembly 负责将 Interaction Result 中的 EntityRef 与 Interaction Measure 映射到对应 Solver 通道；Interaction 层不得解析 Solver 内存布局。**

**Interaction Result 只知道（ADR020）：**

```text
EntityRef A, EntityRef B
Geometry, Measure, State
```

**Assembly 负责：**

| EntityRef 类型（概念） | Assembly 映射目标（概念） |
|------------------------|---------------------------|
| **Sphere** | DEM 力通道（如 `sphere_fx[]`） |
| **Node** | FEM 残差/力通道（如 `node_fx[]`） |
| **Boundary** | Reaction / constraint 通道 |
| **RigidBody**（未来） | 刚体广义力通道 |

**示意：**

```text
Sphere id=102  ──►  sphere_f[102*3 + axis]
Node   id=33   ──►  node_f[33*3 + axis]
Boundary id=5  ──►  reaction accumulator for boundary 5
```

**Interaction 不需要知道：**

* `sphere_force` 数组基址与 stride  
* `node_force` 布局或与单元自由度映射  
* FEM shape function 或单元装配细节  

FEM 单元刚度/质量装配 **不属于**本 ADR 的 Interaction Assembly；那是 Solver 内部或独立 FEM 模块职责。本 ADR 的 Assembly 仅处理 **来自 Interaction Result 的外力/约束贡献**。

---

### Decision 3 — Assembly does not compute interaction physics

**Statement**

> **Assembly 执行贡献的转换与分发，不计算相互作用物理（接触搜索、Bond 本构、摩擦判定、断裂准则、罚刚度选择等）。**

| Assembly 负责 | Assembly 不负责 |
|---------------|-----------------|
| 读取 Result 中的 Measure | 判断 contact gap 是否激活 |
| 按 EntityRef 写入 DOF 通道 | 计算 penalty force 大小 |
| 符号/方向约定（如反作用力配对） | Bond 损伤演化 |
| 可选：从 Result 聚合 reaction 标量 | 摩擦历史更新 |
| 多源 Result 贡献的累加顺序（工程） | 接触对搜索 |

**错误路径：**

```text
Assembly
  |
  +-- 判断 gap < 0
  +-- 计算 kn * penetration
  +-- 写入 sphere_f
```

**正确路径：**

```text
Contact
  |
  +-- search + constitutive
  |
  v
Result (force already in Measure)

Assembly
  |
  +-- apply force to DOF channels
```

Bond 力在 `bond_compute_force`（或 Target Bond 模块）内 **算完** 写入 Result；Assembly **只分发**，不重新本构。

---

### Decision 4 — Entity-type dispatch belongs to Assembly

**Statement**

> **根据 EntityRef 的 entity_type 选择映射策略的责任在 Assembly；Interaction 模块写入 Result 时只标注类型与 ID，不做 Solver 通道分支。**

**概念 dispatch（非 C enum）：**

```text
EntityRef
  |
  +-- Sphere    --> DEM force channel
  +-- Node      --> FEM residual channel
  +-- Boundary  --> reaction / constraint channel
  +-- RigidBody --> rigid-body force channel (future)
```

**动机**

* Contact 可能产生 Sphere–Boundary 对：一侧 Sphere、一侧 Boundary，Assembly 分别映射到 `sphere_f` 与 reaction。  
* PF InterfaceBond 可能连接 Sphere 与 Node：Assembly 按两端 EntityRef 类型双写。  
* 新增实体类型时，**扩展 Assembly dispatch**，而非修改 Contact 搜索或 Bond 循环。

**与 ADR020 Decision 3 分工**

| 层 | 职责 |
|----|------|
| **Interaction** | 写 `EntityRef {type, id}` + Measure |
| **Assembly** | 读 `type` → 选映射表 → 写 Solver |

`entity_type` 枚举全集 **本 ADR 不冻结**；仅冻结 **dispatch 归属 Assembly**。

---

### Decision 5 — Assembly ordering relative to Solver timestep

**Statement**

> **在每个求解步内，Interaction Result 的产生与填充必须先于 Assembly 对 Solver DOF 的写入，Assembly 对 DOF 的写入必须先于 Solver 状态更新（积分/求解）；本 ADR 冻结此先后关系，不冻结 LAG/SYNC/predictor-corrector 具体策略。**

**冻结的相对顺序：**

```text
(1) Interaction modules produce / update Result
(2) Assembly applies Result → Solver DOF contributions
(3) Solver update (integration / linear solve)
```

**不冻结（归 ADR005）：**

* LAG vs SYNC  
* FEM substep 与 DEM substep 交错  
* predictor / corrector 多阶段  
* 显式/隐式时间积分格式  

**含义**

即使 ADR005 采用交错耦合，**每一步内**「先写 Result、再 Assembly、再 Solver」的因果链不变；不得在同一耦合相位内让 Solver 积分后再用旧 Result 覆盖 DOF，除非 ADR005 明确定义该相位语义。

---

## 4. Assembly conceptual outputs

本 ADR **不冻结字段名**，冻结 **输出类别**：

| 输出类别 | 说明 |
|----------|------|
| **DEM force contribution** | 写入 `sphere_f*`（或等价 SoA） |
| **FEM force / residual contribution** | 写入 `node_f*`（或等价 SoA） |
| **Boundary reaction** | 刚体工具面、约束面的反力标量/向量（供 ADR016 Reaction 语义消费） |
| **Constraint impulse**（未来） | 经 Assembly 进入 Solver 约束通道，非 Contact 直写 |

Assembly **读取** Interaction Result；**写入** Solver 贡献缓冲区。不修改 Result 中的 interaction history（除非 ADR020 明确定义 Assembly 只读；默认 **Assembly 对 Result 只读**）。

---

## 5. Relationship to other ADRs

| ADR | Relationship |
|-----|--------------|
| **ADR017** | Assembly 是 Responsibility Rule 的下游落地 |
| **ADR018** | Assembly 写 Solver SoA；读 Result SoA；不用持久指针跨层 |
| **ADR019** | Boundary 几何不进 Assembly；Result 中 Boundary 侧仅 EntityRef + Measure |
| **ADR020** | Assembly 的唯一输入契约 |
| **ADR005** | 时间层调度；本 ADR 不重复 |
| **ADR012** | Bond 种类不变；力经 Result → Assembly |
| **ADR016** | Reaction 语义由 Loading 架构定义；Assembly 提供 reaction 数据源 |

---

## 6. Legacy transition

### 6.1 Legacy layout

```text
contact_plate.c          ──►  node_f / sphere_f (direct)
bond_compute_force()     ──►  sphere_f (direct)
PlateContact.reaction_*  ──►  side channel in Contact module
```

### 6.2 Target layout

```text
interaction/   (Contact, Bond, Boundary)
      |
      v
result/        (Interaction Result SoA)
      |
      v
assembly/      (EntityRef dispatch → DOF)
      |
      v
solver/        (proto_soa + ADR005 update)
```

### 6.3 Migration principles

| 原则 | 说明 |
|------|------|
| **不破坏证据链** | BR1.5 / BR2 Elastic Legacy 路径保留至 Target 垂直切片 PASS |
| **不扩展 Legacy** | `contact_plate.c` 禁止新功能；新路径走 interaction → result → assembly |
| **渐进替换** | 先最小闭环（Rigid Plate / Sphere–Boundary），再 Mode I |
| **Bond 双写期** | Legacy `bond_compute_force` 直写可并存，直至 Assembly 路径验证通过 |

---

## 7. Explicitly not frozen

1. Assembly 模块文件名、函数名、C API  
2. FEM 单元刚度装配、质量矩阵、求解器内核  
3. DEM 时间积分、碰撞响应算法细节  
4. Entity-type 枚举全集与映射表数据结构  
5. 多 Result 池合并顺序、OpenMP 分区  
6. Reaction 聚合公式（与 ADR016 观测语义衔接属工程）  
7. BR2 垂直切片目录结构与调用图  

---

## 8. Acceptance criteria

| # | Criterion | 要求 |
|---|-----------|------|
| 1 | Assembly 是唯一 DOF 写入口 | PASS（Decision 1） |
| 2 | Interaction 不访问 Solver 力数组 | PASS（Decision 1–2） |
| 3 | Result 可被 Assembly 消费 | PASS（Decision 2） |
| 4 | FEM / DEM 映射职责分离 | PASS（Decision 2, 4） |
| 5 | Assembly 不算相互作用物理 | PASS（Decision 3） |
| 6 | Result → Assembly → Solver 顺序冻结 | PASS（Decision 5） |
| 7 | 无 C API / 无算法冻结 | PASS（§7） |
| 8 | 与 ADR017–020 无冲突 | PASS |

**晋升 Accepted 建议条件（与 ADR017–020 联合）：**

Target BR2 垂直切片中存在可运行路径：

```text
Rigid Plate Body
      |
Boundary Representation
      |
Sphere–Boundary Contact
      |
Interaction Result
      |
Assembly
      |
Reaction + DEM/FEM force
```

即：**新架构能替代 `contact_plate.c` 的最小传力闭环**。通过后 ADR017–021 可整体从 Proposed 晋升 Accepted。

---

## 9. Architecture Freeze v1.1 closure

完成本 ADR 后，文档链闭环：

```text
Data:         ADR018  SoA / ID
Geometry:     ADR019  Boundary Representation
Interaction:  ADR017  Responsibility
              ADR020  Interaction Result
Assembly:     ADR021  (this document)
                      |
                      v
              Target BR2 Vertical Slice Design
```

**推荐垂直切片验证范围（设计说明用，非本 ADR 决策）：**

* **做：** Rigid Plate + Sphere–Boundary + Result + Assembly + Reaction  
* **不做：** BR2 Fracture / Mode I（待最小闭环 PASS 后）

---

## 10. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Proposed** | v1.0 初稿 |

---

**End of ADR021**
