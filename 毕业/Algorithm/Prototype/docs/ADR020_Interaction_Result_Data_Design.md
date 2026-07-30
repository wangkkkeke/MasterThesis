# ADR020 — Interaction Result Data Design

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Proposed** — v1.0  
**评审：** **Review PASS**（2026-07-28；晋升 Accepted 条件同 ADR017 Target 垂直切片）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/ADR020_Interaction_Result_Data_Design.md`

```text
Status: Proposed
Version: v1.0
Review: PASS (2026-07-28)

Promotion to Accepted:
  ADR017 Target BR2 vertical slice PASS (joint with ADR017–019)

Purpose:
  Freeze the data-exchange object between Interaction modules and Solver
  Assembly — what Interaction Result is, what it contains, and what it
  must not contain — without freezing Contact algorithms or C layouts.

Not:
  Contact search, neighbor algorithms, buffer growth, parallel/GPU layout,
  Assembly mapping rules (ADR021), or specific field names / array sizes.

Related:
  - ADR017 Interaction Architecture (Proposed, Review PASS)
  - ADR018 SoA Compliance Rule (Proposed, Review PASS)
  - ADR019 Boundary Representation Design (Proposed, Review PASS)
  - ADR021 Interaction Assembly Design (Proposed)
  - BR2_Symbiotic_Interface_Diagnosis.md §7.9
```

---

## 1. Context

### 1.1 Upstream ADRs

| ADR | 冻结内容 |
|-----|----------|
| **ADR017** | Interaction **职责**：止于 Interaction Result；不写 DOF；Assembly 隔离 Solver |
| **ADR018** | Interaction Result 为 **持久仿真状态**；须 SoA + typed ID |
| **ADR019** | Contact **几何输入**仅为 Boundary Representation |

### 1.2 Gap this ADR closes

Target 管线中，Contact / Bond / Boundary Interaction 之后、Assembly 之前，必须有一个 **已冻结的交换对象**：

```text
Contact  ──┐
Bond     ──┼──►  ???  ──►  Assembly  ──►  Solver DOF
Boundary ──┘
```

若跳过本 ADR 直接设计 BR2 垂直切片，容易让 Contact 再次直接写 `node_f*` / `sphere_f*`，或让 Bond 力绕过统一交换层——即 **侵入 ADR021 Assembly 职责**。

本 ADR 冻结 **Interaction Result 作为该交换层的概念与数据边界**；字段级 SoA 布局属工程设计，不在此冻结。

### 1.3 Legacy contrast

Legacy `contact_plate.c` **没有** Interaction Result：罚力直接写入 Solver 力数组。Legacy Bond 力在 `bond_compute_force` 中直接写 `sphere_f*`。Target 路径要求 **所有**相互作用先汇入 Interaction Result，再经 Assembly 一次性映射到 DOF。

---

## 2. Layer position

```text
Boundary Representation (ADR019)
        |
        v
Contact / Bond / Boundary Interaction (ADR017)
        |
        v
Interaction Result SoA  ← this ADR
        |
        v
Interaction Assembly (ADR021)
        |
        v
FEM / DEM Solver DOF
```

**读图要点：**

* Interaction Result 是 **Interaction 层与 Assembly 层的唯一契约**。  
* Solver 模块 **不应**读取 Contact 内部状态或 Bond 内部循环变量；只消费 Result（经 Assembly 翻译后进入 DOF）。  
* Result **不是** Boundary Representation（几何）；**不是** Solver 状态（速度、位移）。

---

## 3. Decisions

### Decision 1 — Interaction Result is persistent simulation state

**Statement**

> **Interaction Result 不是 Contact 的临时输出缓冲，而是参与仿真时间推进的持久相互作用状态（persistent interaction state），须满足 ADR018 Rule 1（SoA）与 Rule 2（typed ID）。**

**含义：**

| 是 | 不是 |
|----|------|
| 跨时间步可读写的相互作用记录 | 单步栈上临时变量 |
| 可多源写入（Contact、Bond、…）的统一池 | Contact 私有缓存 |
| SoA 域（ADR018 §3.2） | `Interaction interactions[N]` AoS 实体数组 |
| 生命周期由 Interaction 子系统管理 | Driver 局部 `malloc` 后即丢 |

**与 ADR017 对齐**

ADR017 将 “Interaction Result (SoA, concept)” 提升为本 ADR 的 **正式数据域**；ADR018 已将其列入 Mandatory SoA domains（Target）。

**晋升 Accepted 前**

须存在最小工程实现（Target BR2 垂直切片）证明 Result SoA 可被 Assembly 消费；本 ADR 冻结概念，不等待实现细节。

---

### Decision 2 — Interaction Result stores relations and measures, not solver storage

**Statement**

> **Interaction Result 保存「谁与谁作用、作用几何、作用量与相互作用状态」；不得承载 Solver 自由度存储，不得内含或修改 `node_force[]`、`sphere_force[]`、速度、位移等求解器状态。**

**概念上 Result 应能表达（非字段清单）：**

| 类别 | 示例内容 |
|------|----------|
| **Relation** | 参与实体 A、参与实体 B |
| **Geometry** | 接触点、法向、间隙/侵入、键方向 |
| **Interaction Measure** | 法向力、切向力、力矩、势、约束量、键力分量 |
| **Interaction state** | 激活/断裂、损伤、接触历史标量（见 Decision 5） |

**禁止放入 Result：**

* `node_vx[]`、`sphere_vy[]` 等运动学积分状态  
* 已装配到 DOF 的力累加器（那是 Assembly 输出目标，不是 Result 内容）  
* Boundary Representation 的完整几何副本（几何归 ADR019；Result 仅引用 + 作用点几何）

**禁止的行为：**

```text
InteractionResult  ──直接──►  modify solver state
```

所有 DOF 修改 **仅**允许在 ADR021 Assembly 中发生。

---

### Decision 3 — Entity reference uses typed ID, not object pointers

**Statement**

> **Interaction Result 中所有实体引用必须使用「类型 + 整数 ID」的抽象引用（EntityRef 概念），禁止以 `Sphere*`、`Node*`、`Tet*`、`Bond*` 作为跨模块、跨时间步的持久关联。**

**概念模型（非 C struct）：**

```text
EntityRef:
  entity_type   (e.g. Sphere, Node, Bond, Boundary, Body, RigidTool, …)
  entity_id     (stable index within that type's SoA namespace)
```

**示例（概念）：**

| 引用 | 合法表达 |
|------|----------|
| 球 102 | `type=Sphere, id=102` |
| 边界 5 | `type=Boundary, id=5` |
| 键 8 | `type=Bond, id=8` |
| 节点 33 | `type=Node, id=33` |

**非法：**

```c
Sphere *partner;   /* persistent pointer in Result record */
```

与 ADR018 Rule 2 一致：Assembly 根据 EntityRef 查 SoA 并写入对应 DOF 通道；Contact/Bond **不**解析 Solver 内存布局。

**注意**

`entity_type` 枚举名与 ID 空间划分属工程设计；本 ADR 只冻结 **typed ID 原则**。

---

### Decision 4 — Multiple interaction sources converge into one Result layer

**Statement**

> **Contact、Bond、Boundary Interaction 等不同来源的相互作用，必须汇入同一 Interaction Result 抽象层（可分区或分池，但概念上属于同一交换契约），禁止为 Plate、PF、FF、FEM face 各建独立「写 DOF」旁路。**

**收敛示意：**

```text
Contact (Sphere–Sphere)     ──┐
Contact (Sphere–Boundary)   ──┤
Contact (FEM–Boundary)      ──┼──► Interaction Result
Bond (FF)                   ──┤
InterfaceBond (PF)          ──┤
Boundary penalty (future)   ──┘
```

**来源与 ADR012 关系**

| 来源 | 示例 | 与 ADR012 |
|------|------|-----------|
| **Contact** | Sphere–Sphere; Sphere–Boundary; FEM–Boundary | 接触搜索 + 罚/约束；不改变 PP/PF/FF 策略 |
| **Bond** | FF 内力 | 键本构仍在 Bond 模块计算；**输出**进 Result |
| **InterfaceBond** | PF 键 | 同上 |
| **Boundary** | 刚体工具面反作用（未来） | 经 Contact 或专用 Boundary Interaction |

**禁止的 Target 路径**

* Plate 分支直接 `sphere_fy +=`  
* PF 键力永久旁路 Result 直写 `sphere_f*`（Legacy 可存在至垂直切片替换完成）  
* 为 Mode I 单独定义第二套 “InteractionOutput” 不写 Result  

**分池实现**

工程上允许 `result_contact_*` 与 `result_bond_*` 并行 SoA，但 **Assembly 消费接口**应视其为同一 Result 族（ADR021 定义）；本 ADR 不冻结分池策略。

---

### Decision 5 — Interaction history belongs to the Interaction layer

**Statement**

> **接触历史、键损伤、断裂状态、切向历史等「相互作用演化状态」归属于 Interaction Result（或 Result 管辖的子状态），不属于 Solver 实体数组上的隐式字段。**

**动机**

DEM/FEM–DEM 扩展将遇到：

* 接触历史 / 重叠记忆  
* Bond damage、塑性、断裂标志  
* 摩擦切向历史  
* InterfaceBond 累积量  

若挂在 `sphere_damage[i]` 而无 Interaction 层归属，会导致：

* Contact 与 Bond 隐式耦合  
* Solver SoA 膨胀为非物理「杂物抽屉」  
* Mode I / 断裂后行为无法统一审计  

**原则**

| 状态类 | 归属 |
|--------|------|
| `broken`、`damage`、`normal_overlap_history`、`tangential_history` | **Interaction Result**（或 Result 索引的 interaction-state SoA） |
| `sphere_x`、`sphere_vx`、`node_fx` | **Solver SoA**（`proto_soa.h`） |
| 外露几何 | **Boundary Representation**（ADR019） |

**与键断裂**

`bond_break_step`、`bond_active` 今日已在 `proto_soa` Bond 数组——**迁移策略**属工程：Target 路径可将「相互作用状态」视图经 Result 暴露给 Assembly/观测，但 **新功能**不得再在 Sphere/Node 上私自添加 `contact_history[]` 而不经 Result 层评审。

本 ADR **冻结归属原则**；Legacy Bond 数组 **不追溯重写** 直至垂直切片替换。

---

## 4. Interaction Result conceptual composition

与 §7.9 / ADR017 一致，**不冻结字段名**，冻结 **组成部分语义**：

| 组成部分 | 职责 |
|----------|------|
| **Contact Geometry** | 作用点、法向、间隙、键轴向等几何量 |
| **Interaction Measure** | 力、力矩、势、约束量等（**力仅为一种**） |
| **Interaction State** | 激活、断裂、损伤、历史标量 |
| **Metadata** | 来源模块（Contact/Bond/…）、步号、EntityRef 对等 |

**Metadata 中不出现** Node/Sphere 内存指针；仅 EntityRef。

---

## 5. Relationship to other ADRs

| ADR | Relationship |
|-----|--------------|
| **ADR017** | Result 是 Responsibility Rule 的落地对象 |
| **ADR018** | Result = SoA + ID；非 Solver state |
| **ADR019** | Contact 输入 Representation；Result 输出作用量，不复制全几何 |
| **ADR021** | **唯一**将 Result 映射到 `node_f*` / `sphere_f*` 的层 |
| **ADR012** | Bond 种类与策略不变；输出通道改为经 Result |
| **ADR005** | Result 产生与 Assembly 消费相对时间层的调度属工程 |

---

## 6. Legacy mapping

| Legacy | ADR020 interpretation |
|--------|----------------------|
| `contact_plate.c` 写 `node_fy` | **无** Result 层；禁止扩展 |
| `bond_compute_force` 写 `sphere_f*` | 力在 Bond 内算，**Target** 应写入 Result 再由 Assembly 分发 |
| `bond_break_step[]` | 相互作用状态；Target 归属 Result 视图 |
| `PlateContact.reaction_*` | 诊断量；**Target** reaction 由 Assembly 从 Result 聚合或独立测量通道 |

---

## 7. Explicitly not frozen

1. Result SoA 数组名、容量、稀疏/稠密布局  
2. Contact search、宽相法、邻居表  
3. Result 缓冲增长、压缩、按步清空策略  
4. 并行分区、GPU  
5. EntityRef `entity_type` 枚举全集  
6. Assembly 映射表（**ADR021**）  
7. BR2 垂直切片文件级调用顺序  

---

## 8. Acceptance criteria

| # | Criterion |
|---|-----------|
| 1 | Interaction Result 定义为持久仿真状态（Decision 1） |
| 2 | 不含 Solver DOF 存储；不直接改 DOF（Decision 2） |
| 3 | EntityRef typed ID（Decision 3） |
| 4 | 多源汇入单一 Result 契约（Decision 4） |
| 5 | 相互作用历史归属 Interaction 层（Decision 5） |
| 6 | 无 C API / 无算法冻结 |
| 7 | 与 ADR017–019 无冲突 |

**晋升 Accepted 建议条件：** Target BR2 垂直切片中存在可运行的 **最小 Interaction Result SoA + Assembly 消费路径**（与 ADR017/018/019 一并晋升）。

---

## 9. Downstream

```text
ADR020 (this document)
        |
        +--> ADR021 Interaction Assembly Design (Proposed)
        |
        +--> Target BR2 Vertical Slice Design (after ADR021)
```

**推荐垂直切片数据流（设计说明用，非本 ADR 决策）：**

```text
Rigid Plate Body
        |
Boundary Representation
        |
Contact Search
        |
Interaction Result SoA
        |
Assembly
        |
node_f / sphere_f
        |
Solver
```

---

## 10. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Proposed** | v1.0 初稿 |
| 2026-07-28 | **Review PASS** | 架构评审通过 |

---

**End of ADR020**
