# ADR018 — SoA Compliance Rule

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Proposed** — v1.0  
**评审：** **Review PASS**（2026-07-28；晋升 Accepted 条件同 ADR017 Target 垂直切片）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/ADR018_SoA_Compliance_Rule.md`

```text
Status: Proposed
Version: v1.0
Review: PASS (2026-07-28)

Promotion to Accepted:
  ADR017 Target BR2 vertical slice PASS (joint with ADR017)

Purpose:
  Freeze how persistent physical and interaction state is expressed in memory
  (SoA + ID), and where temporary observation buffers are exempt.

Not:
  C struct layouts, array field names, allocation APIs, or module directory trees.

Related:
  - Algorithm Specification v1.0 §3 (Programming规范)
  - proto_soa.h — Architecture Freeze v1.0 (Data)
  - ADR017 Interaction Architecture (Proposed v1.0, Review PASS)
  - ADR019 Boundary Representation Design (Proposed)
  - BR2_Symbiotic_Interface_Diagnosis.md §7.9
```

---

## 1. Purpose

ADR017 冻结 **Interaction 层的数据流与职责**（Result → Assembly，不写 DOF）。

本 ADR 冻结 **数据表达约束**：哪些状态必须以 SoA 持有、如何引用实体、哪些临时缓冲可例外使用 AoS。

| ADR | 职责 |
|-----|------|
| **ADR017** | 数据流与职责（Interaction / Assembly 边界） |
| **ADR018** | 数据表达（SoA、ID、观测例外） |

二者合并构成 **Architecture Freeze v1.1** 的基础（Data + Interaction 表达规范）。

---

## 2. Scope

### 2.1 In scope

* 持久物理状态（Node / Tet / Sphere / Bond）  
* 目标架构下的持久几何与相互作用状态（Boundary Representation、Interaction Result）  
* 实体间长期关系的引用方式（ID，非指针）  
* 观测 / 诊断 / 导出缓冲的 AoS 例外  

### 2.2 Out of scope

* Contact 搜索算法、罚函数形式（ADR017 / 后续 ADR）  
* Boundary Representation 离散化方案（**ADR019**，待写）  
* Interaction Result 字段清单（**ADR020**，待写）  
* Assembly 映射表（**ADR021**，待写）  
* Legacy `contact_plate.c` 内部实现细节（标记为 Legacy，不扩展）  

---

## 3. Rule 1 — Persistent simulation state shall use SoA

### 3.1 Statement

> **所有参与仿真时间推进或跨步累积的仿真状态（物理状态、相互作用状态、几何表示状态），必须以 Structure of Arrays（SoA）表达，禁止以 Array of Structures（AoS）作为持久容器。**

“仿真状态”不包括 Driver 运行时缓存、GUI 状态或与积分无关的工具状态。

### 3.2 Mandatory SoA domains

| Domain | Status today | Notes |
|--------|--------------|-------|
| **Node** | **Frozen** — `proto_soa.h` | `node_x[]`, `node_fx[]`, … |
| **Tet** | **Frozen** | `tet_node1[]`, `tet_region[]`, … |
| **Sphere** | **Frozen** | `sphere_x[]`, `sphere_motion_mode[]`, … |
| **Bond** | **Frozen** | `bond_sphereA[]`, `bond_kn[]`, … |
| **Boundary Representation** | **Target** — ADR019 | 外露几何的离散表达（**几何状态**，非 Solver 积分状态）；见 ADR019 |
| **Interaction Result** | **Target** — ADR020 | ADR017 交换层；扩展 Data Architecture，**非**仅概念占位 |

> **Boundary Representation is geometric state, not solver state.** 它描述 Body 外露几何如何离散化，供 Interaction 读取；不替代 Node/Sphere 的运动方程或力积分通道。

### 3.3 What counts as “persistent”

* 在时间步循环中读写、影响下一时刻求解的状态  
* 跨多个模块共享、生命周期与仿真步数同量级的状态  
* 断裂 / 接触更新后仍保留、可查询的相互作用记录（若采用累积缓冲）  

### 3.4 Allowed struct wrappers (not AoS entity arrays)

下列 **不违反** Rule 1：

| Pattern | Example | Role |
|---------|---------|------|
| **单例配置** | `PlateContact`, `WallContact` | 一块板 / 一面墙的运动学与罚参数 |
| **SoA 句柄** | `BoundaryBC`（`double *x0` + `int n`） | 并行数组的容器，非 `BCParticle particles[]` |
| **并行数组缓冲** | `PlateContactPairs`（`x[]`, `y[]`, `kind[]`） | 固定容量接触对记录 |
| **可视化快照** | `DisplayModel`, `RigidDisplayMesh` | 只读拷贝；不参与积分 |
| **小常量注册表** | `ProtoBody bodies[3]` | Body 元数据，非 O(N) 物理实体 |

禁止的是：

```c
typedef struct { double x, y, z, vx, vy, vz; } Sphere;
Sphere spheres[N];   /* forbidden for solver state */
```

---

## 4. Rule 2 — Long-lived relationships use IDs, not object pointers

### 4.1 Statement

> **实体之间的长期关联必须使用整数 ID（或等价稳定索引），禁止将 `Sphere*`、`Tet*`、`Bond*`、`Node*` 作为跨模块、跨时间步的持久关系存储。**

### 4.2 Required ID style

| Concept | ID field (examples) |
|---------|---------------------|
| Node | `node_id` / loop index `i` on `node_*[i]` |
| Tet | `tet_id`, `hostTet` |
| Sphere | `sphere_id`, `bond_sphereA[b]` |
| Bond | `bond_id` |
| Boundary (future) | `boundary_id`, `body_id` |
| Interaction pair (future) | `entity_a_id`, `entity_b_id` + type tag |

### 4.3 Allowed pointer use (narrow)

* **函数局部**遍历：`for (i = 0; i < sphere_num; ++i)` 访问 `sphere_x[i]`  
* **不透明配置**：`WallProfileFn` 回调的 `void *ctx`（非实体关系图）  
* **SoA 分配**：`double *sphere_x` 拥有数组，不拥有“球对象”  

### 4.4 Forbidden patterns

```c
Sphere *neighbor = &sphere_pool[j];   /* persistent graph edge */
Tet    *host = sphere[i].host;        /* AoS + pointer */
```

架构评审触发句（与 ADR017 §2.2 一致）：

> 若新代码需要长期保存指向 Solver 实体的指针以表达拓扑或相互作用关系，应改为 ID + SoA 查找，或回到架构层评审。

---

## 5. Rule 3 — Observation layer may use AoS

### 5.1 Statement

> **SoA 约束适用于持久物理状态与相互作用状态。不参与数值时间积分的临时观测、诊断与导出缓冲，允许使用 Array of Structures（AoS）或临时聚合 struct。**

### 5.2 Exempt categories

| Category | Examples in codebase | Constraint |
|----------|----------------------|------------|
| **CSV / 探针采样** | `DispSamp`, `TractSamp`, `GeomSamp` in `driver_br3_c_load_equivalence.c` | 不得写回 `node_f*` / `sphere_f*` |
| **审计统计** | `AuditStats` in `driver_sphere_vtk_audit.c` | 单步或报告期聚合 |
| **VTK / 显示导出** | `DisplayModel` 填充路径、临时几何缓冲 | 只读快照或单向写出 |
| **驱动内探针数组** | `g_x0`, `s_x0` 参考位形（按字段 SoA 更佳，但非强制） | 不进入 Interaction 管线 |

### 5.3 Exempt buffer requirements

观测缓冲 **必须** 满足：

1. **不**参与 `fem_step` / `dem_step` 的本构或积分  
2. **不**作为 Contact/Bond 搜索的持久索引结构  
3. 生命周期限于驱动单次运行、单步采样或后处理阶段  
4. 若需长期保留，应导出到文件而非并入 `proto_soa`  

### 5.4 Rationale (答辩用)

> Solver state and interaction state shall use SoA. Temporary observation buffers may use AoS provided they do not participate in numerical integration.

避免为 CSV 一行记录强行拆成 `double x[]`, `double uy[]`, `int model_id[]` 而增加无助于求解的复杂度。

---

## 6. Relationship to ADR017

| ADR017 concept | ADR018 expression |
|----------------|-------------------|
| Interaction Result 交换层 | Rule 1：Target 域 **必须** SoA（ADR020 定字段） |
| Contact 不得依赖 Particle 内部布局 | Rule 2：Contact 输入为 Representation **ID/句柄**，非 `sphere_f*` 写路径 |
| Assembly 写 DOF | Rule 1：仅 Assembly 写 `node_f*` / `sphere_f*`；Interaction Result 为 SoA 源 |

ADR017 §4 图中 “Interaction Result (SoA, concept)” 在 ADR018 生效后应读作：

> **Interaction Result (SoA state representation)** — Data Architecture 的扩展，而非临时概念结构体。

---

## 7. Legacy and Boundary Completion note

### 7.1 Legacy solver path

`contact_plate.c` 等 Legacy 路径 **已存在** Rule 1/2 意义上的违规（直接写 DOF、遍历 `MOTION_FREE`）。ADR018 **不追溯修改** Legacy；见 ADR017 §6 Legacy 约束（不扩展）。

### 7.2 Boundary Completion is not “wrong Boundary”

`dem_boundary_completion.c` 当前是 **Boundary Representation 的一种实现手段**（在 DEM 球上补外露几何），**不是** Boundary 物理定义本身。

| 概念 | 角色 |
|------|------|
| **Boundary**（公理） | Body 外露几何 |
| **Boundary Completion** | Representation **实现**（历史：临时生成 FREE 球） |
| **Target** | Representation 显式层（ADR019）；Completion 可演进为 Builder 策略，而非删思想 |

错误不在“补球”，而在于 **Representation 被隐藏为 Particle 生成 + Contact 扫 FREE**，违反 ADR017 Rule 1。

---

## 8. Compliance checklist (design review)

新模块 / PR 评审时可对照：

| # | Question | Pass |
|---|----------|------|
| 1 | 持久状态是否全部为并行数组（SoA）？ | |
| 2 | 是否无 `Sphere[]` / `Bond[]` 式实体数组？ | |
| 3 | 跨步关系是否仅用 ID？ | |
| 4 | Contact/Bond 是否不写 DOF（ADR017）？ | |
| 5 | AoS 是否仅限观测缓冲且不进积分？ | |

任一持久状态或 Interaction 路径违反 1–4 → **架构评审**；不得默许“先实现再改”。

---

## 9. Dead code hygiene

`proto_soa.h` 中 `cell_head` / `cell_next` 为未使用的 Cell Linked List 预留，与 Rule 1/2 精神不一致且易造成误解。

**建议（工程，非本 ADR 决策）：** 删除或移至 `experimental/`；不在未实现链表的条件下保留分配。

---

## 10. Downstream ADRs (planned)

ADR018 **不**替代下列专题 ADR：

```text
ADR017  Interaction Architecture (principles)
   |
   +-- ADR018  SoA Compliance Rule (this document)
   |
   +-- ADR019  Boundary Representation Design
   |
   +-- ADR020  Interaction Result Data Design
   |
   +-- ADR021  Assembly Design
```

---

## 11. Acceptance criteria

| Criterion | Requirement |
|-----------|-------------|
| Rule 1–3 明文冻结 | 本文 §3–§5 |
| 与 `proto_soa.h` 一致 | Node/Tet/Sphere/Bond 已合规 |
| Interaction Result 纳入 SoA 域 | Target；字段在 ADR020 |
| 观测 AoS 例外 | Rule 3 |
| 与 ADR017 无冲突 | §6 |

---

## 12. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Proposed** | v1.0 初稿；待与 ADR017 一并进入 Accepted 前需 Target 垂直切片 |

**晋升 Accepted 条件（建议）：** 与 ADR017 相同 — Target BR2 Interaction 垂直切片（Representation → Result → Assembly）PASS 后，ADR017/018 一并 Accepted。

---

**End of ADR018**
