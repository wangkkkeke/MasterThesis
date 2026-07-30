# ADR019 — Boundary Representation Design

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Proposed** — v1.0  
**评审：** **Review PASS**（2026-07-28；晋升 Accepted 条件同 ADR017 Target 垂直切片）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/ADR019_Boundary_Representation_Design.md`

```text
Status: Proposed
Version: v1.0
Review: PASS (2026-07-28)

Promotion to Accepted:
  ADR017 Target BR2 vertical slice PASS (joint with ADR017/018)

Purpose:
  Freeze Boundary as the geometric representation layer between Body and
  Interaction — what it is, where it comes from, how it relates to Body,
  and how Contact consumes it.

Not:
  Sphere boundary builders, face extraction algorithms, contact search,
  C struct layouts, SoA field names, or rebuild scheduling implementation.

Related:
  - BR2_Symbiotic_Interface_Diagnosis.md §7.9 (Physical Axioms, Scope)
  - ADR017 Interaction Architecture (Proposed, Review PASS)
  - ADR018 SoA Compliance Rule (Proposed, Review PASS)
  - ADR020 Interaction Result Data Design (planned)
  - ADR021 Interaction Assembly Design (Proposed)
```

---

## 1. Purpose

| ADR | 回答 |
|-----|------|
| **ADR017** | Interaction **谁负责什么**（Result → Assembly） |
| **ADR018** | 状态 **如何存在**（SoA + ID） |
| **ADR019** | **Boundary 如何被表示**（几何层职责与边界） |

本 ADR 冻结 **Representation 层的架构职责**，不冻结具体离散算法或 C API。

---

## 2. Inherited principles (not re-derived here)

来自 §7.9 / ADR017，ADR019 **采纳**为前置：

**Axiom 1 — Boundary Definition**

> Boundary 是 Body 与外部环境发生相互作用的物理外露几何。

**Axiom 2 — Boundary Evolution**

> Boundary 始终由当前 Body 的外露几何唯一确定；Body 几何拓扑变化时，Boundary 随之更新。

**Scope**

> Body 的定义、识别、分裂、合并不属于 Boundary 系统；Boundary 默认 Body 已存在。

**Representation distinction**

> Boundary 是几何概念；Representation 是计算机中的离散表达。两者一一对应，但不是同一对象。

**Geometric vs solver state (ADR018)**

> Boundary Representation is geometric state, not solver state.

---

## 3. Layer position

```text
Body (input; Scope 外 — 身份 / 分裂由 Body Manager 负责)
  |
  v
Boundary (physical concept — Axiom 1–2)
  |
  v
Boundary Representation (this ADR — discrete geometric state, SoA per ADR018)
  |
  v
Contact / other Interaction modules (ADR017 — read Representation only)
  |
  v
Interaction Result (ADR020)
  |
  v
Assembly → Solver DOF (ADR021)
```

**读图要点：**

* Representation **在** Solver 状态之**外**描述几何；Contact **不**绕过 Representation 直接读 Particle/Element 布局。  
* Representation **不是** Boundary 本身；是 Boundary 的一种（或多种）离散实现。  
* Plate / Wall / Specimen 外露表面 **统一**经 Representation 进入 Interaction graph，无 “Plate 特殊扫 FREE 球” 架构分支。

---

## 4. Decisions

### Decision 1 — Boundary Representation data comes from geometry exposure, not from Contact

**Statement**

> **Boundary Representation 由几何外露分析（Boundary Builder / 等价模块）从已有几何源生成，而非由 Contact 模块在搜索时临时推断。**

**合法几何源（概念层，可组合）：**

| Source | Role |
|--------|------|
| **FEM mesh** | 外露三角/四面体面片、边界节点环 |
| **DEM packing** | 外露球面、柱面代理点（含历史 BC 补球路径） |
| **RigidBody display / analytic** | 板、墙、解析曲面 |
| **Crack / break event** | 新暴露面作为拓扑更新输入（Body 已分裂后） |

**Builder 职责（概念）：**

* 输入：Body ID + 当前几何（Mesh / Sphere SoA / Rigid 参考形）  
* 输出：**该 Body 的** Boundary Representation 句柄或版本化快照  
* **不**决定接触力大小；**不**写 Solver DOF  

**Legacy 对照**

`dem_boundary_completion.c` 是 **Representation 的一种实现策略**（在 DEM 柱上投影补球），不是 Boundary 物理定义。关闭 BC（NoBC）暴露的是 **未建立 Representation 节点**，而非 “少了几颗球”。

---

### Decision 2 — One Body may have one or more Boundary instances; Representation is per Boundary

**Statement**

> **Boundary 隶属于 Body。每个需要与外部环境发生作用的 Boundary 实例（例如顶面、底面、裂纹面）拥有独立的 Representation 描述；Representation 不跨 Body 共享。**

| Concept | Relationship |
|---------|--------------|
| **Body** | 物理对象身份（Scope 外输入） |
| **Boundary** | 该 Body 上的一处外露几何（概念） |
| **Boundary Representation** | 该 Boundary 的离散几何状态（SoA，ADR018） |

**多 Body 分离（巴西劈裂后两块）：**

```text
Body_L  →  Boundary_L*  →  Representation_L*
Body_R  →  Boundary_R*  →  Representation_R*
```

不存在 “整个模型一个 Boundary” 的 Target 路径。

**与 Plate / Wall**

Plate 作为 **RigidBody**（Body）拥有自身 Boundary；Specimen 拥有自身 Boundary 集合。Interaction 在 **Representation 与 Representation**（或 Representation 与 Rigid 工具面）之间搜索，而非 “Plate 配置 + 扫 Specimen 内部 Particle”。

---

### Decision 3 — Multiple Representation implementations are allowed; Contact depends on the interface, not the backend

**Statement**

> **同一 Boundary 概念允许多种 Representation 实现（球面元、面片、边界节点列、未来 Level Set 等）；Contact 的唯一合法几何输入是统一抽象的 Boundary Representation 视图，而非具体后端类型。**

| Representation kind (examples) | When |
|-------------------------------|------|
| **Sphere caps / columns** | DEM-dominant exterior; legacy BC path |
| **Surface facets** | FEM exterior; future FEM–Boundary contact |
| **Polyline / point ring** | 2D / 轴对称简化 |
| **Analytic patch** | Rigid plate face |

**冻结的是职责边界，不是离散形态：**

* Builder 可选用不同策略；  
* Contact **不得** `if (backend == SPHERE)` 分支写 Solver；  
* 后端差异封装在 Representation **提供几何查询能力**的适配层（工程设计，本 ADR 不冻结 API）。

这与 ADR018 Rule 1 一致：持久几何状态仍须 SoA，但 **SoA 存什么**（中心+半径 vs 三角顶点索引）属 ADR019 之后的工程设计，不在此冻结。

---

### Decision 4 — Contact geometric input is Boundary Representation only

**Statement**

> **Contact 模块的几何输入（Geometric Input，ADR017 Rule 1）仅为各参与方的 Boundary Representation（及 Interaction 参与者的运动学状态，如刚体面位移历史）。Contact 不得将 Particle 子集、Element 内部数组或 `MOTION_FREE` 过滤作为几何输入源。**

**合法 Contact 几何输入（概念清单）：**

* Specimen Boundary Representation(s)  
* Plate / Wall RigidBody Boundary Representation  
* 可选：相对运动 / 间隙搜索所需的 **运动学状态**（属于 Load/Motion 层，ADR015/016，非 Solver DOF）  

**非法（Legacy，禁止扩展）：**

* 遍历 `sphere_motion_mode == FREE` 代替 Specimen 顶面 Representation  
* 遍历 `node_y` 代替 FEM 外露 Representation  
* 将 `PlateContact` 配置结构直接当作几何输入  

**与 GeomProbe 的区分**

大 `gap_tol` 的邻近探测可保留为 **Builder 诊断** 或 **观测**，不等于机械接触；机械接触仅认 Representation + Contact 规则（见 BR2 `contact_diagnostics` §7.8）。

---

### Decision 5 — Representation updates follow Body topology; rebuild policy is engineering, not axiom

**Statement**

> **当 Body 外露几何发生拓扑变化（裂纹、侵蚀、分离、新自由面），对应 Boundary Representation 必须更新以反映新外露几何；何时、以何种增量策略重建 Representation 属于工程设计，不由本 ADR 冻结。**

**物理层（冻结，来自 Axiom 2）：**

* 新裂纹面 → 新 Boundary 实例（或既有 Boundary 的几何变更）→ Representation **内容**必须变化  

**实现层（不冻结，留给工程 / 未来 ADR）：**

| Strategy | Note |
|----------|------|
| 每步全量重建 | 简单；可能昂贵 |
| 裂纹事件后局部重建 | Mode I / BR2_F 候选 |
| 按需 / 阈值触发 | 性能优化 |
| 与 Body 分裂同步 | 依赖 Body Manager（Scope 外） |

ADR019 **只冻结**：拓扑变 → Representation **必须**与当前外露几何一致；**不冻结**重建时间表。

---

## 5. Relationship to other ADRs

| ADR | Relationship |
|-----|--------------|
| **ADR017** | Contact 读 Representation；不写 DOF |
| **ADR018** | Representation 为持久 **几何** SoA 域；非 Solver 状态 |
| **ADR012** | Bond 拓扑策略不变；PF/FF 键力仍经 Interaction Result（ADR020），不因 Representation 而直接写 DOF |
| **ADR015/016** | Plate **运动**仍由 Motion/Driver 冻结；Representation 描述 **几何面**，不替代 `u(t)` |
| **ADR020** | Contact 输出 Interaction Result；输入侧几何来自 Representation |
| **ADR021** | Assembly 将 Result 映射到 Node/Sphere DOF；不通过 Representation 直接积分 |

---

## 6. Legacy mapping

| Legacy artifact | ADR019 interpretation |
|-----------------|----------------------|
| `dem_boundary_completion.c` | Representation **Builder 策略**（DEM 柱投影补球） |
| `contact_plate.c` 扫 FREE | **未**使用 Representation；Legacy only |
| `PlateContact.face_y0` | 运动学 + 罚参数；**不是** Specimen Representation |
| GeomProbe (`gap_tol=2×SPACING`) | 几何邻近诊断；**不是** Target Contact 输入 |

---

## 7. Explicitly not frozen

1. Builder 模块名、调用顺序、与 `coupling_step` 的挂钩点  
2. 面片提取、球面覆盖、八叉树等算法  
3. Representation SoA 字段（顶点、法向、元类型 ID）  
4. `boundary_id` 编码与 Body 表结构  
5. 并行 / GPU 布局  
6. 与 VTK 导出共享与否  

以上属 **工程设计** 或 **ADR020/021** 范围。

---

## 8. Acceptance criteria (ADR019 complete when…)

| # | Criterion |
|---|-----------|
| 1 | Boundary / Representation / Body 职责在文档中无歧义 |
| 2 | Contact 几何输入仅 Representation（与 ADR017 Rule 1 一致） |
| 3 | 多实现策略允许；Contact 不绑后端 |
| 4 | 拓扑更新义务明确；重建策略不越权冻结 |
| 5 | Legacy BC 定位为 Builder 实现，非 Boundary 定义 |
| 6 | 无 C API / 无具体算法冻结 |

**晋升 Accepted 建议条件：** Target BR2 垂直切片中 **存在最小 Boundary Representation 路径**（可与 ADR017/018 一并晋升）。

---

## 8.1 Engineering validation (not Accepted)

ADR019 仍为 **Proposed**；下列为 Target BR2 垂直切片工程证据，**不冻结离散实现策略**。

```text
ADR019 Boundary Representation

Review:
  PASS

Engineering Validation:
  VS-1.3 Geometry Closure PASS
  Evidence: Result/BR2_Target_Compare/Target/curve/geometry_closure.csv

Verified:
  - Motion synchronization
  - Geometry consistency
  - Gap computation
  - Candidate selection
  - Activation behavior under received gap (gap>0 → no activate)

Open:
  Representation coverage strategy
  (VS-1.4 Study — not Builder implementation)
```

**结论（可写入证据；已证事实与架构解释分开）：**

> Geometry Closure Validation PASS. Boundary Representation、Plate Motion、Gap Computation 与 Candidate Selection 已形成一致的几何闭环，Activation 未触发是当前几何状态的真实结果，而非 Contact 算法实现错误。当前 NoBC 配置下，Representation 中距离加载板最近的几何表示与加载板始终保持约 2.5–2.6 mm 的正间隙，因此未产生有效 Contact，Interaction Result 与 Assembly 未进入工作状态。这表明下一阶段需要评估 Representation 的几何覆盖策略，以确定当前 Representation 是否充分覆盖了实际应参与接触的试件外露几何，而不是修改 Activation 判据或 Assembly 数据流。

**Open ≠ Representation is wrong：** Contact 对 **已有 Representation** 的处理已验证正确；Coverage 设计尚未冻结；离散实现（球、面、混合等）仍属 ADR019 §7 未冻结范围。

---

## 9. Downstream work

```text
ADR019 (this document) — Representation 职责
        |
        +--> VS-1.4 Representation Coverage Study (Open; see VS-1.4_Representation_Coverage_Study.md)
        +--> VS-1.5 Representation Builder (after coverage strategy chosen)
        +--> ADR020 Interaction Result fields
        +--> ADR021 Assembly mapping (Representation owner → DOF)
```

---

## 10. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Proposed** | v1.0 初稿；职责 only |
| 2026-07-28 | **Engineering Validation** | VS-1.3 Geometry Closure PASS；Coverage strategy: Open |

---

**End of ADR019**
