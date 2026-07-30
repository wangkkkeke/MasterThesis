# Visualization Architecture

**Document roles (locked):**

| Spec | Role | Code action now |
|------|------|-----------------|
| **V1** | Runnable baseline（工程可跑） | **Keep** `vis/view_export` — do not break |
| **V2.0** | Target specification（演进方向） | **Docs only** — no mandatory impl pressure |

**Hard rule (both versions):** Visualization Layer 只读 Solver State；不参与时间积分与物理更新；不回写 Solver。

**Related:** `ACCEPTANCE_ROADMAP.md`（Benchmark / 验收优先级）。V2 视图按验收算例需要逐层增加，不抢物理开发。

---

# Part I — Visualization Architecture V1 (FROZEN · Runnable Baseline)

Independent layer. Does not modify Solver Core, Generator, or Symbiotic coupling.

Comparable control weight to `PHASE3_SYMBIOTIC.md`: locks how current Benchmarks
export figures for thesis / PPT / ParaView.

**Status:** V1 **IMPLEMENTED + FROZEN** as the production export path (`vis/`, `view_export`).

---

## I.1 Project layers

```
Pre-processing
        │
        ▼
FPBDM Solver
        │
        ▼
Visualization Layer
│
├── DisplayModel
└── View Export (V1)
        │
        ├── Mesh View
        ├── Physical View
        ├── Hybrid View
        └── Debug View
```

| Layer | Owns | Does not own |
|-------|------|--------------|
| Pre-processing | Mesh, packing, host, interface topology | Time stepping, VTK style |
| FPBDM Solver | Node / Tet / Particle / Bond state | ParaView, display meshes |
| Visualization | DisplayModel + Views + VTK | Physics, kn, inactive rules |

**Hard rule:** Mesh Generation ≠ Visualization.  
Solver never writes for display. Visualization never writes back into Solver.

---

## I.2 Data flow (one-way)

```
Solver state
  Node[]  Tet[]  Particle[]  Bond[]
        │
        ▼  (read-only snapshot)
DisplayModel
        │
        ▼
View Export
  mesh / physical / hybrid / debug
        │
        ▼
VTK / PVD  →  ParaView
```

Future backends (OpenGL / Unity / Web / MxSim adapters) must consume **DisplayModel
(or View outputs)** only, not Solver SOA.

---

## I.3 Four Views (V1)

| View | Audience | Shows | Thesis use |
|------|----------|-------|------------|
| **Mesh** | Algorithm | Tet, Sphere, Bond, Host, Proxy color | Method figures |
| **Physical** | Continuum look | Continuous member; displacement | Main result figures |
| **Hybrid** | Coupling story | FEM Tet + spheres | Symbiotic intro |
| **Debug** | Developers | hostTet, Ni, mapping force, flags | Never thesis |

### Mesh View

Answers: how the algorithm is discretized (Tet / Sphere / Bond objects).

### Physical View

Answers: what the physical member does.  
DEM (V1): **Voxel / Hex** from free particles (no Alpha Shape / Poisson).

### Hybrid View

Answers: symbiotic coupling at a glance (Tet + spheres; bonds optional in ParaView).

### Debug View

Answers: mapping / host / shape function correctness. Default off.

---

## I.4 Output contract (V1 · current)

```
Result/<Case>/
  physical/     physical_XXXXXX.vtk + physical.pvd
  mesh/         tet_ / sphere_ / bond_ + mesh_*.pvd
  hybrid/       hybrid_XXXXXX.vtk + hybrid.pvd
  debug/        host_ / ni_ / mapping_ + debug_*.pvd  (optional)
  curve/        CSV
  log/          reports
  fig/          screenshots
```

Rules:

- File names and `.pvd` `timestep` use **Simulation Step** from `view_export(step)`.
- Export frequency controlled by Driver (`VTK_EVERY`).
- Format: legacy ASCII `.vtk` (V1).
- Legacy nested `stepXXXX/` layout is **retired**.

---

## I.5 API contract (V1)

```c
typedef struct VisualizationConfig {
    int enable_mesh;       /* default 1 */
    int enable_physical;   /* default 1 */
    int enable_hybrid;     /* default 1 */
    int enable_debug;      /* default 0 */
} VisualizationConfig;

int vis_begin(const char *case_name, ...);
int view_export(int step, const VisualizationConfig *cfg);
void vis_end(void);
```

---

## I.6 V1 status

| Stage | Work | Status |
|-------|------|--------|
| V1 Arch | Four-view object-centric layout | **FROZEN** |
| V1 Impl | DisplayModel + `view_export` | **DONE** |
| V1 Rollout | B1R / B2 / B2plus / B3 (+ others as wired) | **DONE** (baseline) |

**Do not** rewrite V1 into V2 directories in one shot. Migrate view-by-view when a real DEM coupling / fracture case needs it.

---

# Part II — Visualization Architecture V2.0 Target Specification

> **目标架构（Target Specification）——不是立即实现方案。**  
> V1 继续作为可运行基线；V2 作为面向论文与科研解释的演进方向。  
> **当前只更新本文档；不改 `vis/view_export` 代码。**  
> 等真实 DEM 耦合 / 破碎算例跑通后，再按 §II.5 优先级逐层增加。

---

## II.1 Design Philosophy

当前 V1 以求解器对象为组织方式：

```
Tet
Sphere
Bond
Debug
```

V2 转换为以科研使用者问题为中心：

```
模型是什么？
结构如何耦合？
界面如何传力？
裂纹如何演化？
结果是否可信？
```

核心原则：

1. Visualization Layer 只读 Solver State；
2. 不参与时间积分和物理更新；
3. 每个 View 只回答一个明确科学问题。

---

## II.2 View Hierarchy

最终结构：

```
Result/<Case>/

├── overview/
│
├── physical/
│
├── hybrid/
│
├── interface/
│
├── crack/
│
├── field/
│
└── debug/
```

---

## II.3 View Definition

### II.3.1 Overview View

**科学问题：** 当前模型如何分区？FEM、DEM 和耦合区域在哪里？

**内容：**

- FEM 区域
- DEM 区域
- Interface 区域
- Crack 预制区域
- Boundary condition

**用途：** 算例介绍；开题/答辩模型示意；快速理解模型。

---

### II.3.2 Physical View

**科学问题：** 该数值模型对应的真实物理结构是什么？

**内容：**

- FEM 实体区域
- DEM 等效连续显示区域
- 位移场

**用途：** 宏观变形展示；论文结果主图。  
（V1 Physical 可直接演进，不推倒重来。）

---

### II.3.3 Hybrid View

**科学问题：** FEM 与 DEM 如何共同描述同一物理区域？

**内容：**

- FEM Tet
- Proxy Sphere
- Free Sphere

**增强字段（目标）：**

```
motion_mode
region
sphere_radius
bond_count
```

**用途：** 共生耦合方法说明；Proxy/Free 机制展示。

---

### II.3.4 Interface View

**科学问题：** FEM 与 DEM 之间如何传递力和位移？

**内容（重点）：**

- Interface region
- Proxy–Free bond
- Interface force

**字段（目标）：**

```
bond_force
bond_state
interface_distance
motion_mode
```

**用途：** InterfaceBond 验证；界面传力分析。

---

### II.3.5 Crack View

**科学问题：** 裂纹如何产生和扩展？

**内容（只显示）：**

- 失效 Bond
- 破坏区域
- 裂纹路径

**字段（目标）：**

```
bond_damage
failure_mode
failure_time
```

**用途：** Brazilian splitting；Mode I；Fragmentation。

---

### II.3.6 Field View

**科学问题：** 结构响应是否符合力学规律？

**FEM 字段（目标）：**

```
stress
strain
principal_stress
energy
```

**DEM 字段（目标）：**

```
velocity
contact_force
bond_force
damage
```

**用途：** 定量分析；验证算例。

---

### II.3.7 Debug View

**科学问题：** 算法内部是否正确？

**内容：** 保留 V1：

```
host
mapping
shape function
bond debug
```

**特点：** 默认关闭；不用于论文展示。

---

## II.4 V1 → V2 Migration

| V1 | V2 |
|----|----|
| mesh | overview + hybrid + debug |
| sphere | hybrid |
| bond | interface + crack |
| physical | physical |
| debug | debug |
| *(new)* | field |

Migration rule: **additive**. New Views may appear beside V1 exports until Drivers opt into V2 layout; do not delete V1 paths without a freeze note.

---

## II.5 Implementation Priority

### Priority 0（已有 · 保持）

- physical  
- hybrid  
- debug  

### Priority 1（论文必须 · 有算例需求时再做）

新增：

- overview  
- crack  
- field  

对应算例：Cantilever（method / A 底座）、Brazilian、Mode I / Rock Cutter。

### Priority 2（方法深化）

新增：

- interface  

对应：InterfaceBond 专题分析。

**Trigger to start coding V2 Views:** 第一个真实 DEM 耦合 / 破碎算例（如 B4）需要对应图件时，按上表逐层增加——不是现在一次性实现。

---

## II.6 与 Benchmark 对应

| Benchmark | 主要 View（目标） |
|-----------|-------------------|
| Cantilever (MV / F2) | physical + field |
| Tensile rod (MV) | field |
| Brazilian (B4) | crack + field (+ overview) |
| Mode I / Rock Cutter (B5) | interface + crack + hybrid |

与 `ACCEPTANCE_ROADMAP.md` 一致：Method Verification 与 Acceptance Benchmarks 共用 V2 问题导向视图，但交付图优先级以验收算例为准。

---

## II.7 Non-goals（V2 Target 暂不包含）

V2 目标规格**暂不包含**：

- Surface reconstruction（Alpha Shape / Poisson 等）
- MxSim 专用格式（验收输出另轨；可后接 adapter，不混进本 View 树）
- 交互式后处理平台

这些条目出现前须单独修订本文件。

---

## II.8 Boundary statement

| | V1 | V2.0 |
|--|----|------|
| 性质 | 能跑的工程实现 | 面向论文与科研解释的可视化体系 |
| 组织方式 | 求解器对象 | 使用者科学问题 |
| 现在做什么 | 继续用 | **只定规范** |
| 何时写代码 | 已完成 | 破碎/耦合算例需要时，按 Priority 逐层加 |

---

*End Visualization Architecture — V1 FROZEN baseline + V2.0 Target Specification*
