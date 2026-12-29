# Architecture Freeze v1（最终候选版）

> 状态：**已与 `毕业/Algorithm` Canonical 对齐；编码在 Algorithm**  
> 版本：v1-rev3 | 2026-07-13  
> 依据：D010；ADR002（实现侧 `Algorithm/ADR002_*.md`）；`00_Project/Canonical_Alignment.md`  
> 术语：CONSTRAINED ≡ Proxy；FREE ≡ Free  
> 概念管线（与 Algorithm ConceptModel 一致）：  
> Tet Mesh → Global Sphere → Host Tet → Region Inheritance → Motion Mode → Bond → Symbiotic Topology  
> 本文禁止：字段、SOA、API、代码（代码见 Algorithm/Prototype）  
> 实现载体：**`毕业/Algorithm/Prototype`**（不依赖 MultiFracS）

---

## 修订相对 v1-rev2 的要点（D010）

| 项 | 变更 |
|----|------|
| 研究目标 | 验证共生思想本身，而非 MultiFracS 平台接口 |
| 颗粒场 | **全域生成**，再分类为 CONSTRAINED / FREE |
| Proxy | 废止「非真实 Proxy Point」；固结球亦为真实 Particle |
| 开裂区 | 对应 Tet 可 **inactive**，不参与 FEM |
| 传力 | 球–球 BPM Bond；InterfaceBond 仅作历史概念来源 |
| 平台 | MultiFracS = Reference only，非实现依赖 |

### 必须冻结的三句话（不可再议）

1. **Particle field is globally generated before simulation.**（模拟前全域生成颗粒场。）  
2. **FEM and DEM coexist through constrained/free particle classification.**（FEM 与 DEM 经固结球/自由球分类共存。）  
3. **Fracture domain FEM elements can be deactivated and replaced by particle interaction.**（开裂域四面体可停用，由颗粒相互作用接替。）

---

## 修订相对 v1-rev1 的要点

| 项 | 变更 |
|----|------|
| Core | 改为基础设施；不再依赖 FEM/DEM/Constraint |
| Constraint | 不拥有 Particle↔Tet Mapping，只读 |
| Preprocess | 新增子系统；建立 Scene，不参与运行时 |
| Scene / Simulation | 新增顶层概念 |
| Part 7 | Initialization Pipeline |
| Part 8 | Constraint Particle Generation（仅职责） |
| 下一步 | 不进 Data Structure；先 Generation Strategy（全域）→ 数据结构 |

---

## Part 1：系统边界（System Boundary）

程序子系统如下。职责单一；「禁止」为硬边界。

### Core

| 负责 | 禁止 |
|------|------|
| 时间与步长等公共状态的存放约定 | 调用或编排 FEM / DEM / Constraint |
| 配置、日志、通用容器与内存约定 | 任何物理本构、接触、键、插值 |
| 被各物理模块共享的基础设施 | 「控制器」角色 |

### Preprocess

| 负责 | 禁止 |
|------|------|
| 读入并建立整个 **Scene** | 时间步进、显式积分 |
| Mesh、Material、Boundary 的初始建立 | 邻域搜索、接触、键计算 |
| DEM 区域划分相关的初始标记；开裂区 Tet **inactive** 标记 | 运行时插值与力回传 |
| **全域** Particle 生成、CONSTRAINED/FREE 分类与 Mapping 的**建立** | 作为求解器参与每步循环 |

### FEM

| 负责 | 禁止 |
|------|------|
| **active** 四面体连续体：应变/应力、内力 | 邻域、接触、键 |
| 节点显式积分 | 直接更新任何 Particle 的位置/速度 |
| 节点力累加与节点侧边界 | 生成或维护 Constraint Particle；对 **inactive**（开裂区）单元做本构/内力 |

### DEM

| 负责 | 禁止 |
|------|------|
| **全部** Particle（FREE + CONSTRAINED）的邻域、接触、键 | 四面体形函数插值 |
| FREE 颗粒的运动积分 | 将力写回四面体节点 |
| Particle 上接触/键力的累加 | 第二套粒子类型体系；维护 Mesh Mapping |

### Constraint

| 负责 | 禁止 |
|------|------|
| 读 Mapping：Tet 场 → CONSTRAINED 的位置/速度插值 | 邻域、接触、键 |
| CONSTRAINED 的力 → 四面体节点力分配 | 时间推进、显式积分 |
| 运行时数据交换（只读 Mapping） | **拥有或维护** Particle↔Tet 归属 |

### IO

| 负责 | 禁止 |
|------|------|
| 文件级读入/写出 | 物理状态机、本构、接触 |
| 与 Preprocess / Simulation 配合的输入输出 | 实现耦合算法 |

### Benchmark

| 负责 | 禁止 |
|------|------|
| 最小算例规格、预期判据、对照流程 | 成为生产求解路径的永久特殊分支 |
| 保留渐进验证思想 | 依赖已废弃的外部工程开关体系 |

---

## Part 2：模块依赖关系（Dependency）

**依赖 ≠ 调用顺序。**

- 依赖：谁编译/概念上需要谁提供的基础设施或数据约定。  
- 调用顺序：由 `main` / **Simulation** 编排，不是 Core 调度物理模块。

### 依赖图（箭头 = 依赖）

```text
                    Core
                  ↗  ↑  ↖
                 /   |   \
              FEM   DEM   Constraint
                 \   |   /
                  ↘  ↓  ↙
                 （均不互相直接依赖）

    Preprocess ──→ Core
    Preprocess ──→ Scene（建立）

    IO ──→ Core
    Benchmark ──→ Core
    Benchmark ──→ IO（可选）

    Simulation 编排：Preprocess（一次）→ 循环内 Constraint / DEM / FEM
    Simulation 依赖 Core；编排 FEM、DEM、Constraint（调用，非 Core 依赖它们）
```

更准确的依赖方向：

```text
          Core          ← 基础设施
        ↑  ↑  ↑
        │  │  │
      FEM DEM Constraint

Preprocess ──→ Core
IO ──────────→ Core
Benchmark ───→ Core
Simulation ──→ Core
Simulation 调用（非模块依赖倒置）→ FEM, DEM, Constraint, Preprocess
```

### 允许

| 谁 | 可依赖谁 |
|----|----------|
| FEM / DEM / Constraint | Core |
| Preprocess | Core；写出 Scene |
| Constraint | 读取 Scene 中的 Mesh/Tet/Node 与 Particle（含 Mapping） |
| Simulation | Core；编排各子系统 |
| IO / Benchmark | Core |

### 禁止

| 禁止 | 原因 |
|------|------|
| **Core → FEM / DEM / Constraint** | Core 不是控制器 |
| **DEM → FEM** | DEM 不直接访问连续体求解 |
| **FEM → DEM** | FEM 不认识 Particle 接触 |
| **FEM ↔ DEM 循环依赖** | 硬禁止 |
| **Constraint 维护 Mapping** | Mapping 属 Scene / Preprocess |
| **Preprocess 参与时间步** | 只初始化 |
| **DEM / FEM 生成约束颗粒** | 生成属 Preprocess |

---

## Part 3：数据流（Data Flow）

只谈数据：谁产生、谁修改、谁消费。

### 运行时主链

```text
Tet Node 运动学（FEM 维护）
    → Interpolation（Constraint 写 CONSTRAINED 的 x,v）
    → Neighbor / Contact / Bond（DEM 写 Particle.force）
    → CONSTRAINED 上的 Particle Force
    → Force Distribution（Constraint 写 Tet Node 耦合力）
    → Tet Node Force
    → Explicit FEM（FEM 更新 Node 运动学）
    → FREE Particle Update（DEM 更新 FREE 的 x,v）
```

### 所有权表

| 数据 | 产生 | 修改（运行时） | 消费 |
|------|------|----------------|------|
| Mesh 拓扑 | Preprocess / IO | v1 视为固定 | FEM、Constraint、Preprocess |
| Node 运动学 | 初值：Preprocess；其后 | **仅 FEM** | Constraint、IO |
| Node 力 | FEM 内力/边界；Constraint 耦合项 | FEM 与 Constraint 按约定累加 | FEM 积分 |
| Particle 全体 | Preprocess（含生成） | 见下 | DEM、Constraint |
| FREE 运动学 | 初值 Preprocess | **仅 DEM 积分** | DEM |
| CONSTRAINED 运动学 | 初值可来自生成；每步 | **仅 Constraint 插值** | DEM |
| Particle↔Tet Mapping | **Preprocess** | v1 运行时不改 | Constraint（只读） |
| Neighbor / Contact / Bond | DEM | DEM | DEM |
| Particle.force（接触/键） | DEM | DEM 累加 | Constraint 读 CONSTRAINED；DEM 用于 FREE |
| Scene | Preprocess 建立 | 运行时由各写者改其份内字段 | Simulation |
| Simulation 控制量（t, dt, step） | Simulation / Core 约定 | Simulation | 全体编排 |

### 铁律

1. 节点运动学：FEM 独占写。  
2. FREE 运动学：DEM 独占写。  
3. CONSTRAINED 运动学：Constraint 独占写（插值）。  
4. 接触/键：只在 DEM 内产生。  
5. Mapping：Preprocess 建立；Constraint 只读；DEM/FEM 不维护。

---

## Part 4：时间循环（Time Loop）

仅阶段与必要性。由 **Simulation** 编排，非 Core。

```text
[一次性] Preprocess → 建立 Scene

每时间步（Simulation）：
  Step Begin
    → 清零本步力缓冲
    → Interpolation（Constraint）
    → Neighbor（DEM）
    → Contact / Bond（DEM）
    → Force Distribution（Constraint）
    → Explicit FEM（含内力与节点积分）
    → Particle Update（DEM：仅 FREE）
    → Output（按需）
  Step End
```

| 阶段 | 为何在此 |
|------|----------|
| Preprocess 在循环外 | 生成与 Mapping 属初始化，v1 不每步重生 |
| Interpolation 在邻域/接触前 | 接触几何依赖本步约束颗粒真实位置 |
| Neighbor → Contact/Bond | 接触依赖邻域；同属 DEM |
| Force Distribution 在 DEM 出力后、FEM 积分前 | 节点积分需本步耦合力 |
| Explicit FEM 在分配后 | 连续体推进依赖完整节点力 |
| FREE Update 在接触后 | 自由颗粒用本步力积分；约束颗粒本步不积分 |
| Output 在步末 | 与本步状态一致 |

Constraint **不推进时间**。

---

## Part 5：核心对象（Core Objects）

不列字段；只列对象与关系。

### 顶层

| 对象 | 含义 |
|------|------|
| **Scene** | 世界：Mesh、Particle、Material、Boundary、Mapping、区域划分等**数据整体** |
| **Simulation** | 过程：时间、步、dt、输出策略、对 FEM/DEM/Constraint 的**编排** |

### 场景内

| 对象 | 含义 | 关系 |
|------|------|------|
| **Mesh** | 连续体离散 | 含 Node、Tet |
| **Node** | 有限元节点 | 属 Mesh；被 Tet 引用 |
| **Tet** | 四面体单元 | 引用 Node；可被 Mapping 关联到 CONSTRAINED Particle |
| **Particle** | 唯一颗粒类型 | FREE 或 CONSTRAINED；全体由 DEM 管理 |
| **Mapping** | Particle↔Tet（及必要的自然坐标等） | 由 Preprocess 建立；Constraint 只读 |
| **Neighbor** | 邻域关系 | Particle–Particle；属 DEM |
| **Contact** | 接触 | 属 DEM |
| **Bond** | 键 | 属 DEM |
| **Material** | 材料 | 关联 Tet 与/或 Particle |
| **Boundary** | 边界 | 主要作用于 Node（颗粒边界可后扩） |

### 关系摘要

```text
Simulation ──orchestrates──► Preprocess（一次）, Constraint, DEM, FEM, IO
Scene ──contains──► Mesh, Particle集合, Material, Boundary, Mapping, …
Mesh ──contains──► Node, Tet
Mapping ──links──► CONSTRAINED Particle ↔ Tet
DEM ──manages──► 全部 Particle
Constraint ──reads──► Mapping, Tet/Node, CONSTRAINED Particle
Constraint ──writes──► CONSTRAINED 运动学, Node 耦合力
```

---

## Part 6：设计原则（Design Principles）

1. **单一职责**：各子系统边界不可模糊。  
2. **Core 是基础设施，不是控制器**；编排属 Simulation / main。  
3. **禁止循环依赖**；尤其禁止 FEM↔DEM 直接互依。  
4. **DEM 统一管理全部 Particle**；仅 FREE / CONSTRAINED。  
5. **Constraint 不参与时间推进**；不做接触/键/邻域。  
6. **Mapping 属 Scene，由 Preprocess 建立**；Constraint 只读。  
7. **Preprocess 建立 Scene，不参与运行时求解**。  
8. **SOA / 数据集中 / 单一写者**（实现阶段遵守；此处只定原则）。  
9. **算法与数据解耦**：不衍生 Mock/Interface 等平行粒子类型。  
10. **渐进验证 / Benchmark 驱动**；不移植 MultiFracS 工程结构。  
11. **先架构 → Generation Strategy → 数据结构 → 编码**。

---

## Part 7：Initialization Pipeline（初始化流水线）

目标：在进入任何时间步之前，得到完整、只读约定下的 **Scene**。

### 建议顺序（职责顺序，非 API）

```text
1. 读入 / 建立 Mesh（Node, Tet）；建模起点可为全域四面体
2. 指定 Material，赋给单元（及颗粒材料约定）
3. 指定 Boundary
4. 划分区域：FEM（远场，Tet active） / Fracture-DEM（Tet 可标 inactive）
5. Global Particle Generation（全域布球，填满求解域）
6. Particle Classification（point-in-tet / 区域）
      → FEM 区 → CONSTRAINED
      → 开裂区 → FREE
7. 建立 Mapping（CONSTRAINED Particle ↔ 宿主 Tet + 形函数参数）
8. 一致性检查（归属、inactive 标记、初始不穿透等原则性检查）
9. 将 Scene 交给 Simulation；此后 Preprocess 不再改 Mapping（v1）
```

### 边界

| 属于 Pipeline | 不属于 Pipeline |
|---------------|-----------------|
| 全域布球、分类、Mapping、inactive 标记 | 邻域搜索（属运行时 DEM） |
| 初始 Scene | 每步插值 / 力回传 |
| 一次性 | v1 下的自适应重生成 |

---

## Part 8：Global Particle Field 与分类（职责与边界）

> 本章**只定职责**；packing 算法细节、粒径匹配等见 Generation Strategy（待按 D010 重写）。

### 物理与论文位置

- 全域先有（或建模为）四面体；再**全域布球**。  
- 球为唯一 DEM 几何实体；经分类成为 CONSTRAINED / FREE。  
- 球–球 BPM Bond 在界面处自然传力；固结球力回传 active Tet 节点。  
- 开裂区 Tet **inactive**，不参与 FEM。

### 职责归属

| 问题 | 答案（冻结） |
|------|----------------|
| 谁生成颗粒场？ | **Preprocess**（全域 packing） |
| 谁分类？ | **Preprocess**（point-in-tet / 区域标记） |
| 谁在运行时使用？ | **Constraint**（插值、力回传）；**DEM**（邻域/接触/键；仅 FREE 积分） |
| 谁维护 Mapping？ | **Preprocess 建立**；运行时 v1 **不维护、不重生成** |
| Constraint / FEM / DEM 生成粒子吗？ | **否** |

### 边界

- **做**：全域生成 Particle；分类；为 CONSTRAINED 写 Mapping；标记 inactive Tet。  
- **不做**：接触、键、邻域、时间积分、运行中动态重生（自适应属未来扩展）。  
- **结果**：CONSTRAINED 与 FREE 同为真实 Particle，仅运动学约束不同。

### 与 DEM / Constraint 的关系

```text
Preprocess: Global Packing → Classify → Mapping + inactive Tet
                ↓
Scene 固定（v1）
                ↓
Simulation 循环:
    Constraint: 读 Mapping，插值 / 分配力
    DEM: 全体 Particle 邻域与接触/键；仅 FREE 积分
    FEM: 仅 active Tet
```

---

## Freeze 声明

**Architecture Freeze v1（rev3，D010）** 以上为最终候选。

确认后：

1. 不进入 Data Structure  
2. 下一阶段：按 D010 **重写 Generation Strategy**（全域 packing + 分类；废止「仅界面带」默认）  
3. 再后：Prototype 设计文档树 → 数据结构 → 编码  
4. 入口文档 / Roadmap / WBS 随后对齐（勿先于本 Freeze）

---

## Open Questions（仍需策略冻结）

| 编号 | 问题 | 状态 |
|------|------|------|
| Q1 | packing 密度/布局：规则格 / FCC / HCP / 随机？ | 开放 |
| Q2 | 粒径如何选取、是否与 tet 尺寸匹配？ | 开放 |
| Q3 | 复杂外形如何裁剪体外球？ | 开放 |
| Q4 | 界面处是否需特殊加密，或全域均匀即可？ | 开放 |
| Q5 | 生成区域：全域 vs 仅界面带？ | **已决：全域（D010）** |
| Q6 | Mapping 几何参数（自然坐标等）——策略原则 | 开放 |
| Q7 | 初始球球重叠如何处理？ | 开放 |
| Q8 | Benchmark 最小模型需要几种 packing 变体？ | 开放 |
| Q9 | 自适应重生成（v2+，v1 禁止） | 搁置 |
| Q10 | inactive Tet / 开裂区判定（预划分规则） | 开放 |

---

## 文档索引（工作区）

| 路径 | 用途 |
|------|------|
| `03_Development/Design/Architecture_Freeze_v1.md` | 本文 |
| `08_AIWorkspace/Decisions/决策记录.md` | D010 |
| 既有（待按 D010 修订） | `Constraint_Particle_Generation_Strategy.md` |
| 下一步（待建） | `03_Development/Prototype/Design/` |

---

*Architecture Freeze v1-rev3 | 候选 | 2026-07-13 | D010*
