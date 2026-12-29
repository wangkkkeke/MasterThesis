# InterfaceBond Level-1 设计说明书 — Bond Management Framework

> **HISTORICAL（D010）**：不作为 Prototype 编码依据。键力学迁入 \Prototype/Design/05_BPMBondModel.md\。见 \Archive/README.md\。


> 状态：**已实现并验证**（v1.1 冻结，M3 完成 2026-07-07）  
> 版本：v1.1 | 2026-07-07  
> 路径：`03_Development/Design/InterfaceBond_Level1.md`  
> 前置：`InterfaceBond_Level0.md`（已完成）、`Verification/InterfaceBond_Level0_Verification.md`  
> 关联：Issue003（识别）、Issue005/006（力计算与注入）

---

## 1. 设计目标（Goal）

**Level-1 不再关注单条 InterfaceBond 的力学正确性，而是验证 InterfaceBond 在多键条件下的工程管理能力，包括 Bond 的识别、创建、唯一性维护、循环计算、删除以及力汇集，为后续真实 DEM 耦合提供稳定的数据管理框架。**

在保持单 Bond 力学模型（`Fn = Kn·dun`）**不变**的前提下，本阶段验证 **InterfaceBond Bond Management Framework**：

```
Identify → CreateBond → Store → Iterate → Accumulate → RemoveBond → Re-Identify
```

| 阶段 | 证明内容 |
|------|----------|
| Level-0 | 单 Bond **力学正确性** |
| Level-1 | 多 Bond **工程可管理性** |
| Level-3 | 仅更换 **Particle 数据源**（mock → real DEM），Manager 不变 |

**开发平台：** MultiFracS 6.4.80（`Source/2025-12-14`），`CalulationType=1`。

---

## 2. 与 Level-0 的关系

| 维度 | Level-0 | Level-1 |
|------|---------|---------|
| 力学模型 | 单 Bond 法向弹簧 | **不变** |
| `ibond_compute_forces()` | 已冻结 | **不改签名、不改公式** |
| 验证焦点 | `Fn = Kn·Δu` | Identify / Create / Delete / Iterate / Accumulate / 唯一性 |
| 逻辑层 | 无（分散在 `CPUUSER`） | **`BondManager`** |
| 数据层 | `nibond` + 分散指针 | **`BondTable`（Manager 内部成员）** |
| DEM 端抽象 | `MockSphere`（Level-0 命名） | 统一为 **`Particle`**（`mock` / `real`） |

Level-0 代码中的 `MockSphere` 在 Level-1 迁移为 `Particle`；`compute_force()` **一行不改**，仅位移来源函数读取 `Particle`。

---

## 3. 架构：BondManager + BondTable

### 3.1 为何是 Manager 而非 Table

`BondTable` 仅是 **连续数组存储**（`bond[0..nbond-1]`）。Level-1 要验证的是完整 **管理行为**：

| 能力 | 说明 |
|------|------|
| **Identify** | 搜索并建立 Node–Particle 配对 |
| **CreateBond** | 追加键并维护索引 |
| **RemoveBond** | 删除并压缩，表仍连续 |
| **Search** | 按 anchor / particle 查重（唯一性） |
| **Iterate** | `ForEachBond` 循环计算 |
| **ApplyForce** | 按节点 **力汇集** 后写回 |

论文表述：**InterfaceBond Bond Management Framework**；内部以 `BondTable` 为数据成员。

### 3.2 结构关系（草案）

```c
typedef struct {
    int         nbond;
    int         capacity;
    BondAnchor *anchors;
    Particle   *particles;   /* 替代 MockSphere；Level-0 字段可 typedef 兼容 */
    BondPair   *bonds;
    BondForce  *forces;
} BondTable;

typedef struct {
    BondTable table;
} BondManager;
```

### 3.3 Particle（统一 DEM 端抽象）

```c
typedef struct {
    int   is_mock;       /* 1=Level-0/1 配置驱动；0=Level-3 来自 CPUCORE DEM */
    Real  x0, y0, z0;
    Real  ux, uy, uz;
    Real  radius;
    int   dem_node_id;   /* Level-3：真实 DEM 节点；-1 表示 mock */
} Particle;
```

| Level | Particle |
|-------|----------|
| Level-0 | `Particle(mock)`，单粒子 |
| Level-1 | `Particle(mock)`，多粒子驱动多 Bond |
| Level-3 | `Particle(real)`，同一 `compute_force()` |

### 3.4 BondTable 约束（数据层）

1. **连续存储：** `bonds[0..nbond-1]` 无空洞；`RemoveBond` 后 shift-left 压缩。
2. **唯一性：** 同一 `(anchor_id, particle_id)` 不得重复；`Identify` 前 `Clear` 或 `Search` 去重。
3. **Level-3：** 仅 `particles[i].is_mock = 0` 且填充 `dem_node_id`；**BondManager API 不变**。

### 3.5 CPUUSER 迁移（计划）

```c
BondManager  ibond_mgr;
int  ibond_verify_case;   /* 0=正常；1..3=Level-0；5..8=Level-1 Case E..H */
```

`nibond` 日志可写为 `ibond_mgr.table.nbond`。

---

## 4. 模块划分

```
User_solver/InterfaceBond/
├── ibond_types.h          /* BondManager / BondTable / Particle */
├── ibond_table.c          /* 数据层：存储、压缩、reserve */
├── ibond_manager.c        /* 逻辑层：Identify / Create / Remove / ForEach / Clear */
├── ibond_init.c           /* ibond_identify → 委托 BondManager */
├── ibond_kinematics.c     /* 读 Particle 位移；单 Bond 不变 */
├── ibond_force.c          /* 单 Bond 力学；不变 */
└── ibond_apply.c          /* ApplyForce：按 node_id 汇集 */
```

### 4.1 BondManager API（待冻结）

| 函数 | 职责 |
|------|------|
| `ibond_mgr_init(BondManager *m)` | 初始化 |
| `ibond_mgr_free(BondManager *m)` | 释放 |
| `ibond_mgr_clear(BondManager *m)` | 清空（**Identify 入口必调**） |
| `ibond_mgr_identify(CPUCORE, CPUUSER, BondManager *)` | 搜索 + CreateBond |
| `ibond_mgr_create_bond(...)` | 追加一条；查重失败则跳过 |
| `ibond_mgr_remove_bond(BondManager *m, int i)` | 删除并压缩 |
| `ibond_mgr_foreach_bond(m, callback)` | 循环（或 compute 内 for） |
| `ibond_mgr_apply_forces(...)` | 力汇集 + 写 `d1dnfx` |
| `ibond_compute_forces(...)` | 对每条 bond 调用 Level-0 公式（不变） |

**冻结原则：** 单条 `BondPair` 的 `Fn = Kn·dun` **不得**因 Level-1 修改。

---

## 5. Level-1 验证重点

### 5.1 Identify — 多对配对

```
Node1 ↔ Particle1 → bond[0]
Node2 ↔ Particle2 → bond[1]
Node3 ↔ Particle3 → bond[2]
```

### 5.2 BondTable — 连续与删除

- `bond[0..nbond-1]` 下标连续
- `RemoveBond(1)` 后 `nbond==2`，可安全 `ForEachBond`

### 5.3 Force Accumulation — 同节点多键

```
Bond0 → Node1 (F0)
Bond1 → Node1 (F1)
Bond2 → Node2 (F2)

F(Node1) = F0 + F1   /* ApplyForce 前模块内累加 */
```

### 5.4 唯一性 — 重复 Identify（Case H）

```
Identify() → nbond = 3
Identify() → nbond = 3   /* 不得变为 6 */
```

真实 DEM 动态搜索依赖此性质。

---

## 6. 验证 Case（Level-1）

保留 Level-0 Case A–D 回归（`verify_case` 1–3）。

| Case | 名称 | 设置 | 预期 | 验证点 |
|------|------|------|------|--------|
| **E** | 多键同节点汇集 | 3 Bond → **同一** Node1 | `F_node1 = F0+F1+F2` | Force Accumulation |
| **F** | 删除后表连续 | 删除 `bond[1]` | `nbond=2`；遍历与力正确 | RemoveBond + 压缩 |
| **G** | 删除后 Re-Identify | F 之后再次 `Identify()` | `nbond` 与键集合正确恢复 | 重建 |
| **H** | 连续两次 Identify | `Identify()` ×2，无中间删除 | 第二次仍 `nbond=3`，非 6 | **Bond 唯一性** |

**`verify_case` 扩展：**

| 值 | 用途 |
|----|------|
| `0` | 正常模式（Case D 几何） |
| `1`–`3` | Level-0 回归 A/B/C |
| `5` | Case E |
| `6` | Case F |
| `7` | Case G |
| `8` | Case H |

**通过标准：**

1. Case E：力汇集误差 < 1%
2. Case F：删除后表连续、无越界
3. Case G：删除后 re-identify 正确
4. Case H：`Identify` 两次后 `nbond` 不变、无重复键
5. Level-0 回归 1–3 仍全部通过

---

## 7. 最小验证场景

仍用 `minimal_coupling.inp`；通过 `ibond_config_particles()`（或 Case 配置）布置 **3 个 mock Particle** 驱动多 Bond。Case E 三粒子对准同一节点；Case H 在 `user_solver` 首步连续调用两次 `Identify()` 并打日志。

---

## 8. 项目 Milestone（论文目录级）

| Milestone | 内容 | 状态 |
|-----------|------|------|
| **M1** | Interface 接口验证（User Solver + 参数链 + CPUCORE） | **已完成** |
| **M2** | Single Bond Verification（Level-0，力学正确性） | **已完成** |
| **M3** | **Bond Management**（Level-1，本框架） | **已完成** |
| **M4** | **Interface Representation**（Level-2，R2 Face Centroid） | **Next** |
| **M5** | Real DEM Coupling（Level-3，Particle 数据源替换） | Pending |

**M3 展开：**

```
Bond Management
├── Identify
├── CreateBond
├── RemoveBond
├── ForEachBond / Iterate
├── ApplyForce（Accumulation）
└── 唯一性（Case H）
```

**答辩表述：** Level-5 不是新架构，而是 `Particle.is_mock = 0`；Manager 与 Level-1 相同。

---

## 9. 编码顺序（冻结后）

| Step | 内容 | 验证 |
|------|------|------|
| 1 | `Particle` + `BondTable` + `BondManager` 类型 | 编译 |
| 2 | `ibond_table.c` + `ibond_manager.c` | init/create/remove/clear |
| 3 | `MockSphere` → `Particle` 迁移（typedef 兼容 Level-0） | 回归 1–3 |
| 4 | `Identify` 多 Bond + `CreateBond` 查重 | Case E/H 识别 |
| 5 | `ApplyForce` 按 node 累加 | Case E |
| 6 | `RemoveBond` + Case F/G | 删除与重建 |
| 7 | Case H 双次 Identify | 唯一性 |
| 8 | `InterfaceBond_Level1_Verification.md` | 归档 |

---

## 10. 文档归档

```
03_Development/
├── Design/
│   ├── InterfaceBond_Level0.md
│   └── InterfaceBond_Level1.md          ← 本文
└── Verification/
    ├── InterfaceBond_Level0_Verification.md
    └── InterfaceBond_Level1_Verification.md   （M3 完成后）
```

---

## 11. 设计原则

1. **Manager 与 Table 分离：** Table 存数据；Manager 管行为；`compute_force` 管力学。
2. **Particle 统一抽象：** 论文与代码均不说「多个 MockSphere」，而说 **多 Particle / 多 Bond**。
3. **由简入繁：** M3 工程可扩展性 → M4 几何 → M5 数据源。
4. **回归永久化：** `verify_case` 1–3（M2）+ 5–8（M3）每次改码必跑。

---

## 12. 待评审项

| 编号 | 问题 | 建议 |
|------|------|------|
| L1-Q1 | 删除：shift-left | 保持 bond 下标与 Case 直观一致 |
| L1-Q2 | Case H 触发：verify_case=8 在 identify 内连调两次 | 是 |
| L1-Q3 | `MockSphere` 迁移 | `typedef Particle MockSphere` 过渡期兼容 |
| L1-Q4 | `d1dnfx` 累加语义 | 编码前查主程序一步是否清零 |

---

**下一步：** 回复「冻结」后进入 M3 编码。
