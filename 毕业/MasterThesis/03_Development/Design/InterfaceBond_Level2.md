# InterfaceBond Level-2 设计说明书 — Interface Representation

> **HISTORICAL（D010）**：不作为 Prototype 编码依据。键力学迁入 \Prototype/Design/05_BPMBondModel.md\。见 \Archive/README.md\。


> 状态：**M4 已实现并验证**（M4-A + M4-B 完成）  
> 版本：v1.0 | 2026-07-07  
> 路径：`03_Development/Design/InterfaceBond_Level2.md`  
> 前置：Level-0（M2）、Level-1（M3）已完成并归档  
> 关联：Issue003（识别）、Issue005/006（力计算与注入）

---

## 1. 设计目标（Goal）

**M4 的研究问题不是「如何实现面质心」，而是：FEM 侧如何表示界面（Interface Representation）？**

在 M2（单 Bond 力学 `F_n = K_n \Delta u`）与 M3（Bond Management `Σ Bond`）已验证的前提下，Level-2 仅升级 **FEM 界面侧的表示方式**；DEM 侧仍为 `Particle`，`BondManager` 与 `ibond_compute_forces()` **单键力学公式不变**。

| Milestone | 内容 | 状态 |
|-----------|------|------|
| M1 | Interface 接口验证 | 已完成 |
| M2 | Single Bond Verification | 已完成 |
| M3 | Bond Management | 已完成 |
| **M4** | **Interface Representation** | **Next（本文）** |
| M5 | Real DEM Coupling | 待定 |

### 1.1 界面表示演进（Representation Ladder）

| 代号 | 表示 | 对应 Level | 状态 |
|------|------|------------|------|
| **R1** | Node | Level-0 / M2 | 已完成 |
| **R2** | Face Centroid | Level-2 / M4-A、M4-B | 第一版实现 |
| **R3** | SPH Representative | 未来 | 待定 |

面质心（Face Centroid）是 **R2 的一种实现**，不是 M4 的研究目标本身。

### 1.2 论文可用总述

Level-0/1 建立 InterfaceBond 的算法与管理框架；Level-2 回答 **FEM 界面几何如何参与键力计算与回传**；Level-3 再将 `Particle` 从 mock 换为真实 DEM。创新点仍是 InterfaceBond 键模型，Level-2 仅扩展 **界面表示（Interface Representation）**。

---

## 2. 核心抽象：InterfaceEntity

M3 已有 `Particle` ↔ `BondPair`。M4 在 FEM 侧引入比 `BondAnchor` 更高一层的抽象：

```
Particle
    ↕  BondPair（力学层不变：Fn = Kn · Δu）
InterfaceEntity
    ├── R1: Node
    ├── R2: FaceCentroid
    └── R3: SPHRepresentative（预留）
```

### 2.1 InterfaceEntity 定义（草案）

```c
typedef enum {
    IBOND_IFACE_NODE = 0,
    IBOND_IFACE_FACE_CENTROID = 1,
    IBOND_IFACE_SPH = 2
} IbondIfaceKind;

typedef struct {
    IbondIfaceKind kind;
    int   elem_id;          /* 面单元（如 CPS3）在 FEM 中的 id */
    int   node_ids[4];      /* 面节点（CPS3: 3 个有效） */
    int   nnodes;
  Real  xc, yc, zc;        /* 代表点：R1=节点坐标；R2=面质心 */
    Real  nx, ny, nz;       /* 外法向，单位向量 */
    Real  area;             /* 面等效面积（含厚度约定时记于文档） */
    /* R2/R3：形函数系数 N_i，在面节点处 */
    Real  shape_n[4];
} InterfaceEntity;
```

**与 BondAnchor 关系：** `BondAnchor` 可视为 R1 特化；Level-2 起 `identify(entity, particle)` 以 `InterfaceEntity` 为 FEM 端入参，`BondAnchor` 逐步内化为 `entity` 的存储视图或兼容别名。

**冻结意图：** `identify(InterfaceEntity*, Particle*)` 与 `compute_bond_force(entity, particle)` 的 **签名在 R2/R3 间不变**；仅 `get_entity_displacement()` 随 Representation 升级。

---

## 3. 子阶段：M4-A 与 M4-B（几何与载荷分配分离）

避免一上来就做「形函数 → 节点力」，将 M4 拆为两步，便于定位 Bug。

### 3.1 M4-A — Face Centroid 力（不分配）

```
Identify: 1 Face (CPS3) ↔ 1 Particle
    ↓
GetRelativeDisplacement(entity_centroid, particle)
    ↓
FaceForce = Kn · Δu_n · n        /* 与 M2 相同标量弹簧，作用点在质心 */
    ↓
记录 FaceForce（f_face_x, f_face_y, f_face_z）
    ↓
暂不写入节点（或仅日志/mock 缓冲）
```

**验证：** `FaceForce` 方向、大小与手算一致（Case I、Case K）。

### 3.2 M4-B — 形函数分配（M4 唯一新公式）

```
FaceForce（面合力，作用在质心语义上）
    ↓
F_node_i = N_i · F_face          /* 向量按分量缩放或整体缩放，见 §5.4 */
    ↓
Σ_i F_node_i = F_face            /* 力守恒 */
    ↓
写入 d1dnfx/y/z（经 BondManager ApplyForce 汇集）
```

**验证：** Case J（力守恒）。

| 子阶段 | 新增代码重点 | 不做什么 |
|--------|--------------|----------|
| M4-A | 面质心坐标、法向、质心位移、`FaceForce` | 形函数、节点分配 |
| M4-B | `shape_n[i]`、`distribute_face_force()` | 不改 `Fn = Kn·Δu` |

---

## 4. 四个核心设计问题（冻结前必须回答）

### 4.1 InterfaceEntity 如何定义？

- **R1（已完成）：** `kind=NODE`，`xc,yc,zc` 为节点坐标，`shape_n` 未用（等价 `N_1=1`）。
- **R2（M4）：** `kind=FACE_CENTROID`，由 **一个 CPS3 面单元** 确定：
  - `node_ids[0..2]` 来自 inp 中界面三角单元；
  - 质心：`xc = (x_1+x_2+x_3)/3`（初始构形）；
  - 法向 `n`：由边叉积得外法向（与 Level-0 默认 `+x` 在右界面算例上应一致，可手算核对）；
  - `area`：三角形面积（平面应力下与等效节点力分配有关，单位 SI）。
- **R3（预留）：** `kind=SPH`，质心与法向由 SPH/代理单元插值，接口字段复用 `InterfaceEntity`，`get_entity_displacement` 换实现。

**唯一性：** 每个 `(elem_id, particle_id)` 至多一条 Bond；`Identify` 前 `BondManager.Clear`。

### 4.2 Face 如何建立（Identify）？

**输入：** `CPUCORE` 中 FEM 节点坐标 `d1fnix/y/z`；inp 中界面面单元集合（可先硬编码 minimal_coupling 中一个 CPS3，再泛化为 `NSET` + 单元表）。

**算法（R2 / M4-A）：**

1. 取目标 CPS3 的三个界面节点 `n1,n2,n3`。
2. 构造 `InterfaceEntity`：`elem_id`、`node_ids`、`xc,yc,zc`、`n`、`area`。
3. 计算 Particle 中心到质心距离 `dist`；若 `dist ≤ rcut`，`CreateBond(entity_index, particle_index)`。
4. Case I：1 Face ↔ 1 Particle → `nibond = 1`。

**与 M3 关系：** 仍走 `BondManager`；`BondTable` 中每条 bond 的 FEM 端索引指向 `InterfaceEntity[]` 而非仅 `BondAnchor[]`。

### 4.3 FaceForce 如何计算？

**与 M2 完全相同**，仅位移采样点从节点改为质心：

```
u_entity = u_centroid(entity)   /* 质心位移：初始阶段可用节点位移平均 */
u_particle = u_particle(p)
Δu = u_particle - u_entity
Δu_n = Δu · n
F_n = K_n · Δu_n
F_face = -F_n · n  （FEM 侧反力记于 entity；Particle 侧 +F_n·n）
```

`ibond_compute_forces()` **内部仍是一条 Bond 的标量弹簧**；输出先写入 `BondForce` 的 **face 语义字段**（或 `BondForce.fem_fx` 在 M4-A 表示面合力，M4-B 前不写节点）。

**Case K：** Particle 沿法向平移（`verify_case` 规定位移），检查 `F_face` 始终沿 `±n`，符号随 `Δu_n` 正确翻转。

### 4.4 FaceForce 如何分配回节点？

**M4 唯一新公式（论文创新表述不变，仅多写一节分配）：**

\[
\mathbf{F}_{node,i} = N_i \, \mathbf{F}_{face}
\]

- CPS3 在质心处：`N_i` 为形函数在质心对节点 `i` 的值。常应变三角元在质心处 `N_i = 1/3`（均匀分配特例）。
- **力守恒（Case J）：** \(\sum_i \mathbf{F}_{node,i} = \mathbf{F}_{face}\)（向量求和）。
- 实现：`distribute_face_force(entity, F_face, node_forces[])` → `ApplyForce` 累加至 `d1dnfx`。

**禁止：** 在 M4-A 中提前写节点；在 M4-B 中修改 `K_n` 或 `Δu` 计算公式。

---

## 5. 验证 Case（Level-2）

保留 M2（`verify_case` 1–3）与 M3（5–8）回归。

| Case | 子阶段 | 设置 | 预期 | 验证点 |
|------|--------|------|------|--------|
| **I** | M4-A | 1 Face（CPS3）↔ 1 Particle | `nibond=1`；`FaceForce` 可手算 | Identify + 面键 |
| **J** | M4-B | 已知 `F_face` 分配至 3 节点 | `Σ F_node = F_face` | 力守恒 |
| **K** | M4-A/B | Particle 沿 `n` 平移 | `F_face ∥ n`，符号正确 | 方向一致性 |

**`verify_case` 规划（草案）：**

| 值 | 用途 |
|----|------|
| `9` | Case I |
| `10` | Case J |
| `11` | Case K |

---

## 6. 模块与文件规划（冻结后实施）

```
InterfaceBond/
├── ibond_types.h           /* + InterfaceEntity, FaceForce 缓冲 */
├── ibond_entity.c          /* NEW：质心、法向、面积、形函数 N_i */
├── ibond_manager.c         /* identify(entity, particle) */
├── ibond_kinematics.c      /* get_entity_displacement() */
├── ibond_force.c           /* 不变：单 Bond Fn */
├── ibond_distribute.c      /* NEW（M4-B）：F_node = N_i * F_face */
└── ibond_apply.c           /* 仍经 BondManager 汇集 */
```

**API 稳定性（继承 M2/M3）：**

```c
void ibond_identify_entity(CPUCORE, CPUUSER, BondManager *);
void ibond_compute_forces(...);          /* 不改公式 */
void ibond_distribute_face_forces(...);  /* M4-B 新增 */
void ibond_apply_forces(...);
```

---

## 7. 最小算例（minimal_coupling 扩展）

- 从现有右侧面 `NSET=fem_interface` 中选取 **1 个 CPS3** 作为 R2 界面单元。
- 1 个 `Particle(mock)` 置于质心外法向一侧，`dist < rcut`。
- M4-A 可先输出 `face_force_log.txt`；M4-B 再写 `d1dnfx`。

---

## 8. Milestone 与论文叙述

| 论文问题 | 对应 Milestone |
|----------|----------------|
| 键力公式对不对？ | M2 |
| 多键能不能管？ | M3 |
| **FEM 界面怎么表示？** | **M4（Interface Representation）** |
| DEM 数据从哪来？ | M5 |

**答辩表述：** 「为何用面质心？」→ 面质心是 R2 的实现选择，用于在单元尺度上定义界面几何与 `FaceForce`；节点表示（R1）已验证力学，面表示用于与连续界面及后续 SPH（R3）衔接。

---

## 9. 编码顺序（设计冻结后）

| Step | 内容 | 验证 |
|------|------|------|
| 1 | `InterfaceEntity` + `ibond_entity.c`（质心、法向、面积） | 手算与日志 |
| 2 | M4-A：`identify` 1 Face ↔ 1 Particle，`FaceForce` | Case I |
| 3 | M4-A：Case K 方向 | 符号 |
| 4 | M4-B：`distribute_face_force`，`N_i` | Case J |
| 5 | 回归 M2 + M3 + 撰写 `InterfaceBond_Level2_Verification.md` | 全绿 |

---

## 10. 待评审项

| 编号 | 问题 | 建议 |
|------|------|------|
| L2-Q1 | 质心位移：节点位移平均 vs 形函数插值 | M4-A 先用 **节点位移平均**，M4-B 与 `N_i` 自洽 |
| L2-Q2 | `F_face` 向量分配：分量缩放 vs 标量×n | 采用 **向量整体乘 `N_i`**，保证守恒 |
| L2-Q3 | CPS3 选取：硬编码 vs inp 解析 | 先 **硬编码 1 单元**，再读 inp |
| L2-Q4 | `BondAnchor` 是否保留 | 保留为 R1 视图；R2 用 `InterfaceEntity` |

---

## 11. 文档归档

```
03_Development/
├── Design/
│   ├── InterfaceBond_Level0.md      ✅
│   ├── InterfaceBond_Level1.md      ✅
│   └── InterfaceBond_Level2.md      ← 本文（草案）
└── Verification/
    ├── InterfaceBond_Level0_Verification.md  ✅
    ├── InterfaceBond_Level1_Verification.md  ✅
    └── InterfaceBond_Level2_Verification.md  （M4 完成后）
```

---

**下一步：** 设计已冻结。实施顺序：**M4-A**（Case I/K，`FaceForce` 不分配）→ **M4-B**（Case J，形函数分配）→ `InterfaceBond_Level2_Verification.md`。
