# InterfaceBond Level-0 设计说明书

> **HISTORICAL（D010）**：MultiFracS 路径已终止。本文不作为 Prototype 编码依据。  
> 键力学 / BondTable / 力守恒经验 → 迁入 `Prototype/Design/05_BPMBondModel.md`。  
> 归档说明：`03_Development/Archive/README.md`。

> 状态：**Level-0 设计已冻结**（v1.1 起按本文编码；变更须先改文档）  
> 版本：v1.1 | 2026-07-07  
> 路径：`03_Development/Design/InterfaceBond_Level0.md`  
> 关联：Issue003（识别）、Issue005（力计算）、Issue006（力注入）、ADR001（代理颗粒）

---

## 1. 设计目标（Goal）

在不依赖真实 DEM/SPH 输入的前提下，利用 **一个 mock 球** 验证 InterfaceBond 的完整算法流程：**识别 → 建键 → 力计算 → 力施加**，并满足作用-反作用与相对位移一致性。

本阶段验证的是论文核心链路：

```
FEM  ── InterfaceBond ── DEM（mock）
```

而非 MultiFracS 主程序能否从 inp 生成 DEM 球体。

**开发平台：** MultiFracS 6.4.80（`Source/2025-12-14`），`CalulationType=1`。

---

## 2. 验证模型（Minimal Verification Case）

### 2.1 几何与拓扑

```
1 × CPS3（平面应力三角形，可先复用 minimal_coupling 中一个单元）
        │
   BondAnchor（界面节点，Level-0）
        │
      Bond（法向弹簧 Kn，Level-0 暂不含切向）
        │
   Mock DEM Sphere（中心坐标 + 半径，存于 CPUUSER）
```

- 维度：先 **2D CPS3**（3 节点）；后续可升级为 1 × C3D4，算法接口不变。
- 界面节点：从 inp 的 `NSET=fem_interface` 中选取 **离 mock 球心最近的一个节点** 作为 Level-0 的 BondAnchor（`anchor_kind = NODE`）。

### 2.2 BondAnchor 演进（不写死在「节点」上）

```
BondAnchor
    │
    ├── Node         ← Level-0 / Level-1
    ├── FaceCenter   ← Level-2（形函数分配回面节点）
    └── SPH          ← Level-3（i1sphfnid 插值）
```

力学层 `compute_bond_force(anchor, sphere)` **不随 Anchor 类型改变**；仅 `identify()` 与 `get_anchor_displacement()` 随 Level 升级。

### 2.3 与主程序数据的关系（实验结论）

| 字段 | 含义（6.4.80 实测） | Level-0 是否使用 |
|------|---------------------|------------------|
| `nfn` | FEM 节点数 | 是 |
| `nsph` | FEM 侧 SPH/代理单元数 | **否**（Level-0 不用） |
| `ndn` | 离散节点总数 | 读节点位移；`ndn-nfn` 在纯 FEM 中为节理节点，**不等于 DEM 球数** |
| `d1dncx/y/z` | 节点当前坐标 | 是（Anchor 位移） |
| `d1dnfx/y/z` | 节点合力累加数组 | 是（`apply_force` 写入 FEM 端） |

Mock 球 **不注册** 到 `CPUCORE`，不参与 `Cd3D` 接触求解。

---

## 3. 模块划分

每个函数只负责一件事。调用链固定为：

```
ibond_identify()
        │
        ▼
   Bond Table（nibond, BondPair[]）
        │
        ▼
ibond_compute_force()      ← 每时间步，每条 Bond
        │
        ▼
   BondForce[]（fem 侧 + dem 侧）
        │
        ▼
ibond_apply_force()        ← mock：写 FEM + 日志 dem；real：写 FEM + DEM 节点
```

### 3.1 目录与文件规划（Level-0 冻结后实施）

InterfaceBond 源码独立子目录，便于日后从 `User_solver` 拆出或复用：

```
User_solver/
├── InterfaceBond/
│   ├── ibond_types.h      ← 类型定义（BondAnchor / BondPair / BondForce 等）
│   ├── ibond_math.h       ← Vec3、点积、范数等小工具（可选）
│   ├── ibond_init.c       ← ibond_identify()
│   ├── ibond_kinematics.c ← GetRelativeDisplacement 族
│   ├── ibond_force.c      ← ibond_compute_force()
│   └── ibond_apply.c      ← ibond_apply_force()（策略模式：mock / real）
├── Cpuuser.h              ← 仅 #include "InterfaceBond/ibond_types.h"，不反向包含
├── User_solve.c           ← 薄调度层 only
└── user_to_MultiFracS.c   ← 与 Issue006 力注入约定对齐（如需）
```

| 文件 | 职责 |
|------|------|
| `InterfaceBond/ibond_types.h` | 全部 InterfaceBond 类型与 API 声明 |
| `InterfaceBond/ibond_math.h` | `IbondVec3` 及向量运算 |
| `InterfaceBond/ibond_init.c` | `ibond_identify()` |
| `InterfaceBond/ibond_kinematics.c` | `ibond_get_anchor_disp()`、`ibond_get_sphere_disp()`、`ibond_relative_disp()` |
| `InterfaceBond/ibond_force.c` | `ibond_compute_force()` — **不写 cpucore** |
| `InterfaceBond/ibond_apply.c` | `ibond_apply_force()`、`ibond_check_action_reaction()` — **唯一平台适配层** |
| `User_solve.c` | 调度：`identify`（一次）→ 每步 `compute` + `apply` |
| `user_to_MultiFracS.c` | 可选：与主程序积分前的力汇总 |

**包含关系：** `Cpuuser.h` → `ibond_types.h`；`ibond_*.c` → `ibond_types.h` + `Cpucore.h`。**禁止**在 `ibond_types.h` 中 `#include "Cpuuser.h"`。

### 3.2 与现有 Issue002 字段的关系

当前 `Cpuuser.h` 中 `i1ibsphid` / `i1ibdnid` 等为 **Issue003 旧草案**（SPH×DEM 扫描）。Level-0 冻结后将以 `BondPair` + `BondAnchor` 为主表；旧数组在迁移完成前可保留但 **Level-0 路径不依赖**。

---

## 4. 数据结构

仅字段定义，不含实现。标量使用 `Real`（`Real.h`）。

### 4.1 Anchor 类型枚举

```c
typedef enum {
    IBOND_ANCHOR_NODE = 0,       /* Level-0/1：单节点 */
    IBOND_ANCHOR_FACE_CENTER = 1,/* Level-2：面质心 */
    IBOND_ANCHOR_SPH = 2         /* Level-3：SPH 代理点 */
} IbondAnchorKind;
```

### 4.2 BondAnchor（FEM 端抽象）

```c
typedef struct {
    IbondAnchorKind kind;

  /* Level-0：有效节点编号 [0, nfn) */
    int   node_id;

  /* 识别时刻的几何参考位置（m） */
    Real  x, y, z;

  /* 界面法向单位向量（Level-0 由几何或 inp 指定；未定时默认 +x 或外法向） */
    Real  nx, ny, nz;

  /* Level-2+ 预留：面单元 id、形函数系数等 */
    int   face_elem_id;
    Real  shape_n[4];
} BondAnchor;
```

### 4.3 MockSphere（DEM 端抽象，Level-0）

```c
typedef struct {
    int   enabled;          /* 1=使用 mock；0=使用真实 DEM 节点（Level-3） */

  /* 球心初始位置（m） */
    Real  x0, y0, z0;

  /* 球半径（m），识别与日志用 */
    Real  radius;

  /* 当前位移（m）；Level-0 相对 d1fn* 或绝对偏移 */
    Real  ux, uy, uz;

  /* 1=位移由本结构体控制（Case A）；0=随 cpucore 或固定 */
    int   prescribed;

  /* Level-3：真实 DEM 离散节点编号 d ∈ [nfn, ndn) */
    int   dem_node_id;
} MockSphere;
```

### 4.4 BondPair（键表一行）

```c
typedef struct {
    int        anchor_index;   /* BondAnchor[] 下标 */
    int        sphere_index;   /* MockSphere[] 下标；Level-0 恒为 0 */

    Real       kn, kt;         /* 可从 cpuuser->ibond_kn/kt 复制 */
    Real       rcut_at_build;  /* 识别时距离，便于日志 */

    int        broken;         /* 0=完整；Level-0 暂不断裂 */
} BondPair;
```

### 4.5 BondForce（单键力，作用-反作用对）

```c
typedef struct {
  /* 作用在 FEM/Anchor 侧的力矢量（N） */
    Real  fem_fx, fem_fy, fem_fz;

  /* 作用在 DEM/Sphere 侧的力矢量（N）；约定 fem + dem = 0 */
    Real  dem_fx, dem_fy, dem_fz;
} BondForce;
```

### 4.6 CPUUSER 扩展（规划字段名）

```c
/* 全局 */
int           ibond_level;           /* 0..4，当前开发级别 */
int           nibond;
BondAnchor   *anchors;               /* [nibond] 或独立 nanchor */
MockSphere    mock_sphere;           /* Level-0 单球 */
BondPair     *bonds;                 /* [nibond] */
BondForce    *forces;                /* [nibond]，每步更新 */

/* 识别参数（已有） */
Real ibond_kn, ibond_kt, ibond_rcut, ...;

/* Level-0 验证开关 */
int  ibond_verify_case;              /* 0=正常；1..4 对应 Case A..D */
```

---

## 5. Level-0 算法流程

### Step 1 — identify（仅首次，`user_solver` 第一次调用）

**输入：** `CPUCORE`（FEM 网格）、`CPUUSER`（`mock_sphere`、`ibond_rcut`、`ibond_kn/kt`）、界面 `NSET` 或最近节点规则。

**逻辑：**

1. 取 mock 球心 `C = (x0+ux, y0+uy, z0+uz)`（识别步可用初始位置）。
2. 在候选界面节点中找最近点 `P`，距离 `dist = |C - P|`。
3. 若 `dist <= ibond_rcut`：建立 **1 条** `BondPair`，`BondAnchor.kind = NODE`，`node_id = P`。
4. 否则：`nibond = 0`。

**输出：** `nibond`、`bonds[]`、`anchors[]`；写 `ibond_identify_status.txt`。

**不负责：** 力计算、写 `d1dnfx`。

---

### Step 2 — relative displacement（每步，每条 Bond）

```c
Vec3 u_a = GetAnchorDisplacement(anchor, cpucore);
Vec3 u_s = GetSphereDisplacement(sphere, cpuuser);
Vec3 du  = u_s - u_a;   /* 相对位移；法向分量 Δu_n = du · n */
```

Level-0：`GetAnchorDisplacement` 读 `d1dncx/y/z[node_id]` 减初始坐标得位移，或直接用当前与初始之差。

---

### Step 3 — normal spring（每步，每条 Bond）

Level-0 仅法向：

```
Δu_n = (du · n)
F_n  = Kn * Δu_n
f_fem = -F_n * n        /* 或按符号约定：拉力为正/负与论文式 3-1 一致 */
f_dem = -f_fem
```

切向 `Kt`、断裂准则：**Level-0 不实现**，留 Issue005/007。

---

### Step 4 — apply_force（每步）

**mock 模式（Level-0）：**

- `d1dnfx[fem_node_id] += fem_fx`（`y`/`z` 同理）
- `dem` 侧：`printf` 或写 `ibond_force_log.csv`
- 调用 `ibond_check_action_reaction()`：` |f_fem + f_dem| < tol`

**real 模式（Level-3 起）：**

- FEM 同 mock；DEM 写入 `d1dnfx[dem_node_id]`。

---

## 6. 验证 Case（Level-0 冻结）

四组 Case，可在 `ibond_verify_case` 或独立 inp/脚本切换。

| Case | 设置 | 预期 |
|------|------|------|
| **A** | 球位移 +1 mm（沿法向），节点固定 | `Fn ≈ Kn × 1 mm`；`f_fem + f_dem ≈ 0` |
| **B** | 节点位移 +1 mm（沿法向），球固定 | 与 Case A **相同** `Fn`（验证相对位移） |
| **C** | 球心与 Anchor 距离 **>** `rcut` | `nibond = 0`，无力 |
| **D** | 距离 **<** `rcut` | `nibond = 1`，识别日志可查 |

### 6.1 通过标准（Level-0 整体）

1. Case D：`nibond = 1`，`BondPair` 中 `node_id` 与手选界面节点一致。  
2. Case C：`nibond = 0`。  
3. Case A/B：`|Fn - Kn·Δu| / |Kn·Δu| < 1%`（或绝对容差 `1e-6 N` 量级，待单位确认）。  
4. 作用-反作用：`|f_fem + f_dem| < tol` 对每条 Bond 成立。  
5. Case A 与 B 的 `Fn` 相差相对误差 < 1%。

### 6.2 论文可出图

- 横轴： imposed Δu（mm）  
- 纵轴：Bond 法向力 Fn（N）  
- 理论直线：`Fn = Kn · Δu`  
- Case A、B 数据点应重合

---

## 7. 升级路线（Roadmap）

| Level | InterfaceBond 能力 | 状态 | 论文对应 |
|-------|-------------------|------|----------|
| **0** | Node Anchor ↔ Mock Sphere（法向弹簧） | **Completed**（2026-07-07，见 `Verification/InterfaceBond_Level0_Verification.md`） | 算法最小验证 |
| **1** | **Bond Management Framework**（`BondManager` + `BondTable`） | **Completed** | M3；见 `Verification/InterfaceBond_Level1_Verification.md` |
| **2** | **Interface Representation**（R2: Face Centroid 为第一实现） | **Next** | M4；见 `Design/InterfaceBond_Level2.md` |
| **3** | Interface Representation（R3: SPH Representative） | Pending | 未来 |
| **4** | Real DEM Coupling（`Particle` real） | Pending | M5 |

演进原则：**只扩展 `identify()` 与 `get_anchor_displacement()`**；`compute_force()` 接口保持不变。

**Level-2 定位说明：** M4 研究 **Interface Representation**（FEM 界面如何表示），面质心仅为 R2 实现；M4-A 先算 `FaceForce`，M4-B 再做形函数分配 \(\mathbf F_{node,i}=N_i\mathbf F_{face}\)。

---

## 8. 编码顺序与分步验证（设计冻结后）

禁止跳步；**每完成一个模块立即做该层最小验证**，不要等全部写完再统一调试。

| Step | 文件 | 内容 | 完成即验证 |
|------|------|------|------------|
| 1 | `InterfaceBond/ibond_types.h` | 类型与 API 声明 | 编译通过 |
| 2 | `Cpuuser.h` | Bond 表指针字段；`#include "InterfaceBond/ibond_types.h"` | 编译通过 |
| 3 | `InterfaceBond/ibond_init.c` | `ibond_identify()` | **Case C/D**：`nibond` 0/1 |
| 4 | `InterfaceBond/ibond_kinematics.c` | `GetRelativeDisplacement` | Case A/B 下手算 Δu |
| 5 | `InterfaceBond/ibond_force.c` | `ibond_compute_force()` | `Fn=Kn·Δu`，作用-反作用 |
| 6 | `InterfaceBond/ibond_apply.c` | `ibond_apply_force()` mock 策略 | `d1dnfx` 写入 + dem 日志 |
| 7 | `User_solve.c` | 薄调度 | 端到端 Case A/B |
| 8 | `user_to_MultiFracS.c` | 按需 | 与主程序积分一致 |
| 9 | 最小 inp + Case 开关 | `ibond_verify_case` | 四 Case 全部通过 |

**策略模式：** Mock ↔ Real DEM 仅改 `ibond_apply.c`；`ibond_force.c` **一行不改**。

---

## 9. 设计原则（Design Principles）

1. **几何识别与力学计算分离**  
   `identify()` 只建立 Bond 表，不算力、不写 `cpucore`。

2. **力学计算与数据写回分离**  
   `compute_force()` 只产出 `BondForce`；`apply_force()` 负责写入 `d1dnfx/y/z` 或日志。

3. **BondAnchor 抽象 FEM 端**  
   Level-0 为节点；后续可换面质心或 SPH，**不修改** `compute_bond_force()` 签名。

4. **MockSphere 仅用于算法验证**  
   不参与主程序 DEM 求解，不注册 `CPUCORE`；Level-3 用同一 `BondPair` 结构换 `dem_node_id` 即可。

5. **相对位移是唯一运动学输入**  
   禁止在力计算中直接写死「只读节点」或「只读球」；统一经 `GetRelativeDisplacement()`。

6. **作用-反作用恒成立**  
   每条 Bond 维护 `femForce` 与 `demForce = -femForce`；mock 阶段也强制检查。

7. **由简入繁，一次只引入一个未知量**  
   Level-0 不引入形函数分配、面积、断裂；避免无法区分「键算法错」还是「力分配错」。

---

## 10. 待导师确认（不阻塞 Level-0 mock）

| 问题 | 影响 |
|------|------|
| 法向力符号约定（拉为正还是压为正） | 与论文式 3-1 一致 |
| Kn 单位（N/m）与 2D 平面应力下是否乘等效厚度 | Case A/B 手算核对 |
| Level-2 起界面法向 `n` 的定义方式 | Face Centroid 阶段 |

---

## 11. 设计决策（Design Decisions）

记录「为何这样选」，便于组会答辩与论文方法章引用。升级 Level 时新增决策行，**不删除**旧决策。

| ID | 决策 | 原因 |
|----|------|------|
| **D001** | Level-0 使用 `BondAnchor(NODE)`，不用面质心/SPH | 实现最简单；1 节点 + 1 球可直接手算 `Kn·Δu`；避免与形函数分配耦合 |
| **D002** | `MockSphere` 不注册 `CPUCORE` | 本阶段只验证 InterfaceBond 算法，不验证主程序 DEM 生成 |
| **D003** | `ibond_compute_force()` 不直接写 `cpucore` | 力学与 MultiFracS 平台解耦；便于单测与论文公式对照 |
| **D004** | `ibond_apply_force()` 负责平台适配（mock 日志 / real 写节点） | 策略模式：Level-3 只改 apply，不改 compute |
| **D005** | `BondPair` + `BondAnchor[]` 为唯一建键表 | 替代 Issue002 草案中的 `i1ibsphid` / `i1ibdnid` 扫描表；旧字段迁移后废弃 |
| **D006** | 类型定义置于 `InterfaceBond/ibond_types.h`，`Cpuuser.h` 仅 include | InterfaceBond 可独立维护；避免 Cpuuser 与算法头文件循环依赖 |
| **D007** | `ibond_apply.c` 独立于 `User_solve.c` | Mock/Real 切换边界清晰，调度层保持薄 |

**答辩示例：**「为何不用面质心？」→ 见 **D001**；Level-2 升级为 Face Centroid，不推翻力学层。

---

## 12. 接口稳定性声明（API Stability）

**Level-0 冻结（v1.1）后，以下接口与类型原则上不再修改签名或语义：**

| 稳定 API / 类型 | 说明 |
|-----------------|------|
| `ibond_identify()` | 输入 cpucore/cpuuser，输出 Bond 表 |
| `ibond_compute_force()` | 输入 Bond + 位移，输出 `BondForce` |
| `ibond_apply_force()` | 输入 `BondForce`，写平台或日志 |
| `BondAnchor` | 字段可扩展（预留 `shape_n`），已有字段语义不变 |
| `BondPair` | 建键表行 |
| `BondForce` | `fem` / `dem` 双端力 |
| `ibond_relative_disp()` 族 | 运动学入口 |

**允许随 Level 升级而修改的仅限：**

- `ibond_identify()` 的**内部实现**（Node → Face → SPH）
- `ibond_get_anchor_displacement()` 的**内部实现**
- `ibond_apply_force()` 的**内部分支**（mock → real DEM），**不改变函数签名**

**禁止：** 因 Level-2/3 引入 Face Centroid、SPH、Real DEM 而修改 `ibond_compute_force()` 的输入输出契约。

违反稳定性时须：先更新本文档版本号 → 记录新 Design Decision → 再改代码。

---

## 13. 实现阶段准入

| 检查项 | 状态 |
|--------|------|
| 验证目标明确（InterfaceBond，非全平台） | 通过 |
| Level 0–4 路线清晰 | 通过 |
| BondAnchor / BondPair / BondForce 抽象 | 通过 |
| Mock / Real 解耦（apply 策略） | 通过 |
| identify / force / apply 分层 | 通过 |
| Design Decisions + API Stability | 通过（v1.1） |

**结论：可进入实现阶段。** 总体架构不再调整；按第 8 节分步编码并分步验证。

---

*文档结束。变更接口或稳定 API 时，须先修订本文档版本号，并更新第 11、12 节。*
