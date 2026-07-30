# ADR009 — Global Sphere Embedding（历史记录）

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Superseded**  
**日期：** 2026-07-23（原文）；Superseded 2026-07-23  
**路径：** `Prototype/docs/ADR009_GlobalSphereEmbedding.md`

**取代关系：** 本文件由下列 ADR 拆分取代，**勿再作为设计依据**：

| 原混责内容 | 现归属 |
|------------|--------|
| 全域布球 / Mesh / Zone / 连续体定义 | **ADR010** Continuous Domain |
| Sphere Proxy/Free 身份 | **ADR011** Sphere Identity Initialization |
| PP/PF/FF、Wall、相互作用允许集 | **ADR012** Interaction Policy |
| Solver SYNC / Mapping | **ADR005**（未变） |

**废止原因：** 将 `Region → Mode` 写成身份定律，把 Input（连续体定义）与 Initialization（身份生成）混在同一决策中。

**索引：** 见 `ADR_INDEX.md`。

---

> 以下为 **Superseded 原文**（只读归档，不指导实现）。

---

# ADR009 — Global Sphere Embedding（架构迁移）【原文】

**原状态：** Proposed（已作废）  
**原日期：** 2026-07-23

**前置事实：** Architecture Audit（2026-07-23）确认当前实现是  
**Strip Sphere Embedding**（`gen_strip_spheres` + Host miss→Free），  
不是导师语义下的 **Global Sphere Embedding**。

**冻结约束（迁移完成前仍有效）：**  
不改动 SYNC 时序、`kn`/`kt`、packing 间距、wall 半角、`dt` 的数值冻结；  
本 ADR 只定义身份逻辑与拓扑职责，不改物理标定。

---

## 一句话决策

Sphere 覆盖整个几何域；身份由 **Region（裂纹区 / 非裂纹区）** 决定；  
Host Search 只为 Proxy 建立 FEM 插值，**不得再作为 Free 的判据**。

---

## 现状（As-Is）vs 目标（To-Be）

| 项 | As-Is（Strip） | To-Be（Global） |
|----|----------------|-----------------|
| 球域 | `|x| ≤ SPH_X_HALF` | 整个圆盘（几何域内） |
| Free 判据 | Host miss | `Region == Crack/DEM` |
| Proxy 判据 | Host hit（落在 FEM tet） | `Region == FEM` 且 Host 成功 |
| FEM 区球 | 仅条带缓冲边缘 | FEM 区全域 Proxy |
| DEM 网格 | Physical ID=2 **跳过**（空洞） | Physical ID=2 **导入**为 `REGION_DEM` |
| 身份驱动 | Host Search → Mode | Region → Mode；Host 附属 Proxy |

```
As-Is:
  gen_strip → host? → YES→Proxy / NO→Free

To-Be:
  gen_disk  → region?
              ├─ FEM   → Proxy（必须 Host 成功，否则 FAIL）
              └─ Crack → Free（Host 可指向 DEM tet，或允许无 FEM 插值）
```

---

## 七个架构问题（本 ADR 的正式回答）

### Q1. Sphere 是否覆盖整个几何域？

**决策：是。**

- 生成域 = 试样几何（巴西盘：`x²+y² ≤ (Rd−R)²`，厚度/平面约定不变）。
- 废除耦合路径上以 `SPH_X_HALF` 裁剪的 `gen_strip_spheres` 作为主生成器。
- 允许保留 strip 生成器仅作 **legacy / 回归对照**，不得作为 Global 主路径。

### Q2. Free 的判据是什么？（Region 还是 Host miss）

**决策：Region（裂纹区）。禁止 Host miss → Free。**

正式规则：

| 条件 | `motion_mode` |
|------|----------------|
| `sphere_region == REGION_FEM` | `MOTION_PROXY` |
| `sphere_region == REGION_DEM`（裂纹区） | `MOTION_FREE` |
| Host miss 且目标为 Proxy | **硬失败**（不得静默降级为 Free） |
| Host miss 且目标为 Free | 允许仅当 Crack 区策略明确允许；默认 Crack 区球应落入 `REGION_DEM` tet |

含义：全域有 tet 时，**不再存在“靠 miss 变 Free”的后门**；否则无法产生 Free。

### Q3. Proxy 是否覆盖整个 FEM 区？

**决策：是。**

- 凡中心落在 `REGION_FEM` tet 的球均为 Proxy。
- Proxy 数应随 FEM 体积与间距缩放，而不是条带边缘的 O(10¹) 量级。

### Q4. Proxy 是否参与 PP Bond？

**决策：不创建有效 PP Bond（Proxy–Proxy）。**

- Bond 拓扑允许搜索到 PP 邻接，但 **不激活 / 不赋 kn**（或创建后立即 inactive）。
- 允许并保留：
  - **FF**（Free–Free）：裂纹带 DEM 本构
  - **PF**（Proxy–Free）：界面传力（InterfaceBond 语义）
- 理由：FEM 区变形已由连续体承担；PP 弹簧会与 FEM 刚度并联，造成双计。

### Q5. Proxy 是否参与 Wall Contact？

**决策：否。**

- `wall_contact_apply_to_dem` 继续 **仅 `MOTION_FREE`**。
- Proxy 不与解析墙直接接触；FEM 侧载荷仍走节点/`apply_to_fem`（或后续 Dirichlet 对照路径）。
- 理由：Proxy 运动学由 FEM 插值锁定；墙力打在 Proxy 上会与映射路径冲突。

### Q6. Bond 搜索是否仍采用统一 `neighbor_search`？

**决策：搜索可统一；激活策略按身份过滤。**

- 几何邻域搜索可继续用统一 `bond_search_neighbor`（实现成本低）。
- 创建/激活阶段必须执行身份门禁：
  - 保留 FF、PF
  - 拒绝有效 PP
- `bond_search_interface`（仅 PF）可作为可选优化路径，**不是**架构必需；语义以“激活门禁”为准，不以函数名为准。

### Q7. VTK 如何分别输出 All / Proxy / Free？

**决策：强制三分量输出；禁止默认只写 Free。**

| 文件（或等价字段） | 内容 |
|--------------------|------|
| `all.vtk` | 全部 Sphere + `motion_mode` |
| `proxy.vtk` | 仅 Proxy |
| `free.vtk` | 仅 Free |

- BR 应力/诊断 VTK 若只画 DEM 本构，可另写 `free_stress.vtk`，但必须在报告中标明 **Free-only**，不得称为“全域 Sphere”。
- 库路径 `vtk_write_spheres`（写全部）与审计三分量输出对齐。

---

## 网格与 Region 职责（迁移必改点）

当前：`mesh_import_gmsh` 对非 FEM Physical **跳过 tet** → 条带空洞 → Host miss → Free。

**To-Be 要求：**

1. `disk_br1` Physical ID=2（DEMStrip）**必须导入**。
2. 导入时：`tet_region = REGION_DEM`（裂纹区），不是 `REGION_FEM`。
3. FEM IDs `{1,3}` → `REGION_FEM`；Crack ID `{2}` → `REGION_DEM`。
4. Pure-FEM 对照仍可用 `{1,2,3}` 全标 `REGION_FEM`（无球或球不参与）。

`sphere_classify` 伪规则（规格，非代码）：

```
region ← tet_region[host]   # 禁止仅用原始坐标分类
if region == FEM:  mode = PROXY   (host 必须有效)
if region == DEM:  mode = FREE
```

---

## 与既有冻结块的关系

| 块 | 关系 |
|----|------|
| ADR005 / SYNC | **不变**；迁移后仍强制 SYNC |
| RN011 能量审计 | 需在 Global 下重跑关键门禁（不自动继承 Strip 结论） |
| BR2 界面连续性 | Proxy 定义变化后需重测；旧 Strip 结果标为 legacy |
| kn / packing / dt / wall 角 | 数值冻结；身份逻辑变更后再谈载荷等价 |

---

## 明确非目标（本 ADR 不做）

- 不在本 ADR 内改 `kn`、间距、SYNC 顺序、墙半角。
- 不把 “扩大 `SPH_X_HALF`” 当作 Global 实现。
- 不宣称 Strip 结果可直接外推为 Global 基准。
- 不在未 Accepted 前改 `sphere_classify` / mesh import / 生成器。

---

## 验收门禁（设计级，编码后使用）

1. `Total_spheres` 覆盖圆盘 bbox（不只 `|x|≤22.5mm`）。
2. `Proxy_count ≈ O(FEM 体积 / spacing³)`；两侧 FEM 区 `proxy.vtk` 可见铺满。
3. `Free_count` 仅落在 Crack Physical；**Host miss 数对 Proxy 为 0**。
4. 有效 Bond：仅 FF+PF；有效 PP = 0。
5. Wall DEM 接触集合与 Free 集合一致（Proxy 不入墙接触）。
6. VTK：`all/proxy/free` 三分量齐全；BR 报告不得把 Free-only 图称为全域球。

---

## 状态机

```
Proposed  →（导师/本人确认七问）→ Accepted
Accepted  →（单独“进入执行模式”）→ 编码迁移
编码迁移  → Audit 复测 → BR 系列在新身份逻辑下重建基线
```

**归档说明：本 ADR 已 Superseded，不再进入 Accepted/编码路径。**
