# ADR026 — Geometry & Mesh Source Principle (Formal Verification Cases)

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted — Frozen**（2026-08-04；用户确认“先定规则，再迁悬臂”）  
**性质：** **Verification / Architecture** 原则；适用于全体正式验证算例，不仅限于悬臂  
**路径：** `Prototype/docs/ADR026_Geometry_Mesh_Source_Principle.md`  
**逻辑依赖：** ADR010（Continuous Domain）→ **ADR024**（Geometry / Particle Separation）→ 本 ADR  
**实现依赖：** 既存 `mesh_import_gmsh`；不算例迁移门控（迁移另开执行令）

---

## 0. One-sentence freeze

> **正式 Verification Cases：几何与 FEM 网格一律由 Gmsh 生成，经统一 `mesh_import_gmsh` 导入；Driver 不建网。DEM 预分区条带仍由 Mask/Clip 参数控制，不写入 `.geo` 作为标定自由度。**

---

## 1. Context

### 1.1 已有约定（ADR024）

| 层 | 来源 |
|----|------|
| Continuous geometry | Mesh（Gmsh / mesh reader） |
| Discrete particles | Sphere generator + Clip（非 BC 默认补球） |

ADR024 已把 **连续体** 与 **颗粒生成** 解耦，但尚未规定：

1. **正式验证算例** 是否允许驱动内 `build_mesh` 作为主结果来源；  
2. **边界条件** 应以 Physical Group 为准还是几何阈值（`x==0` 等）；  
3. **DEM Fracture Zone（条带）** 是否应用几何实体建模。

### 1.2 动机

- Prototype 已进入 **架构冻结 + 验证闭环** 阶段；多入口长期并存会破坏可追溯性与论文叙述。  
- BR2 等正式路径已使用 `gmsh/.../*.msh`；悬臂 C0–C2A 为历史/自用内建网格，应 **定级降格**，不升格成正式范式。  
- 先冻结入口原则，再迁移悬臂，避免“先迁算例、后改规则”产生双标准。

### 1.3 Non-goals

- 本 ADR **不**完成悬臂 Gmsh 迁移（需另发执行令）。  
- **不**删除 `build_mesh` 源码。  
- **不**将 DEM 球体生成放入 Gmsh。  
- **不**强制将 `BAND_HALF` / DEM strip 固化为 `.geo` 实体（见 §3.3）。  
- **不**改写 ADR025 共生策略正文；加载律仍属 ADR015/016。

---

## 2. Decision — Geometry & Mesh Source Principle

### 2.1 Normative text（可引用进论文）

> **Geometry & Mesh Source Principle**
>
> 对于 Prototype **正式验证算例（Verification Cases）**，几何模型与有限元网格均由 **Gmsh** 生成，并通过统一的 **`mesh_import_gmsh`** 导入。驱动程序仅负责载荷施加、边界条件施加（经 Physical Group 映射）与求解流程，**不承担几何建模职责**。
>
> 代码内构建网格（如 `build_mesh`）**仅**保留用于 Prototype 开发、单元自测、历史回归与演进前对照，**不得**作为正式验证结论 / 论文主算例图件 / 已冻结 VERIF 主结果表的 **数据来源**。

### 2.2 Scope of “正式验证算例”

| 算例类型 | Mesh 来源 | 结论可否进论文主节 |
|----------|-----------|-------------------|
| 新正式 VERIF / 答辩主线算例 | **必须** Gmsh + `mesh_import_gmsh` | Yes |
| BR2 / 巴西系已 Gmsh 路径 | 保持 Gmsh | Yes |
| C0/C1/C2A 悬臂（代码 `build_mesh`） | 历史 / Prototype 开发包 | 方法章可写；**迁移前不升格为正式网格式样** |
| 单测 / 临时 driver | 可用 `build_mesh` | No |

### 2.3 三层职责（frozen）

```text
Gmsh
────────────
Geometry
Mesh
Boundary Physical Groups

        │
        ▼
Importer  (mesh_import_gmsh)
────────────
Nodes / Tets
Boundary node IDs via Physical Groups

        │
        ▼
Prototype pipeline
────────────
Geometry Extractor
Mask / Clip  (DEM zone width, IFACE, …)
Sphere pack
Proxy / Bond
Calibration
Loading + Solve
```

| 层 | 负责 | 不负责 |
|----|------|--------|
| **Gmsh** | 连续体几何、FEM 网格、边界命名分组 | DEM 球、Proxy、kn 标定 |
| **Importer** | 读入网格与 boundary ID | 载荷律、共生算法 |
| **Prototype** | Mask、Clip、耦合、标定、驱动流程 | 任意手绘长梁 body mesh |

---

## 3. Boundary conditions — Physical Groups preferred

### 3.1 Normative

正式 Verification Cases **禁止**以“硬编码几何阈值”作为 **唯一/规范** BC 语义，例如在驱动中写死：

```text
x == 0   → fixed
x == L   → tip load
```

作为长期接口（实现中可临时双通道做迁移校验）。

### 3.2 Recommended Physical Group names（模板）

| Physical Group | 用途 |
|----------------|------|
| `SPECIMEN`（或 specimen volume ids） | 连续体试样体 |
| `FIXED_END` | 固定端结点/面 |
| `TIP_LOAD`（或 `LOAD_FACE`） | 自由端载荷面 |
| （可选）`DEM_STRIP_HINT` | **预留**几何提示；**不**作为当前标定主接口 |

网格加密、尺寸改写、维数扩展时，**Driver 不改判据**，只换 `.msh`。

### 3.3 DEM Fracture Zone — 暂不进 Gmsh

标定与 C1/C0 证据表明：条带半宽是 **主导标定参数**（Prototype v1 冻结 `BAND_HALF`），宜与 continuum 几何解耦。

| 项 | 来源 |
|----|------|
| 梁/试样外形 + FEM mesh | **Gmsh** |
| DEM 条带 / Fracture Zone 宽度 | **Mask（`BAND_HALF` 等）+ Clip** |
| 变更条带做 screen/fine | 只调 Mask 参数，**不重画 `.geo`** |

若未来研究“几何定义的材料分区裂纹路径”，可 **另开 ADR/执行令** 启用 `DEM_STRIP_HINT`；**不**回溯修改本 ADR 的当前默认。

---

## 4. Pipeline when cantilever is migrated（informational）

迁移目标形态（**本 ADR 不实施**）：

```text
cantilever.geo
      │
      ▼
cantilever.msh
      │
      ▼
mesh_import_gmsh()
      │
      ▼
Geometry Extractor
      │
      ▼
Mask / DEM Strip   ← BAND_HALF calibration
      │
      ▼
Sphere → Proxy → Bond → BC(Physical Groups) → Solve
```

与 BR2 **共用同一前处理链**；仅 BC/载荷与 mask 参数不同。

### 4.1 Migration checklist

1. [x] `gmsh/cantilever/cantilever.geo` + `cantilever.msh`（SPECIMEN=1, FIXED_END=10, TIP_LOAD=11）
2. [x] C0/C1/C2A + Calib_C0：`mesh_import_gmsh_with_bc`；BC Physical Group
3. [x] Mask / `BAND_HALF` 仍为标定自由度（不进 `.geo`）
4. [ ] 重跑 C0/C1/C2A 与历史包对照（执行后填入 Result）
5. [x] VERIF 正式网格式样 = ADR026 Gmsh

---

## 5. Relation to other ADRs / VERIF

| Document | Relation |
|----------|----------|
| **ADR024** | Parent：连续体 vs 颗粒分离；本 ADR 把 **正式验证入口** 钉死为 Gmsh |
| **ADR010** | 连续域表示不因本原则改变 |
| **ADR025** | 共生策略不变；本 ADR 只定网格来源与职责 |
| **VERIF_Cantilever_…** | 正式路径：`gmsh/cantilever` + importer；旧 `build_mesh` 结果 = 历史 |
| BR2 / `mesh_import_gmsh` | 已符合本原则的示例路径 |

---

## 6. Status & next action

| Item | Status |
|------|--------|
| Geometry & Mesh Source Principle | **Frozen (this ADR)** |
| Formal continuum = Gmsh | **Yes** |
| **Baseline V1 (Overlay)** | **Frozen research closed** — 附加刚度 / BAND / `C0_VERIFIED`；见 VERIF 悬臂链 |
| **Baseline V2 (Pre-partition)** | **Phase 2** — Architecture PASS / Physics Reset；验证身份 **`Bridge_VERIFIED`**；规范见 **`VERIF_Baseline_V2_Equivalent_Bridge.md`** |
| Overlay solid mesh | pure FEM ruler only：`cantilever_solid_overlay.msh` |
| Gap FEM mesh | formal V2 continuum：`cantilever.msh`（LEFT\|GAP\|RIGHT，无 DEM Physical） |

**职责：** Gmsh 只挖空；Prototype 填 DEM（你确认的方案）。

**Paths：** `gmsh/cantilever/cantilever.geo` · gap `.msh` · solid overlay · `include/cantilever_mesh.h`  

---

## 7. Change log

| Date | Note |
|------|------|
| 2026-08-04 | Accepted：先定规则再迁悬臂；DEM strip 暂不进 Gmsh；Physical Group BC 模板 |
| 2026-08-04 | Exec：悬臂 driver 迁 Gmsh + Physical Group BC；M1 Implementation Complete |
| 2026-08-04 | M2：C0/C1/C2A 全门禁 PASS；对照见 `Result/Gmsh_Migration_M2_compare.txt` |
| 2026-08-05 | Baseline V2 pre-partition：geo 挖孔、无 DEM Physical；C0 增加 tet/sph 门禁 |
| 2026-08-05 | 分轨：V1 Overlay 冻结；V2 = Phase 2 + `VERIF_Baseline_V2_Equivalent_Bridge`（`Bridge_VERIFIED`） |
