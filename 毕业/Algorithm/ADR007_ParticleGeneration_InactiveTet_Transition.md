# ADR007 — Particle Generation, Inactive Tet, Transition Gate

**类型：** Architecture Decision Record  
**状态：** Partial Decision（Inactive Tet 暂定；Generation 开放；Transition 非架构默认）  
**日期：** 2026-07-14  
**Canonical：** `毕业/Algorithm/ADR007_ParticleGeneration_InactiveTet_Transition.md`  
**镜像：** `毕业/MasterThesis/03_Development/Design/ADR007_ParticleGeneration_InactiveTet_Transition.md`  

**关联：** D010；ADR002；ADR003（方案 B 暂定）  

**写作红线：** 本 ADR **不冻结** 标定数值（如 bond gap 倍数 \(\alpha\)、粒径比 \(\lambda\)、刚度比 \(\kappa\)）。此类参数见校准文档，属 Calibration，非 Architecture。

---

## Priority Ranking（本 ADR 内部）

| 优先级 | 议题 | 性质 |
|--------|------|------|
| **P0** | Inactive Tet 生命周期 | **架构决策（数据结构）** |
| **P1** | Particle Generation Strategy | **架构开放（两 Option，待定）** |
| **P2** | Transition Layer | **非架构默认**；仅验证失败时再评估 |

---

## 1. Inactive Tet（P0）— 暂定 Decision

### Context

DEM 区填满球后，对应四面体是否删除决定：Host 查询、Region/Material、VTK、以后 SDF/CAD 扩展成本。

### Options

| ID | 做法 |
|----|------|
| I0 | 删除 DEM 区 Tet；只留颗粒；Host/材料另建结构 |
| **I1** | **保留 Tet：Geometry + Region + Material + Host Query；Solver 跳过力学** |
| I2 | 瘦身：只留包围信息/界面面片，内部 tet 表压缩 |

### Decision（Provisional）

**采用 I1。**

| 保留 | 不参与 |
|------|--------|
| 节点坐标与 Tet 连接 | 应变/应力/内力 |
| `tet_region` / material id | 显式 FEM 积分贡献 |
| point-in-tet / Host Tet 查询 | — |
| VTK / 分区着色输出 | — |

**Inactive 语义：** `active` 标志为 false → FEM 循环 **skip**；Scene 中对象仍在。

### Rejected（暂）

- **I0：** 毁掉 Host Query 与可视化统一性，后续重建成本高。  
- **I2：** 可作内存优化 v2；v1 不必要。

### Open（实现时再钉）

- inactive 节点是否仍进全局质量集总 / 是否与 Proxy 双计——属质量规则（Calibration/质量 ADR），此处只保证 Tet **存在且可查**。

---

## 2. Particle Generation Strategy（P1）— Decision 未冻结

### Context

真正问题是：**Particle 如何生成**，不是“必须绑死某种 tet 填法”。  
即使用 SDF / CAD Region 取代 tet 分区，Options 语义仍成立。

### Options

| ID | 策略 |
|----|------|
| **G1** | 先在整个 **DEM Region**（区域掩码 / SDF / CAD 体）内生成随机颗粒场，再按 point-in-tet 或 region query 归属、裁剪、分类。 |
| **G2** | 每个 **inactive tet**（或子胞）内局部生成颗粒，再拼成整个 DEM Region。 |

### 后果差异（架构层，非标定）

| | G1 | G2 |
|--|----|----|
| 织构 | 区域尺度连续随机织构 | 可能出现 tet 边界处织构间断 |
| 与宿主关系 | 球后贴 Host；允许多球落在一 tet 几何内 | 生成 naturally per-tet |
| 无 tet 时 | 直接换成 Region/SDF 生成 | 需另定“子胞” |

### Decision

**未定。** 保留为 Open Issue #GEN-1。  
选定前禁止在实现里写死唯一路径而不留接口。

### 相关原则（可记，非数值冻结）

- DEM Region 采用 **随机 Packing**（原则；算法细节待 G1/G2 选定后另述）。  
- Bond：**Radius-based**；阈值 **Need calibration**。  
- FEM 与 DEM **允许非匹配离散**（原则）。

---

## 3. Transition Layer（P2）— 非架构默认

### Context

Ghost 文献常见“一层鬼粒”，多因其将耦合变成 **DE–DE 近邻**且缺少你们的 **Proxy Mapping（形函数驱动 + 力回传）**。  
本框架已有 Proxy/CONSTRAINED Mapping，**不能**默认照搬“必须过渡层”为架构前提。

### Architecture Stance

**默认：不设 Transition Layer 为必需子系统。**

### Open Issue（验证门闩）

**Need Transition Layer?**  

仅当下列验证 **无法满足** 时再升格为设计选项（届时新开 ADR 或修订本文）：

1. 波反射 / 界面透过无法通过标定与分辨率调节达标；或  
2. Ghost Force / 界面力残差无法接受。

在此之前：Transition = **优化策略候选**，不是 Architecture Freeze 项。

---

## 4. Explicitly Out of Scope（禁止写入本 ADR 为 Decision）

| 项 | 原因 |
|----|------|
| \(\alpha\)、bond gap 具体倍数 | Calibration |
| \(\lambda=h/(2R)\)、1:3 / 1:5 | Calibration / 算例参数 |
| \(\kappa=k_n/k_t\) | Calibration |
| Packing 用 FCC 或随机的实验对比表数值 | Verification / 论文 |

可在 `Calibration_Parameters.md` 写“建议试算范围”，**不得**升格为 Architecture Decision。

---

## 5. Next Actions

1. 实现/设计数据结构时按 **I1** 预留 `tet_active`（或等价）标志。  
2. Preprocess 生成接口同时保留 **G1/G2** 可切换，直到 GEN-1 拍板。  
3. Transition 不进模块表；验证清单加波反射与 Ghost Force 门槛。

---

*ADR007 | 2026-07-14*
