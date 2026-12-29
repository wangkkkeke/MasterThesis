# ADR003 — DEM Discretization Options（DEM 区离散化方案）

**类型：** Architecture Decision Record  
**状态：** Provisional（Decision 可改；Option 分析冻结保留）  
**日期：** 2026-07-14  
**Canonical：** `毕业/Algorithm/ADR003_DEM_Discretization.md`  
**论文侧镜像：** `毕业/MasterThesis/03_Development/Design/ADR003_DEM_Discretization.md`  
**关联：** D010；ADR002（全域/代理球架构）；`Canonical_Alignment.md`

本 ADR **不删除** 三方案的文献与优劣分析。若导师改变意向，只改 §Decision，分析节保留。

术语：Proxy ≡ CONSTRAINED；Free ≡ FREE。

---

## Context

在 FEM–DEM 共生框架下讨论：

- FEM 区：倾向一 tet 一 CONSTRAINED particle。  
- DEM / 开裂区：是否采用局部自动颗粒填充（一 tet 几何范围内可对应多个 FREE particles）。

需在裂纹分辨率、效率与界面难度之间做可追溯的选型记录。

---

## Option A — 全域一 tet 一球

**定义：** 整个求解域每个（或几乎每个）四面体对应一颗球；再按区域分为 Proxy / Free。

### 文献依据

- Ghost / 代理球贴 FE、用插值驱动（Chen et al., ghost particle-based coupling, *Finite Elements in Analysis and Design*, 2016）：界面侧多为**一层/稀疏**代理球，与“一单元一代表球”同族。  
- 课题建议书**共生**：界面 FE 布置虚拟 DEM 颗粒（非必须全域密填多球）。  
- Algorithm `Prototype_v0.1` / Case03：全域规则布球 + Host Tet 继承（已实现的一球级嵌入基线）。  
- 自适应转化允许“一 tet → **单个**球”（附件4，亦可一簇，见 Option B）。

### 优点

- 实现简单：生成、Mapping、邻域尺度一致。  
- 界面 Proxy–Free 键自然、粒径匹配好。  
- 球数 ≈ tet 数，接触规模可控。

### 缺点

- 裂纹分辨率被 **tet 尺寸绑死**；细裂纹需整体加密网格。  
- DEM 区无法独立加密；对 BPM 细观破裂的表现弱于密填 BPM。

---

## Option B — FEM 区一 tet 一球 + DEM 区局部颗粒填充

**定义：**

- FEM（远场 / active Tet）：一 tet → 一 CONSTRAINED（Proxy）。  
- DEM / 开裂区（inactive Tet）：对该**子域体积**做自动填充（规则格 / FCC / 随机四步等），允许单位体积多球，未必与原 tet 一一对应。

### 文献依据

- **BPM**：破裂区以颗粒集合体填充并建键（Potyondy & Cundall 2004；Itasca BPM）——开裂区需**体积性填充**。  
- **局部并发 FEM–DEM**：仅在强变形/破碎区用 DEM，远场 FEM（如 DEM–FEM + Arlequin 冲击吸能类工作）——不必全域密填。  
- **开题 [A22/A25]**：批评全域共生远场无效接触检索；支持预分区缩小 DEM 范围。  
- **附件4 自适应转化**：一 tet → **单个球或球形集合体**；质量均分、速度节点插值、键由 E,G 标定——明确支持一 tet 多球。  
- **建议书随机填充**：目标空间规则格 → 无重力扰动 → 阻尼停住。  
- **Non-matching / 粗–细**：桥接域、鬼球、球–面接触、粗粒化 [A33] 均允许 FE 尺度与 DEM 粒径不同；组内郑雨辰 **一单元填多固体粒子再力回节点**（FDEM–SPH）为“一单元多粒子”旁证。  
- **界面**：代理/鬼球 + 球–球 可在尺度不等时传力（Chen；建议书共生），不必先上完整 Arlequin。

### 优点

- DEM 区裂纹分辨率可独立于 FEM 网格。  
- 远场效率接近局部共生叙事；球数集中在开裂区。  
- 与导师“开裂区填满、FEM 区球由 tet 控制”图景一致。

### 缺点

- 实现较复杂：两套密度/packing、界面粒径比、建键半径、质量守恒。  
- 界面疏–密衔接易漏键/漏接触；Ghost Force、刚度与时间步标定负担更大。

---

## Option C — 全域颗粒填充

**定义：** 整个构件密填 DEM 球（规则/随机）；FEM 区球标为 Proxy，开裂区为 Free；或几乎全域 Free + 仅薄层 Proxy。

### 文献依据

- 全域 Pure DEM / BPM：构件整体由颗粒构成。  
- 全域共生 / 重叠域方案：FEM 与 DEM 可在大范围共存，远场仍可能保留大量颗粒检索（开题以此为**对照**并批评冗余 [A25]）。  
- Algorithm ADR002 强调全域**嵌入**思想；但“全域密填”是同一嵌入哲学下的**最高密度极端**，与“全域一 tet 一球”密度不同。

### 优点

- 统一 packing，分类逻辑简单；界面处若粒径均一则键拓扑自然。  
- 裂纹分辨率高（若全域用细粒径）。  
- 适合作为效能/力学上界对照（开题“全域共生参照”）。

### 缺点

- 远场大量无效球与邻域 → 计算效率差（文献与开题已指出）。  
- 实现体量大；与“局部共生降本”论文叙事冲突。

---

## Comparison Snapshot（推导性汇总）

| 维度 | A | B | C |
|------|---|---|---|
| 实现复杂度 | 低 | 中高 | 中（体量大） |
| 计算效率 | 高 | 高–可控 | 低 |
| 裂纹分辨率 | 弱（绑 tet） | 强（DEM 可独立细） | 强但全局浪费 |
| 界面难度 | 低 | 高（疏–密） | 低–中（均一粒径时） |

表中相对排序为基于 §Option 文献点的**工程推断**，非某篇论文的直接三方实验。

---

## Decision（暂定，可改）

**暂定：Option B。**

理由（推导，可随导师意见改写 Decision）：

1. 文献支持开裂区体积填充与远场可粗；  
2. 附件4 已允许一 tet → 球集合；  
3. 对齐导师“开裂区填满 + FEM 侧 tet 控球”；  
4. 相对 C 避免远场冗余，相对 A 保留 DEM 分辨率扩展空间。

**若导师裁定改回“一律一 tet 一球”：** 将本 §Decision 改为 **Option A**，上文 Option 分析**不得删改**。

---

## Open Issues

1. **界面粒径比** \(R_{\mathrm{Proxy}} / R_{\mathrm{Free}}\) 允许范围；建键截断 `rcut` 如何跨疏–密层定义。  
2. **质量 / 动量**：DEM 区多球质量之和与原 tet（或材料密度×体积）如何一致；Proxy 球质量是否参与惯性。  
3. **Host 归属**：多 Free 球落在 inactive tet 几何内时，是否仍记录 host tet，抑或仅区域 mask。  
4. **Packing 算法选型**（规则格 / FCC / 建议书随机四步）及与 Case03 规则布球验证的兼容路径。  
5. **对照算例义务**：是否固定保留 A（基线）与 C（效能上界）各一档，即使主路径为 B。  
6. **与 ADR002 措辞**：ADR002 写“全域生成”；B 为“全域可有 Proxy 嵌入 + DEM 子域加密填充”——需在 Generation Strategy 中写清“全域一层级 Proxy vs DEM 局部加密”以免误解为必须密填全域。

---

## Related Documents

| 文档 | 关系 |
|------|------|
| `ADR002_GlobalSphereEmbedding.md` | 全域嵌入与 Proxy 运动学 |
| `AlgorithmSpecification_v1.0.md` | 算法输入含 Sphere Radius / Region Mask |
| `Constraint_Particle_Generation_Strategy.md`（MasterThesis） | 生成策略；应按本 ADR Decision 修订表述 |
| 附件4 技术建议书 | 随机填充；转化一 tet→球/球簇 |
| 开题 A22/A25 | 局部 vs 全域效能 |

---

*ADR003 | 2026-07-14 | Decision = B (provisional)*
