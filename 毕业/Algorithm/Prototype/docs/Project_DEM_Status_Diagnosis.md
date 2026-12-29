# Project DEM Status Diagnosis

**范围：** FEM–DEM Prototype 当前冻结默认物理算例 **BR2_F**（`driver_br2_fracture.c` + `ENABLE_BOUNDARY_COMPLETION=1`）  
**证据：** 源码只读 + `Result/BR2_F/` 初始 VTK / console（不改代码、不增功能）  
**日期：** 2026-07-30

---

## 1. Sphere Generation 当前实现

### 1.1 相关源码

| 角色 | 路径 |
|------|------|
| BR2_F 实际布球入口 | `driver/driver_br2_fracture.c` → `gen_global_spheres()` |
| 边界补球（可选） | `dem/dem_boundary_completion.c`（BR2_F 开启） |
| 通用规则晶格 API | `sphere/sphere_generate.c` → `sphere_generate_regular.c`（AABB 上 SC；**BR2_F 未走此路径**） |
| 盒内结构化 SC | `sphere_generate_structured_box()`（同文件；验证用，非 BR2_F） |
| RSA 随机探针 | `packing/packing_rsa.c` + `driver_br2_rsa_packing.c` / `driver_br2_dense_random.c`（**非默认 BR2_F**） |

### 1.2 数量如何确定

`gen_global_spheres(Rd, R, sp, mass)`：

- 在二维平面 `z=0` 上，以步长 `sp` 扫描整数格点 `(ix*sp, iy*sp)`；
- 保留条件：`x²+y² ≤ (Rd−R)²`；
- **N 不预先指定**，由圆盘裁剪后的格点个数决定；
- BR2_F 再叠加 Boundary Completion：`top+9`、`bot+9`。

实测（`Result/BR2_F/debug/console_p2.txt`）：

```text
spheres=311 = 晶格裁剪 ≈293 + BC 18
```

### 1.3 半径 / spacing / 坐标算法

| 量 | BR2_F 代码取值 | 含义 |
|----|----------------|------|
| `SPACING` | `0.005`（driver 宏） | 晶格中心距 |
| `R` | `0.5 * SPACING` = `0.0025` | 均匀球半径 |
| `diameter D` | `2R = SPACING` | 与中心距相等 |
| `proto_pack_spacing` | `SPACING` | 与 driver 一致 |
| `z` | 恒为 `0` | **二维圆盘层（非 3D 堆积）** |

坐标算法：二维 **Simple Cubic（SC）规则晶格**（正方形网格）+ 圆盘裁剪；再在上下加载弧附近补球。

### 1.4 是否规则晶格 / 类型

| 问题 | 结论 |
|------|------|
| 是否规则晶格 | **是** |
| 晶格类型 | **SC（简单立方/正方格）**，不是 BCC/FCC |
| spacing 来源 | driver 宏 `SPACING=0.005`（算例冻结参数） |
| spacing 与 radius | **`R = spacing/2`，即 `spacing = diameter`** |

### 1.5 实际关系式（BR2_F）

```text
spacing = 0.005
radius  = spacing / 2 = 0.0025
diameter = 2 * radius = spacing
N = N_SC_disk(Rd, R, spacing) + N_BC   （BR2_F: N=311）
```

面邻格点中心距 = `spacing` = `2R` → 几何上 **面接触、无间隙**（理想格点）。

---

## 2. 当前 DEM 几何状态（默认算例 BR2_F，step=0）

数据源：`Result/BR2_F/vtk/Particle_step_000000.vtk`、`Bond_step_000000.vtk`；console 交叉核对。

| 统计量 | 值 |
|--------|---:|
| sphere 数量 | **311** |
| radius 分布 | **全部 0.0025**（均匀） |
| Proxy / Free | **206 / 105** |
| bond 总数 | **566** |
| 最近邻距离（多数） | `0.005`（= spacing） |
| λ = nearest/(2R) 多数 | **≈ 1.0**（275/311） |
| λ 最小 | ≈ **0.039**（Boundary Completion 与晶格球重叠） |
| λ 平均（含 BC） | ≈ **0.928**（被 18 对重叠拉低） |
| 按“表面接触准则”的邻居数 | min=0, mean≈3.52, max=4（不含仅拓扑计数时） |
| 按 Bond 拓扑度数 | min=1, mean≈**3.64**, max=**4**（255 个球为 4 邻） |
| overlap 对数（gap < 0） | **18**（全部为 BC 补球–晶格对） |
| 严格面接触对数（|gap|≤tol） | **548** |
| 面接触 + 重叠（= 可建 CONTACT 键的对） | **566 = bond 数** |

另：216 对满足 `0 < gap ≤ 0.1R`（极近但未达 CONTACT 容差的对）；面对角 `spacing·√2` 的间隙约 `0.00207 ≫ gap_tol`，**不进入 Bond**。

### 2.1 λ 含义（当前）

```text
λ = nearest_distance / (2 * radius)
```

| λ 情形 | 物理含义（本项目） |
|--------|-------------------|
| λ ≈ 1（主体） | **接触颗粒**：面邻球刚好相切；同时是 SC **Bond 晶格边** |
| λ < 1（少数，BC） | **几何重叠**（边界补球），仍会建 CONTACT Bond（`L0 < 2R`） |
| λ > 1 | 有间隙；**当前默认拓扑不依赖这类对作为主传力** |

**结论：** 当前默认几何 **不是“有间隙的弹簧网络故意拉开”**，而是 **SC 面接触 Bond lattice**；λ≈1 同时表示接触颗粒与键拓扑。

---

## 3. Bond Topology 分析

### 3.1 代码位置

| 阶段 | 文件 |
|------|------|
| 邻域搜索 / 候选对 | `bond/bond_search_neighbor.c` |
| 激活 / L0 | `bond/bond_create.c` |
| 力 | `bond/bond_force.c`（或 G-MIG-1 的 `bond_result_emit.c`） |
| 策略常量 | `include/proto_types.h`（`BOND_POLICY_CONTACT` / `DISTANCE`） |

BR2_F 设置：

```text
proto_bond_policy   = BOND_POLICY_CONTACT
proto_bond_gap_tol  = 1e-6 * R   ≈ 2.5e-9
proto_bond_rcut     = SPACING * 1.42   （仅搜索预过滤，非判据）
```

### 3.2 创建依据（选型）

| 选项 | 是否 |
|------|------|
| A. 几何接触（surface_gap ≤ gap_tol） | **是（理论判据，默认 CONTACT）** |
| B. cutoff 距离（dist ≤ rcut） | 否（DISTANCE 为 legacy；rcut 在 CONTACT 下仅预过滤） |
| C. 固定晶格连接表 | **否**（无显式 SC 邻接表；但 SC+λ=1 使结果等价于面邻晶格） |
| D. k-nearest | **否** |
| E. 其他 | `bond_create`：双 PROXY → `INACTIVE`；其余 ACTIVE；`L0 =` 初始中心距 |

### 3.3 数量与接触对应

| 量 | BR2_F |
|----|------:|
| bond 数量 | **566** |
| PP / PF / FF | **352 / 38 / 176** |
| ACTIVE / INACTIVE | **214 / 352**（PP 拓扑保留但受力关闭） |
| 平均每球 Bond 数（含 PP） | **2×566/311 ≈ 3.64** |
| 平均每球 ACTIVE Bond | **2×214/311 ≈ 1.38**（含大量 Proxy 侧） |

**Bond 是否对应真实 sphere contact：**  
对 **548** 条面邻键：是（λ=1，gap≈0）。  
对 **18** 条 BC 键：对应 **重叠接触**（gap<0），仍属 CONTACT 准则，但是人为补球引入的重叠，不是自然堆积接触。

面对角 / 体对角：**不建键**（与 legacy DISTANCE+`rcut=1.42·spacing` 可含面对角的旧行为不同；`proto_types.h` 已记录该拓扑差异）。

---

## 4. Contact 与 Bond 的关系

### 4.1 存在性

| 机制 | 是否存在于 BR2_F 主循环 | 位置 |
|------|:----------------------:|------|
| sphere–sphere soft/Hertz contact | **否** | `coupling_step` 无球–球接触力；`interaction_contact.c` 为球–平面 |
| sphere–plate contact | **是** | `contact/contact_plate.c` → FEM 节点 + DEM Free 球 |
| Bond 弹簧传力 | **是（主 DEM 内部传力）** | `bond_compute_force` / emit |
| Interface 传力路径 | **经 PF Bond + Proxy 映射** | Proxy 随 FEM；PF/FF Bond；`force_mapping_proxy_to_tet` |

### 4.2 DEM 力学行为主要来自

**Bond（线性法向弹簧网络，可断裂）+ Plate contact（边界加载）+ FEM 体积响应。**

不是运行期球–球接触堆积；也不是纯连续体。可概括为：

```text
加载：Plate ↔ FEM / Free DEM
内部 DEM：Bond spring（BPM 式）
耦合：Proxy 运动学 + PF Bond + 力映射到 Tet
```

断裂后：**无球–球二次接触重生**（文档已声明边界）。

---

## 5. Proxy / Free 对当前布球的影响

分类规则（`sphere/sphere_classify.c`）：由 **host tet → tet_region** 继承，不是“按坐标硬分 DEM/FEM”。

| 效应 | 与规则 SC 布球的关系 |
|------|----------------------|
| Proxy 分类 | SC 填入 FEM 网格区域的球 → Proxy（206）；落在 DEM/无 host → Free（105） |
| FEM mapping | Proxy 用形函数贴 tet；规则网格使分布可重复、便于对照 |
| PF / FF / PP | 同一 CONTACT 搜索；`bond_create` 关 PP 受力；PF 为界面传力键（38） |
| InterfaceBond 传力 | 依赖 PF 拓扑是否在界面两侧形成接触对；SC 保证可重复 census |

### 5.1 布球是否“只为验证耦合架构”？

**不完全是，但架构验证权重很高。**

- **是（架构侧）：** 可重复、证据冻结、Proxy/Free/Bond/Plate/Mapping 通路清晰；v1 冻结以耦合与观测管线为主。  
- **不只是：** BR2_F 已跑断裂观测（首断、broken ratio、裂纹 VTK 等），意图覆盖物理观察；但布球本身是 **规则 SC 面接触键网**，不是随机致密颗粒介质。

---

## 6. 与标准 DEM/BPM 对比（不对代码好坏评价）

当前模型更接近：

### **2. Bonded Particle Model（BPM）**  
并叠加 **4. FEM–DEM 耦合验证模型** 的工程定位。

**原因（简述）：**

1. 颗粒内部传力由 **初始粘结键** 承担，非运行期球–球接触主导 → 偏 BPM，而非标准无粘结 DEM 堆积。  
2. 几何为 **SC 规则晶格 + λ≈1 面邻键**，力学上同时像 **晶格弹簧网络（3）**，但是实现路径是 CONTACT Bond，不是手写弹簧表。  
3. **不是（1）标准 DEM 颗粒堆积**：无 RSA/重力致密主路径进入默认 BR2_F；无球–球接触求解器主循环。  
4. 整体目标与文档冻结态偏 **FEM–DEM 共生耦合验证 + 断裂观测**，故同时具备 **4**。

排序（接近程度）：**BPM（规则接触键）≈ 晶格弹簧网 > FEM–DEM 验证模型 ≫ 标准随机 DEM 堆积**。

---

## 7. 输出结论

### 当前模型定位：

**二维圆盘上的 SC 面接触 Bonded Particle（晶格弹簧式 BPM）+ Plate/FEM–Proxy 耦合，而非随机致密 DEM 堆积。**

### 如果用于论文：

**可以保留：**

- FEM–DEM 运动学/力映射/Plate 加载架构与可重复证据链；  
- Proxy/Free、PP/PF/FF Bond 分类与 Interface 传力叙事；  
- Bond 断裂事件管线、观测性裂纹与 P–u 等（在声明模型假设前提下）；  
- “CONTACT Bonding on SC lattice（λ≈1）” 的明确几何假设。

**不能直接当作物理断裂验证的充分依据：**

- 用本布球声称 **随机颗粒介质 / 真实岩石微观堆积**；  
- 用 SC 面邻键网的峰值/裂纹角 **无标定地** 对标实验强度与路径；  
- 断裂后碎片相互作用（缺球–球接触）；  
- Step2 中心应力经典解的严格定量门控（已有弱通过记录，不宜当 <5% 物理验收）。

### 是否需要升级 random dense packing：

**判断依据（只给依据，不设计方案）：**

| 若论文/验收主张… | 是否需要 |
|------------------|:--------:|
| 耦合架构、键断裂管线、可重复数值实验 | **不必需**（当前 SC 已服务该目标） |
| 随机颗粒微观结构、配位数统计、堆积依赖的强度 | **需要** |
| 与标准 DEM/BPM 文献中的 random dense pack 对标 | **需要** |
| 仅报告“规则晶格 BPM + FEM 耦合”并写清假设 | **可不升**，但必须在文中显式声明非随机致密 |

---

## 附录：关键证据摘录

```text
[BR2] spheres=311 BC top+9 bot+9
[Sphere] classify: proxy=206 free=105
[Bond] CONTACT n_bond=566 gap_tol=2.500e-09 rcut_search=0.0071
[BR2] bonds=566 PP=352 PF=38 FF=176
```

关系冻结式：

```text
R = spacing/2
D = spacing
λ_face ≈ 1  →  CONTACT Bond 面邻
```
