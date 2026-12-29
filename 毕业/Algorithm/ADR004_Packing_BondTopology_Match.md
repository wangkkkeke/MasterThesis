# ADR004 — Packing, Bond Topology, Discretization Match

**类型：** Architecture Decision Record  
**状态：** Accepted（原则级；**无数值冻结**）  
**日期：** 2026-07-14  
**Canonical：** `毕业/Algorithm/ADR004_Packing_BondTopology_Match.md`  
**来源：** Priority-1 文献调研  

**红线：** 禁止将 bond gap 倍数、具体粒径比、刚度比写入本 ADR 的 Decision。

---

## Context

DEM 区如何成堆、如何建键、FEM 与 DEM 可否尺度非匹配，决定共生框架默认路径。  
标定阈值属于 Calibration，不属 Architecture。

---

## Decision 1 — DEM Packing 原则

**DEM Region 采用随机 Packing（Random packing）。**

| 对照（非默认） | 用途 |
|----------------|------|
| 规则格 / FCC | 调试、波色散对照 |
| Simple Cubic 定稿 | **不推荐**（各向异性强） |

生成路径（整区 vs 按子胞）见 **ADR007**（G1/G2，Decision 未冻结）。

---

## Decision 2 — Bond Topology

**采用 Radius-based neighbor 建键。**

- 候选对由邻域结构给出；是否建键由 **距离阈值** 判定。  
- **Threshold：Need calibration**（随 Packing、粒径、材料变化）。  
- **不**将 Delaunay / Voronoi / 固定配位数作为 v1 默认。  
- Proxy–Free 与 Free–Free **同一套拓扑规则**（Bond 层不按角色分支语义；见 ADR002）。

---

## Decision 3 — FEM–DEM 离散匹配

**允许 FEM 与 DEM 非匹配离散（non-matching）。**

- FEM 特征尺寸与 DEM 粒径不必相等。  
- 具体分辨率比：**Need calibration / 算例参数**，本 ADR 不锁定。

---

## Interface Transition

**默认不设 Transition Layer 为架构要件。**  
验证门闩见 **ADR007 §3**（波反射 / Ghost Force 不达标再议）。

---

## Related

ADR002（Proxy）；ADR003（区域离散 A/B/C）；ADR007（Generation / Inactive / Transition）；`Calibration_Parameters.md`
