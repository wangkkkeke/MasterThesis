# ADR005 — Mass, Size Ratio, Boundary Clip

**类型：** Architecture Decision Record  
**状态：** Accepted（原则级；**无数值冻结**）  
**日期：** 2026-07-14  
**Canonical：** `毕业/Algorithm/ADR005_Mass_Size_Clip.md`  
**来源：** Priority-2 文献调研  

**红线：** 禁止冻结 \(h/(2R)\)、1:3 / 1:5 等为 Architecture Decision。

---

## Context

多球填入 DEM 区后，质量、粒径选取与越界裁剪必须在实现前有原则；具体比例进标定/算例。

---

## Decision 1 — Mass（质量）

**DEM 区球质量须满足区域质量守恒：**

\[
\sum_i m_i \;\approx\; \rho\, V_{\mathrm{DEM}}
\]

| 允许实现 | 说明 |
|----------|------|
| \(m_i = \rho V_{\mathrm{DEM}} / N\) | 与课题“单元质量/球数”同族；等径时自然 |
| \(m_i = \rho_{\mathrm{eff}}\cdot\tfrac{4}{3}\pi R_i^3\) | 须选 \(\rho_{\mathrm{eff}}\) 使上式成立 |

**Proxy（CONSTRAINED）：** 运动学由 FEM 驱动、不独立积分时，**不得**与 FEM 节点集总质量双重计入惯性。  
**Voronoi 质量分配：** 非 v1 必需。  
**Mass lumping：** 指 FEM 节点对角质量，与 DEM 球质量公式分离。

---

## Decision 2 — Particle Size Ratio

**粒径相对 FEM 特征尺寸：Need calibration。**

- Architecture 只承认：允许非匹配（ADR004）。  
- 试算建议范围可写在 `Calibration_Parameters.md`，**可改**，论文最终比以标定为准。

---

## Decision 3 — Boundary Clip（边界裁剪）

**越出 DEM Region 的球必须处理；默认删除不合格球。**

保留准则（原则）：

1. 球心 ∈ DEM Region（region mask / SDF / point-in-tet 等）；  
2. 推荐：球体不非法侵入保留 FEM 求解域（或等价“整球在 DEM 内侧”）；  
3. 扰动/松弛阶段加区域约束，避免球心跑出区。

扰动与裁剪的数值容差：**Need calibration**，不写死百分比。

---

## Related

ADR003、ADR004、ADR007；附件4 转化质量均分；`Calibration_Parameters.md`
