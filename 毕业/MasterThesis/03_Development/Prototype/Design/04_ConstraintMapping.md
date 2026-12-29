# 04 Constraint Mapping — 插值与力回传

> **摘要文档（非第二套实现）SUMMARY_ONLY_NOT_SECOND_IMPL**  
> Canonical: Proxy update + force mapping; code: sphere_proxy_update, force_mapping_proxy_to_tet  
> 对齐：`00_Project/Canonical_Alignment.md` | Proxy ≡ CONSTRAINED  


> 对齐：Freeze Constraint 边界；废止 ADR001

## 运动学（CONSTRAINED）

\[
\mathbf{u}_p = \sum_{i=1}^{4} N_i \mathbf{u}_i,\quad
\mathbf{v}_p = \sum_{i=1}^{4} N_i \mathbf{v}_i
\]

\(N_i\)：线性四面体形函数（即重心坐标）。

## 力回传

\[
\mathbf{F}_i \mathrel{+}= N_i \mathbf{F}_p
\]

\(\mathbf{F}_p\)：该固结球上由 DEM 累加的键/接触力。

## 职责

| 模块 | 做 | 不做 |
|------|----|------|
| Preprocess | 建 Mapping | 每步更新归属（v1） |
| Constraint | 插值、分配力 | 邻域/键/积分 |
| FEM | 用节点力积分 | 写球运动学 |

## 唯一宿主

边界球归属规则在 Generation Strategy 中钉死（避免双宿主）。  
