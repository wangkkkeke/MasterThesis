# 03 Particle Classification — 固结球 / 自由球

> **摘要文档（非第二套实现）SUMMARY_ONLY_NOT_SECOND_IMPL**  
> Canonical: Algorithm ADR002 Region Inheritance; code: sphere_classify / find_host_tet  
> 对齐：`00_Project/Canonical_Alignment.md` | Proxy ≡ CONSTRAINED  


> 对齐：D010 三句话之 (2)(3)

## 规则

对每个球心：

1. 定位宿主四面体（point-in-tet / 重心坐标）。  
2. 若宿主（或区域标记）属 **开裂/DEM 区** → **FREE**；该区 Tet → **inactive**。  
3. 若属 **FEM 远场区** → **CONSTRAINED**；建立与宿主 Tet 的 Mapping。  

## 差异

| | CONSTRAINED | FREE |
|--|-------------|------|
| 运动 | 由 Tet 形函数给定 | DEM 显式积分 |
| 受力 | 参与键/接触；力回传节点 | 键/接触驱动自身运动 |
| Tet | 宿主 Tet **active** | 开裂区 Tet **inactive** |

## 建模建议

三分区：FEM – Fracture – FEM；中间 Tet 不参与 FEM 计算。  
