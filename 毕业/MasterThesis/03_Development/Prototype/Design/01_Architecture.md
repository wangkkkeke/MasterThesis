# 01 Architecture — Prototype 总体架构

> **摘要文档（非第二套实现）SUMMARY_ONLY_NOT_SECOND_IMPL**  
> Canonical: Algorithm/AlgorithmSpecification_v1.0.md + CONCEPT_MODEL + Prototype/  
> 对齐：`00_Project/Canonical_Alignment.md` | Proxy ≡ CONSTRAINED  


> 对齐：Architecture Freeze v1-rev3 · D010  
> 禁止：字段表、函数签名、代码

## 目标

验证全域颗粒场上的 FEM–DEM 共生思想。

## 子系统

| 模块 | 职责 |
|------|------|
| Core | 时间、配置、容器（非物理控制器） |
| Preprocess | Mesh、区域、全域布球、分类、Mapping、inactive Tet |
| FEM | active Tet 内力 + 节点显式积分 |
| DEM | 全体球邻域/接触/键；仅 FREE 积分 |
| Constraint | CONSTRAINED 插值；力回传节点 |
| IO / Benchmark | 输入输出与最小算例 |

## 依赖

FEM / DEM / Constraint → Core；互不直接依赖。编排属 Simulation。

## 禁止

- 依赖 MultiFracS / CPUCORE / User_solver  
- Proxy Point（非真实球）  
- 仅界面带布球作为默认（默认 = 全域）  
