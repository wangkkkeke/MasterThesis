# 05 BPM Bond Model — 球–球键

> **摘要文档（非第二套实现）SUMMARY_ONLY_NOT_SECOND_IMPL**  
> Canonical: Algorithm Bond; code: Algorithm/Prototype/bond/  
> 对齐：`00_Project/Canonical_Alignment.md` | Proxy ≡ CONSTRAINED  


> 概念来源：历史 InterfaceBond / 技术建议书 BPM；实现在 Prototype DEM

## 角色

全域球–球键提供相互作用；界面处自然传力，无需单独平台 InterfaceBond 模块。

## 建键

初始：距离小于阈值的球对建键（邻域结果）。

## 力（线弹性骨架）

- 法向：\(F_n = K_n \delta_n\)；拉伸超限 → 断键（拉力清零，压力可保留）  
- 切向：增量 \(K_s\)；超 Mohr–Coulomb / 力阈值 → 断键转摩擦  

参数标定：\(E,\nu\) 等宏–微关系（建议书粗粒化）；强度 \(\sigma_t,c,\phi\)。

## 与历史文档

`InterfaceBond_Level0~3` 中 BondTable、作用反作用、力更新经验 → 迁入本模块验证设计；原文档 Archive。  
