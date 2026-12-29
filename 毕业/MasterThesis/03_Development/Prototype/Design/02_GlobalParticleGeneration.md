# 02 Global Particle Generation — 全域布球

> **摘要文档（非第二套实现）SUMMARY_ONLY_NOT_SECOND_IMPL**  
> Canonical: Spec Global Sphere Generation; code: Algorithm/Prototype/sphere/  
> 对齐：`00_Project/Canonical_Alignment.md` | Proxy ≡ CONSTRAINED  


> 对齐：D010 三句话之 (1)  
> 策略细节可迭代；本文定原则

## 输入

- 求解域（可由全域四面体 Mesh 界定）  
- 目标粒径 / 级配约定  

## 输出

- 填满域的 Particle 云（全体真实球）  

## 原则

1. **模拟前一次性**生成（v1 不运行时重生）。  
2. 允许相对「最经济布球」冗余，优先实现简单。  
3. 候选算法（Open）：规则格 / FCC / HCP / 建议书随机四步法。  
4. 复杂外形：格点生成后按体内判定裁剪。  
5. 开裂区须能被算法**自动填满**。  

## 不做

邻域、接触、键、分类（分类见 03）。  
