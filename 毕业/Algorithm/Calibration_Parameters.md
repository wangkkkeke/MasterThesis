# Calibration Parameters — 非架构参数备忘

**状态：** 工作备忘，**不是** ADR Decision  
**日期：** 2026-07-14  

下列只供试算起点，随 Packing / 粒径 / 材料可改；论文终值以标定为准。

| 符号 | 含义 | 属性 |
|------|------|------|
| bond distance threshold | Radius-based 建键阈值 | Need calibration（ADR004） |
| size ratio / \(h\) vs \(R\) | FEM 特征尺寸 vs DEM 粒径 | Need calibration（ADR005） |
| \(k_n/k_t\) 或 \(\kappa\) | 刚度比 | Need calibration（ADR006） |
| \(k_n,k_t\) 初值系数 | 由 \(E,\nu,L\) 起步 | Need calibration（ADR006） |
| 波速/能量验收容差 | 算例判定 | Need calibration（ADR006） |

架构决策见 ADR002–ADR007。
