# ADR006 — Elastic Calibration, Wave Match, Initial Overlap

**类型：** Architecture Decision Record  
**状态：** Accepted（流程/验收原则；**无微观参数数值冻结**）  
**日期：** 2026-07-14  
**Canonical：** `毕业/Algorithm/ADR006_Calibration_Wave_Overlap.md`  
**来源：** Priority-3 文献调研  

**红线：** \(k_n,k_t,\kappa\)、bond gap 等具体数只属 Calibration，不进本 ADR Decision 表。

---

## Context

显式动力学论文需要：由 \(E,\nu\) 得到可用键刚度的**流程**、FEM/DEM 波一致性的**验收**、初始重叠的**姿态**。

---

## Decision 1 — Bond Elastic Calibration（流程）

**由宏观 \(E,\nu\)（及粒径特征长度）给 \(k_n,k_t\) 初值，再小试样标定；禁止“只代入一次公式永不检验”。**

标准管线：

1. FEM 与 DEM **共用** 目标 \(E,\nu,\rho\)；  
2. 初值：有效模量 / 宏微关系起步（具体系数 Need calibration）；  
3. \(k_n/k_t\)（或等价刚度比）：**Need calibration**；  
4. 纯 DEM（或规则小样）静力试：调 \(k_n\) 逼近 \(E\)，调刚度比逼近 \(\nu\)；  
5. 强度参数与弹性**分步**标定；  
6. 用同一套弹性参数做波检查（Decision 2）。

文献依据：BPM/Parallel Bond 宏微敏感性（\(E\) 主控模量参数，\(\nu\) 主控法切比）；课题建议书“\(K_n,K_s\) 由 \(E,\nu\) 及粒径转换”方向。

---

## Decision 2 — Wave Consistency（验收）

**匹配目标是长波等效波速与界面可接受透过/反射，不是全频晶格色散与 FEM 完全一致。**

验收原则：

| 项 | 要求 |
|----|------|
| 连续体参考 | \(c_p,c_s\) 由 \(E,\nu,\rho\) |
| DEM | 长波测得波速逼近参考（容差算例定，Need calibration） |
| 共生界面 | 相对纯 FEM 参照，无不可接受虚假反射 / Ghost Force（与 ADR007 Transition 门闩衔接） |
| 时间步 | \(\Delta t=\min(\Delta t_{\mathrm{FEM}},\Delta t_{\mathrm{DEM}})\)；DEM 侧常由 \(\sqrt{m/k_n}\) 量级限制 |

---

## Decision 3 — Initial Overlap（装键姿态）

**装键时刻名义重叠 ≈ 0（数值容差内）；不以预应力大重叠为默认固态构型。**

| 允许 | 不允许作为默认定稿态 |
|------|------------------------|
| 生成阶段临时重叠后松弛 / calm | 带着明显未松弛重叠直接当 BPM 初态开动力学 |
| Radius-based **gap 阈值**装近邻键 | 靠大幅压入重叠“挤出”键网 |

若裁剪/转化产生微重叠：清接触力或短松弛后再积分。

---

## Related

ADR004（Radius-based）；`Calibration_Parameters.md`；TheoryGuide 波速；建议书 Rayleigh / 宏微转换
