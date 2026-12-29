# 05 Ayatollahi 与 Lim 补充核验（SCB 理论依据）

- 日期：2026-11-09  
- 约束：只读；无全文不得用摘要补造公式编号与完整式  
- 本地：`Algorithm/三点弯曲/lim1993.pdf` 已核；Ayatollahi 2016 **全文仍缺失**

---

## 1. Ayatollahi et al. 2016

**题名：** Stress Intensity Factors of Semi-Circular Bend Specimens with Straight-Through and Chevron Notches  
**DOI：** 10.1007/s00603-015-0830-y  
**状态：** 工作区内无匹配 PDF（全库文件名/DOI 检索未命中）。

### 1.1 能从二次文献确认的内容（非原文公式）

| 陈述 | 证据来源 | 证据性质 |
|------|----------|----------|
| 对直通缺口 SCB，用 **有限元** 给出无量纲 SIF 与归一化裂纹长、支座半距的关系 | R Discovery 摘要转述；Obara 2019 引言 | 二次；**不可当原文公式** |
| 对 chevron 缺口 SCB：实验 + FEM；并用 **Bluhm slice synthesis（SSM）** 与直通缺口新方程结合求最小（临界）无量纲因子 | 同上摘要；Obara 2019 引 Ayatollahi | 二次 |
| Ayatollahi 等数值模型 **假定直通裂纹前缘**；沿前缘 SIF **非均匀** | Obara 2019 引言（约 p.前段，引用 Ayatollahi 2016） | 二次转述 Ayatollahi 设定 |
| Obara 随后用 **3D XFEM** 得到弯曲前缘，再算 SIF，以超越直通假设 | Obara 2019 §1–§4，Fig.4、Fig.12 等 | Obara 原文 |

### 1.2 任务问题答复（Ayatollahi）

1. **几何系数如何获得？**  
   〔二次〕直通：FEM 标定无量纲因子；chevron：FEM/实验 + SSM。  
   〔缺口〕完整多项式、式号、表号：**未报告（缺全文）**。

2. **是否考虑真实三维裂纹前缘？**  
   〔Obara 转述〕Ayatollahi **按直通前缘**建模；**未**作为“真实弯曲前缘”方法。真实前缘由 Obara 2019 另行处理。

3. **能否直接用于三维模型？**  
   无全文则不能核验其网格维度。按 Obara 对其“直通前缘”设定的批评，**不宜**视为已含三维前缘修正的系数。

4. **倾斜缺口 SCB 的 KI/KII？**  
   Ayatollahi 2016 题名与摘要指向 **Mode I 直通/chevron**，**非**本轮倾斜混合型专题。倾斜缺口见下节 Lim 1993。

5. **解析曲线还是 FEM 标定？**  
   〔二次〕核心为 **FEM 标定关系** + chevron 的 SSM 解析合成；**无证据**表明提供闭式 P–δ/P–CMOD 全过程。

---

## 2. Lim et al. 1993（本地已精读）

**出处：** Int. J. Rock Mech. Min. Sci. & Geomech. Abstr. 30(3):363–382；`lim1993.pdf` / `_extract/lim1993_full.txt`。

### 2.1 试样与加载

- 半圆盘三点弯，倾斜裂纹角 α（文中 a），裂纹长 a，半径 r，支座跨 2s（Fig.1，p.364）。  
- 几何扫：**a/r**、**s/r**（0.5、0.61、0.67、0.8 等）、倾角至可实现纯 II（正文结论与 Tables 2–5）。  
- **平面应变** FEM；四分之一节点奇异元；多种 SIF 提取法对比（DCT/QPDT/DET/LDET，§2–3）。

### 2.2 KI、KII 与无量纲 Y

- 位移相关提取公式：式 (1)(2)(3) 等（p.364–365）——由裂纹面位移求 KI、KII（含平面应变 κ=3−4ν）。  
- 无量纲因子 **Y_I**（及混合型 Y）：定义为 KI 与载荷 P、厚度 t 等的归一化（定义段约 p.368；OCR 式面残缺，**完整等号右侧以 PDF Fig.5 旁原文为准**）。  
- **类型：二维平面应变 FEM 标定表**，不是闭式解析解。  
- 结果：**Tables 2–5**（Y_I、Y_II 对 s/r 与 a/r、倾角）；**Figs 9–12**（含“3-D graph”= 参数曲面可视化，**不是**三维实体试样模型）。  
- 纯 Mode II 例：α=40°，a/r=0.5，s/r=0.5（正文约 p.374 段）。  
- Mode I 纯 α=0°：Y_I 对 s/r 近似线性，并给出拟合式涉及 B(a/r)（约 p.378–379，式 (10)(12) 一带）；**混合型刻意不拟合解析函数**（p.381：“decided not to fit any analytical functions for the mixed-mode conditions”）。

### 2.3 对五个重点问题（倾斜 SCB）

| # | 结论 | 证据 |
|---|------|------|
| 1 | 几何系数 = **2D 平面应变 FEM** | §4–6，plane strain；Tables 2–5 |
| 2 | **未**建模真实三维裂纹前缘 | 全文为 2D 网格 Fig.4；“3-D graph”为曲面图 |
| 3 | **不可**直接当作三维前缘修正系数；可作 2D LEFM 对照表 | 同上；厚度 t 仅出现在归一化定义中 |
| 4 | KI/KII：由位移法 + 表列 Y_I(a/r,s/r,α)、Y_II(…)；适用几何见 Tables 2–5 与 Figs 9–12 | §2，Tables 2–5 |
| 5 | **无**结构响应解析全过程；仅有 **FEM 标定 Y** 与（纯 I）有限拟合；混合型明确不拟合 | p.381 结论段 |

### 2.4 与 Kuruppu ISRM / Ayatollahi 关系

- Lim 扩展 Chong–Kuruppu 的 Mode I/混合型 SIF 范围（引言）。  
- Kuruppu 2014 ISRM 的 Y′ 同属 **FEM 标定**族；Lim 提供 **倾斜缺口** 宽表表。  
- Ayatollahi 2016（缺全文）侧重直通/chevron **Mode I** 最小无量纲因子，与 Lim 混合型表 **任务不同**。

---

## 3. 相关三维后续（本轮已读）

| 文献 | 相对 SCB 理论的作用 | 证据 |
|------|---------------------|------|
| Obara 2019 | 3D XFEM 真实前缘；指出直通假设不足 | Obara Fig.4–12 |
| Wei 2014/2017 | CCNSCB/NSCB；3D 前缘弯曲、FPZ | Wei 全文 |
| Lim 1993 | 倾斜 SCB 混合型 **2D** 标定主源 | 本文 |

---

## 4. 任务 1 总答（证据级）

1. Ayatollahi：**FEM（+SSM/实验）**；完整式 **缺全文未核**。  
2. Ayatollahi：**未**按 Obara 意义的真实弯曲前缘处理（二次）。  
3. **不宜**宣称可直接用于含真实前缘的三维模型。  
4. 倾斜缺口 KI/KII：**以 Lim 1993 Tables 2–5 为准**（2D FEM）。  
5. 能得到的是 **标定关系 + 断裂韧度指标**；**不是**闭式 P–δ/P–CMOD 理论曲线。
