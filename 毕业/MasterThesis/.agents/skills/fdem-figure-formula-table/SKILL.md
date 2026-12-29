---
name: fdem-figure-formula-table
description: 学位论文学术图表、三线表、数学公式与全局符号表规范技能。用于维护 00_Symbol_Table.md 四维符号一致性（消除 r 与 r_p 等一符多义）、生成 300 DPI 出版级原理示意图、检查地大（武汉）圆点分章编号（图3.2、表3.1、（3.2））及量与单位正斜体规范。
---

# fdem-figure-formula-table（图表、公式与符号表规范）

## 1. 核心职责
- **全局符号四维一致性**：维护 `07_Thesis/00_Symbol_Table.md`（符号唯一性、角标一致性、国际单位正体、首次定义章节）；球体颗粒半径统一记为 $r_p$（直径 $d_p = 2r_p$），极坐标径向距离记为 $r$；时间步长公式统一记为 $\Delta t$。
- **地大（武汉）圆点分章编号**：
  - 图序号与图题：`图 3.2 ×××`（图下居中，五号 10.5pt 宋体 + TNR，序号与题名空 1 汉字符）；
  - 表序号与表题：`表 3.1 ×××`（表上居中，五号 10.5pt 宋体 + TNR，国际标准三线表，跨页重复表头）；
  - 表达式编号：`（3.2）`（五号 10.5pt Times New Roman 右对齐）。
- **图件路径与分辨率**：原理图生成脚本位于 `07_Thesis/Figures/generate_ch1_ch3_schematics.py`（300 DPI PNG + SVG），算例图件归档于 `Algorithm/20221021 团队版/Thesis_Figures_Archive/`，合稿前须通过全路径零缺失校验。
