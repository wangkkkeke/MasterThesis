# 06 Galvez 混合型断裂实施评估

> 本轮：原文与机制可实现性；参数不足则暂缓，不拼接二手参。

---

## 文献身份

| 项 | 内容 | 标签 |
|---|---|---|
| 转引 | Labra 2012 以 Galvez et al. [53] 为实验包络来源 | 【原文事实】 |
| 书目 | J. Gálvez, M. Elices, G. Guinea, J. Planas, *Mixed mode fracture of concrete under proportional and nonproportional loading*, International Journal of Fracture, **94**:267–284, **1998** | 【原文事实】Labra References p.205 |
| DOI | 本轮 **未打开** Galvez 原 PDF 核验 DOI | 【待核实】 |
| Labra 采用几何 | Fig.5.9：mm 标注 150/37.5/295/10/70/225/75 等；E=30 GPa, ν=0.20, σc=60, σt=3 MPa；重叠 14 mm；Load–CMOD vs 实验包络；type1/type2 | 【原文事实】 |

---

## 统一评估表

| 维度 | 结论 |
|---|---|
| 原文依据 | 经 Labra 转引 + 图注：**可用作建模主输入**；Galvez 原文全表/DOI **待直接核验**【待核实】 |
| 混合模态 | 缺口弯 + 非对称支撑/加载（type1/2）；I+II 型混凝土混合断裂【原文事实】Labra 叙述 |
| FEM–DEM 几何 | **无**本地 INP【程序事实】 |
| DEM 区域 | Labra 用固定重叠 DEM/FEM；团队可预分区条带近似 |
| 耦合机制 | 预分区可尝试混合路径；**不保证**复现实验曲率；Labra 亦用罚函数重叠【原文事实】 |
| 参数 | Labra 侧材料与图注几何较全；Galvez 原文加载比例细节【待核实】 |
| 验证依据 | Load–CMOD 实验包络（Labra 转引图）；裂纹形态 |
| 工作量 | **高** |
| 主要风险 | 未读 Galvez 原件；2D Labra 例 vs 团队 3D 习惯；CMOD 提取 |
| Prototype 触发 | 无特殊机制必须 Prototype；FEM–DEM 预分区即可尝试 |

---

## 状态
**需新建**；若坚持打开 Galvez 原 PDF 前冻结全部加载细节 → 部分 **原文信息不足**。  
**不**用其他混凝土混合型文献拼参。可暂缓形成计算方案，保留候选。
