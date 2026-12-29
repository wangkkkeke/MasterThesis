# 00 Round4 总评估报告：FEM–DEM 优先的实施评估

**模式：** 研究 / 只读核查  
**策略：** FEM–DEM 第一优先级；Prototype 仅在明确限制或（Li2023）决策要求时启用。  
**范围：** 六项候选；巴西/滚刀本轮不评。  
**不定案**章节组合。

---

## 1. 总体判断

六项均有研究价值，但**无一**在 FEM–DEM 上已有“目标文献几何 + 目标指标”的正式验证证据。  
相对最接近可推进的是：**Li2023（流程可改建）** 与 **SENDB（geo/INP/CAL 已在）**；  
**Itasca wave / Cornejo / Labra TPB / Galvez** 均需新建，其中 Cornejo 与 Galvez 仍有原文信息缺口。

---

## 2. 六项速览

| 候选 | 价值 | FEM–DEM 标签 | Prototype |
|---|---|---|---|
| Li2023 | 结构基线 | 可改建→需新建 Li 几何 | 独立新建（禁 V1 顶替） |
| Itasca wave | 动态界面 | 需新建（B 级） | 仅触发条件满足时 |
| Cornejo | 直接拉伸 | 需新建；ρ/读图不足 | 通常不必 |
| Labra TPB | 弯曲断裂 | 需新建 | 通常不必 |
| SENDB | 岩石缺口弯 | 已有模型，待验证 | 通常不必 |
| Galvez | 混合断裂 | 需新建；原件待核 | 通常不必 |

---

## 3. 关键证据边界（防误写）

- 团队悬臂 0.45 m ≠ Li 20 mm（`cantilever_quasistatic_C1.inp`）。  
- `cantilever.geo`：**未找到**（INP 有引用）。  
- `wave.prj`：**未找到**；有 LIT-02 + wave_cpl.dat 摘录。  
- SENDB CAL/就位 ≠ 正式断裂 PASS。  
- Labra 3D TPB 原文含 **自适应 DEM 增殖**；预分区只做指标对标。  
- Cornejo 预分区 ≠ 自适应转换。  
- Prototype B3 ≠ Itasca wave。

---

## 4. 交付索引

`01`–`06` 分项；`07` 横向；`08` 决策问题。

---

## 5. 下一步（仍只读直至用户决策/授权）

按 `08` 决策后，优先起草 **FEM–DEM 实施任务书**（geo 参数、分区、Monitor 约定），再谈开算。
