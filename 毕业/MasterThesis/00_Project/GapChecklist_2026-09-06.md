# 缺口清单（2026-09-06）

对照：开题终版、`论文WBS`、`ADR025` / `ACCEPTANCE_ROADMAP`、当前 Prototype 结果。  
**不替代** WBS 全文；只标「现在还缺什么」。

---

## 0. 分工提示

| 事项 | 谁做 |
|------|------|
| 策略 B / S5 **≤20%**（条带共生 vs Irazu51 Pure DEM） | **PASS（已 promote 2026-09-09）** |
| 路线图刷新 + 本缺口表 | 本对话已做（2026-09-06）；S5 候选更新 2026-09-09 |

---

## 1. 已完成（算法侧可写进论文的素材）

| 项 | 证据路径（Algorithm/Prototype） |
|----|----------------------------------|
| Acceptance A 悬臂（含大位移） | `Result/F2*`、`Result/F2_LargeDef/` |
| 拉伸杆方法验证包装 | `Result/Ch43_*` 等 |
| 策略 A 巴西 A1–A8 | `docs/ADR027_BR2_StrategyA_Acceptance.md`；`Result/BR2_IRAZU_*`；`Result/BR2_IRAZU_FIGS/` |
| 策略 B 条带几何/键/部分断裂 | `Result/BR2_D3_STRIP_*` 等 |
| 平台迁移 | MultiFracS → Prototype（D010）；开题叙述需改一句 |

---

## 2. 项目交付硬缺口（Acceptance B）

| ID | 内容 | 状态 |
|----|------|------|
| B4/S5 | 同参巴西：共生条带 vs 全盘 Pure DEM，\(P_{\mathrm{dem}}\) 峰 ≤20% | **PASS ~5.06%（已 promote）**。规范：`Prototype/docs/VERIF_S5_Irazu51_PackSoft_Equivalence.md`；冻结证据：`Result/S5_IRAZU51_L/`。条件：Pure packing `phi_place=0.44` + A8 对等软化（仅为峰可比）。Strip L 贯通/峰后正式结果未改。旧小模型 `BR2_DEM` 仍不能顶今用。 |
| MxSim / 可读云图动画 | 与 B4 同步 | 待 |
| B5 滚刀正式 | Formal 可开（B4/S5 已 promote）；开题未强绑 | 可后置 |

---

## 3. 开题 / 论文硬缺口

| ID | 内容 | 对应 | 状态 |
|----|------|------|------|
| T1 | 策略 B 巴西成章（三分区图、标定表、裂纹、对照） | §5.2 / WBS-6 | **正文草稿 v1 已有** `T1_StrategyB_ChapterPack/03_§5.2_正文草稿.md`；**成套图未齐** |
| T2 | Mode-I 裂纹板 | §5.3 / WBS-7 | **未做** |
| T3 | 效能：局部条带 vs 全域球（接触/耗时/内存） | §5.4 / WBS-8 / R1 | **未系统做** |
| T4 | 第3章方法正文 + 图3-x | Ch3 / WBS-1 | **未写** |
| T5 | 第4–5章算例正文 | Ch4–5 | **未写**（算例数据部分已有） |
| T6 | 策略 A 并列节（非 D3 主交付） | ADR027 | 验收树齐；**写入论文表述待做** |

---

## 4. 建议下一刀（本清单范围外）

1. **T1** 材料包已建 → 下一步：ParaView 出图5-1～5-3 + 填表5-1 + 写 §5.2 草稿  
2. 然后 **T3 效能** 或 **T2 Mode-I**（二选一）  
3. 并行 **T4/T5 写作**

---

## 5. 明确不做 / 勿混

- 用策略 A 的 A7/A8 **代替** 开题「预分区条带」主叙事  
- 用 Abaqus 做纯 DEM 巴西对照  
- 开裂后「粒子消失」作为默认展示（DEM 常规是断键保留球）
