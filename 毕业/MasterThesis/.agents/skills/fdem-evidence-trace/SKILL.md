---
name: fdem-evidence-trace
description: 论文证据账本与文献引用追溯技能。用于维护 case_registry.csv 与 claim_ledger.csv，核对正文关键数值、四类证据归类、证据支撑边界（能支撑什么/不能支撑什么）及文献引用三阶核查状态。不用于大段正文润色，不用于力学机理推导。
---

# fdem-evidence-trace（证据核对与引用追溯）

## 1. 独立职责与边界
- **只做什么**：维护 `07_Thesis/_evidence/case_registry.csv`（11 列，正式 10 算例索引）与 `07_Thesis/_evidence/claim_ledger.csv`（8 列，增量维护的主要学术论断账本）；核查正文数值与原始证据的一致性；执行文献引用三阶核查并记录阅读深度；明确标注证据“能支撑什么 / 不能支撑什么”。
- **明确不做**：不改写正文文风（交 `fdem-chapter-writing`）；不替代第 4、5 章力学机理分析（交 `fdem-numerical-validation`）；不对大型 VTK 或中间文件做全量 SHA-256 哈希；不逐句拆解历史草稿。
- **默认写入面**：`07_Thesis/_evidence/case_registry.csv`、`07_Thesis/_evidence/claim_ledger.csv`。

## 2. 必需输入
1. 待核查正文或待登记算例/论断
2. 对应验收报告、原始数据汇总或 `01_KnowledgeBase/Literature/` 文献原文
3. 参考规范：`references/evidence-rules.md` 与 `references/ledger-schema.md`

## 3. 执行流程
1. **核心铁律**：模型记忆绝不是来源；确信不等于证据；数值计算结果与物理实验测量结果必须严格区分。
2. **四类证据归类**：每条论断严格归入 `数值计算结果`、`理论结果`、`解释性推断`、`待核实` 四类之一，不得使用旧标签。
3. **增量登记 `claim_ledger.csv`**：随正文撰写逐步登记支撑全章核心结论的定量与机理主张，精确记录 `证据来源`（文件名 + 节号/行号）与 `对应图表`，并标注核实状态（`已核实 / 待核实 / 数据不符 / 表述过强`）。
4. **文献三阶核查**：核查引文元信息（作者/年份/题名/期刊）与正文归因是否匹配，输出五态：`VERIFIED`、`METADATA_MISMATCH`、`NOT_FOUND`、`OVERCLAIM`、`INCONCLUSIVE`，同时标明阅读深度（`全文 / 部分 / 仅摘要 / 仅标题`）。
5. **冲突与缺口处置**：发现数据冲突、来源缺失或过度归因时，直接列出路径与差异并标记 `数据不符` 或 `表述过强`，不得自动替正文改数。
