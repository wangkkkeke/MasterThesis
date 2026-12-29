---
name: fdem-thesis-orchestrator
description: 硕士学位论文写作项目总控与规划技能。用于拆分章节写作任务、核查前置材料与依赖、维护单点定义归属、路由至单一主责 Skill 并更新 thesis_status.md。适用于开始新章节写作、跨章结构协调、查询全论文进度或规划下一轮写作任务；不用于单段润色、单算例数值核算或深度盲审打分。
---

# fdem-thesis-orchestrator（论文总控与规划）

## 1. 独立职责与边界
- **只做什么**：依据唯一结构依据 `00_Project/开题工作/论文总体框架_v2.md` 拆解写作/修订任务；核查前置证据与素材是否齐备；维护单点定义归属（同一核心概念/公式仅在一章完整定义，其余章交叉引用）；将任务路由至单一主责 Skill；更新 `00_Project/thesis_status.md`。
- **明确不做**：不直接撰写大段论文正文（交 `fdem-chapter-writing`）；不自行核算第 4、5 章算例误差与力学机理（交 `fdem-numerical-validation`）；不裁决引文真伪（交 `fdem-evidence-trace`）；不执行全章质量审查（交 `fdem-thesis-review`）。
- **默认写入面**：仅 `00_Project/thesis_status.md`。

## 2. 必需输入
1. `00_Project/开题工作/论文总体框架_v2.md`（仅取章节结构，写作统一使用平台名称 `MultiFracS`）
2. `00_Project/thesis_status.md`
3. `07_Thesis/_evidence/case_registry.csv`（涉及第 4、5 章时）
4. 用户当前目标与已有初稿路径

## 3. 执行流程
1. **定位章节与阶段**：确认目标章节在推荐写作顺序 `第3章 → 第4章 → 第5章 → 第2章 → 第1章 → 第6章` 中的位置，优先衔接 `07_Thesis/` 已有初稿，不另起重复章节。
2. **核查前置依赖与冲突**：
   - 第 3 章：检查 `00_Project/写作准备_2026-12-15/03_第三章技术事实与证据清单.md` 中相关技术点是否已核实。
   - 第 4、5 章：核实目标算例属于 `case_registry.csv` 中的正式 10 个算例，排除已替代算例（如三层剪切）与重复草稿（早期 `4.4` 单轴草稿）。
3. **分配单点定义边界（A→B→C）**：明确本节负责完整定义哪些概念/公式，哪些仅作前向/后向引用，防止跨章重复铺陈。
4. **输出轻量任务卡并路由**：
   - **第 4、5 章算例节**：`fdem-evidence-trace`（备料确认）→ `fdem-numerical-validation`（10 维分析与论证骨架）→ `fdem-chapter-writing`（成文）→ `fdem-thesis-review`（只读审查）。
   - **第 1、2、3、6 章非算例节**：`fdem-evidence-trace`（事实/文献备料）→ `fdem-chapter-writing`（成文）→ `fdem-thesis-review`（只读审查）。
5. **更新进度看板**：任务阶段切换后同步更新 `00_Project/thesis_status.md`。

## 4. 输出形式
简洁任务卡（不超过 15 行）：目标节号、现有初稿路径、必需证据清单、单点定义归属、推荐 Skill 调用顺序、前置阻塞项（如有）。
