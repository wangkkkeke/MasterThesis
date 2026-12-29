---
name: thesis-blind-review
description: 对已有学位论文章节做盲审式问题清单。Use when reviewing a chapter for evidence, consistency, symbols, citations, and wording. Does not rewrite the chapter.
---

# 章节审查

先读 `AGENTS.md`。默认只出问题清单。不覆盖、不改写 `07_Thesis` 中的章节。

## 严重程度

- MUST-FIX：事实、核心论证或提交合规有问题。
- SHOULD-FIX：完整性、专业深度或可读性明显受影响。
- MINOR：措辞和格式细节。

## 每条意见

1. 编号。
2. 文件与段落位置。
3. 原句。
4. 问题性质：结构、逻辑、方法、数值、机理、图表、文献、术语、跨章、表达、创新对应。
5. 证据是否支持。写明读过的文件。
6. 严重程度。
7. 修改方向。不直接给出替换后的整段。

## 不要误判

“耦合、共生、显式、界面”是本文术语，不因为这些词出现就判为套话。

只审查空泛、没有对象和证据的说法，例如“深度融合、有效提升、奠定基础”。

数值计算结果被写成“实验、实测”时要标出。解释性句子没有标明推断时要标出。符号与 `00_Symbol_Table.md` 冲突时要标出。

数字对不上原始输出时，退回 `numerical-verification`。不在审查稿里改数字。
