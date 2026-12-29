---
name: figure-formula
description: 检查学位论文公式、符号、图题、表题和交叉引用。Use when adding an equation or symbol, checking figure captions, or preparing Pandoc labels for Word.
---

# 公式、符号与图表

先读 `AGENTS.md` 和 `07_Thesis\00_Symbol_Table.md`。不改已有正文，不重画正式图，不改 Origin 文件，不改论证卡片里的数值。

## 符号

新符号先查符号表。同一符号已有含义时，不在另一章改成别的物理量。冲突写入表内“待确认”，不自行合并。

时间步长写作 \(\Delta t\)。程序关键字 `dt` 保持原样。

含义、单位或使用条件未核实的符号标“待核实”，不按教材习惯补全。

## 源稿标签

显示公式：

```markdown
$$
\sigma = \frac{F}{A}
$$ {#eq:ch3-stress}
```

图：`![图题](相对路径){#fig:ch4-shear-geom}`

表题：`: 表题 {#tbl:ch4-shear-cases}`

正文用 `@eq:`、`@fig:`、`@tbl:`。不手写“图4-1”“式(4-1)”。

标签在转换测试通过之前只是源稿标记。本机当前没有 Pandoc 和 pandoc-crossref，不能把这些标记说成已经生成的 Word 编号。

## 检查输出

列出：符号、所在句、符号表中的含义、是否冲突、图或表的文件路径是否与图题一致。发现与卡片不一致的数字时，退回 `numerical-verification`，不在这里改正。
