---
name: evidence-citation
description: 把论文论断对应到已有文献编码表。Use when a sentence needs a citation, when checking CiteKeys, or when a claim has no verified source.
---

# 文献与论断

先读 `AGENTS.md`。正式入口是 `01_KnowledgeBase\Literature\文献编码表.md`。没有 `references.bib` 时不另建一套索引，也不为了补字段编造作者、年份、题目、DOI 或摘要。

## 记录范围

编码表里的一行只证明该表写了这些字段。作者为“不详”、标题残缺或没有摘要时，核实状态写明：

- 题录级：只用表中可见的作者、年份和标题。
- 摘要级：读过摘要，未读全文。
- 全文级：读过全文中的对应段落。

不能把“研究方向”栏改写成论文结论。不能根据文件名补方法细节。

## 引用

一项论断可以对应一篇或多篇文献，但标题或已读内容必须覆盖该论断。对不上时写：

```text
[待核文献：具体论断]
```

CiteKey 使用编码表 ID，例如 `A01`。不发明 `Author2024`。待核标记不能留在最终提交稿。

综述按方法族归并：接触算法、界面耦合与桥接、动态断裂、工程算例。不按文献逐篇堆叠。

## 输出

每项论断写：原句或论断、编码表 ID、表中可见的作者年份标题、核实级别、缺什么。
