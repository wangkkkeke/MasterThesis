# 03 — Ft 语义与档位

**锁定日期：** 2026-08-26  
**状态：** LOCKED

---

## 唯一语义

| 符号 | 语义 | 状态 |
|------|------|------|
| **Ft\*** | 待标定的**材料**拉伸键强参数 | **CALIBRATABLE / 未锁定数值** |
| Ft=50 | 历史管线/Projection 诊断档 | **archived** |
| Ft=500 | 历史 PureDEM / L3PP 诊断档（源码注释 not calibration） | **archived** |
| Ft=1e12 | immortal / 弹性窗 | **数值开关**，非材料 |

```text
Ft*  ≠  50
Ft*  ≠  500
50/500 不得写入“已标定材料强度”
```

---

## 报告纪律

1. 新标定输出只允许出现 **Ft\***（或扫描表中的候选值，且标注 `candidate, not locked`）。  
2. 引用旧 run 必须写：`Ft=50 (archived diagnostic)` 或 `Ft=500 (archived diagnostic)`。  
3. 源码中现有 `FT_BREAK` 宏保持不动（本锁不改码）；**账本解释权以本文件为准**。

---

## 与目标强度

- 历史 `SIGMA_T_TARGET=6.9e6`（LDB）= **对比目标**，不是已验收材料终值。  
- 巴西 BTS 等**不得**在未过裂纹物理门前反锁 Ft\*。
