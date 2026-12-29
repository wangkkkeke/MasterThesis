# 01 — SPACING 最终基准

**锁定日期：** 2026-08-26  
**状态：** LOCKED

---

## 锁定值

| 量 | 锁定值 | 来源 |
|----|--------|------|
| **SPACING** | **0.004** | `Prototype/driver/driver_br2_fracture.c` `#define SPACING 0.004` |
| 派生 R（均匀 SC 路径） | `R = 0.5 * SPACING = 0.002` | 同文件惯例 |
| 派生 kn 工作点（若用配方 `kn=E·SPACING`） | `E=60e9` → `kn=2.4e8` | 数值等价；**kn 本身仍为 CALIBRATABLE** |

---

## 历史（archived，不进新基线）

| 量 | 历史值 | 去向 |
|----|--------|------|
| SPACING | 0.005 | archived |
| R | 0.0025 | archived |
| kn（若 E·sp） | 3.0e8 | archived |

依据：旧 BR2_F / CasePackage 叙事 / Bond_PB 悬臂等多处；**禁止**与 SPACING=0.004 基线混比。

---

## 规则

1. 新标定账本只承认 **SPACING=0.004**。  
2. 引用旧 Result 时必须标注 `SPACING=0.005 (archived)`。  
3. 本锁**不修改**源码；若他处仍写 0.005，视为过期文档，不以之覆盖本锁。  
4. `driver_br2_bpm_cal.c` **无 SPACING 宏**；其 `CAL_KN=2.4e8` 与 `E·0.004` 数值同量，**不得**据此声称“已使用 SPACING 符号基线”（见 driver readiness）。
