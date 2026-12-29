# 08 — 历史结果 Archived Evidence 规则

**锁定日期：** 2026-08-26  
**状态：** LOCKED  
**动作：** **不移动、不重命名**任何 `Result/` 目录；仅规定引用纪律。

---

## 规则

1. `Prototype/Result/` 下截至本锁之前的全部实验目录 = **archived evidence**。  
2. archived 可用于：失败链、归因、对比、论文方法史。  
3. archived **不可用于**：新标定基线表的“当前值”列、Ft\* 终值、E 已标定声明。  
4. 引用格式必须带标签，例如：

```text
(archived) Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_m1_brk_s20260819u
           Ft=500 diagnostic; SPACING per then-driver; not calibration baseline
```

5. 本锁目录与 `Result/Project_State_Audit_20260826/` 是**元数据**；不是物理新基线跑数。  
6. 未来若产生符合 Lock 的新 OUT，必须使用**新目录名**（含日期或 `calib_` 前缀约定由后续决策定）；禁止覆盖 archived。

---

## 明确列入 archived 的冲突档（示例，非穷尽）

| 类 | 示例 | 原因 |
|----|------|------|
| SPACING=0.005 | 旧 BR2_F / Bond_PB 叙事 | 非 0.004 锁 |
| Ft=50 / 500 | Projection / PureDEM 诊断 | 非 Ft\* |
| CONTACT 标定混用 | bpm_cal 实际 CONTACT 历史跑数 | 与锁 DISTANCE 分账 |
| 巴西端区首裂族 | band035 / fulldisk / Projection M2 | 观测/诊断，非材料锁 |
| 磁盘 C0 tip_rel≈43.5 | V2 gap 重跑 | 非 V1 悬臂冻结 |
| mapx 有力 / load=0 | 部分 PureDEM | 通道不合格 |

---

## 一句话

**历史 Result 全部冻结为证据柜；新基线只认本 Lock 文档声明，不认柜中数字自动升级。**
