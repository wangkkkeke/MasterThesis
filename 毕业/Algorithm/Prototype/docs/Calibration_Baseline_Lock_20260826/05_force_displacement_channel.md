# 05 — 唯一力–位移读取通道

**锁定日期：** 2026-08-26  
**状态：** LOCKED（读数规则）；与 driver NOT READY 叠加 → 执行仍闸住

---

## 原则

1. **每个标定算例只允许一个主通道**读 P（或 F）与 u（或 ε）。  
2. **禁止**主通道与辅助 ledger 混读后拼峰。  
3. 巴西 PureDEM 历史中 `force_displacement.load≈0` 而 `mapx_ledger.P_*` 有值 → 该类 Result **不得**作材料标定主证据（archived 诊断）。

---

## 通道定义（按算例类）

### A. 矩形材料标定（`driver_br2_bpm_cal.c`）— 唯一合法读数

| 量 | 文件 | 列 |
|----|------|-----|
| 曲线 | `{OUT}/sigma_eps.csv` | `uy`, `F_avg`, `eps_a`, `sigma` |
| 力定义 | 代码 `grip_reaction` | `F_avg = 0.5*(|Fbot|+|Ftop|)`，来自 grip 球 `sphere_fy` |
| UCS 汇总 | `{OUT}/E_nu_fit.csv` | `E_model`, `nu_model`, `kn` |
| 拉伸汇总 | `{OUT}/tension_summary.csv` | `Ppeak`, `sigma_t_macro`, `Ft_micro`, `valid` |

辅助打印 / 其他 CSV：**不得**覆盖上表。

### B. 巴西盘 PureDEM / Projection / Proxy（历史与产品）

| 状态 | 说明 |
|------|------|
| **本锁不指定为材料标定主通道** | driver 未 READY；通道不统一 |
| archived | `curve/force_displacement.csv`、`mapx_ledger`、板反力等仅作诊断 |

待 driver 合同满足 DISTANCE+唯一驱动后，须**另发一页**指定巴西唯一 P–u 列名；在此之前禁止巴西峰载写入 Ft\*/E 终值。

---

## 规则

```text
IF case == bpm_cal rect:
    READ ONLY sigma_eps (+ summary csv)
ELSE:
    NOT a calibration-baseline force channel
```
