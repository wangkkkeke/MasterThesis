# 07 — Calibration Case Package（基线锁版）

**锁定日期：** 2026-08-26  
**状态：** PACKAGE LOCKED；**Execution NOT READY**

---

## 1. 包身份

```text
Name:    Calibration Case Package v0 (Baseline Lock)
Date:    2026-08-26
Physics: unchanged (no model edit, no retune, no rerun in this lock)
Driver:  designated br2_bpm_cal family → CONFLICT/NOT READY (doc 04)
```

---

## 2. 唯一基线声明（有效）

| 项 | 值 |
|----|-----|
| SPACING | **0.004** |
| 标定 bond_policy | **DISTANCE** |
| Ft 材料符号 | **Ft\***（无数值锁） |
| kn, ks | **CALIBRATABLE** |
| 历史 0.005 / CONTACT 标定混用 / Ft 50|500 | **excluded** |

---

## 3. 指定算例槽位（合同，非已跑通）

| 槽位 | 意图 | 指定入口（现状） | 就绪 |
|------|------|------------------|------|
| C-E | 弹性 / 宏观 E,ν | `make cal_elastic_ucs` ← `driver_br2_bpm_cal.c` | 源码存在；**policy≠DISTANCE** → NOT READY |
| C-T | 直拉 → Ft\* 映射 | `make cal_tension_scan` ← 同上 | 同上 |
| C-B | 巴西验证（链末端） | 未授予唯一 READY driver | **NOT READY** |
| C-C / C-S | 压缩进阶 / 剪切 | 无锁定驱动 | **NOT READY** |

矩形几何（bpm_cal 实际）：W=0.05 m，H=0.10 m，thickness=0.005 m，φ_target=0.84，R∈[0.0016,0.0024]。  
**注意：** 与巴西盘 SPACING SC 几何不是同一 specimen；在 READY 前不得假装同一 Case。

---

## 4. 读数

- 矩形槽：仅 `sigma_eps.csv` + 对应 summary（见 `05`）。  
- 巴西：本包不设主通道。

---

## 5. 禁止项

1. 改物理模型 / 静默改默认产品 CONTACT。  
2. 为“消 CONFLICT”在本锁范围内改码。  
3. 用 archived BR2_F / band035 / Projection / Ft50|500 覆盖本包数字。  
4. 跳过 C-E/C-T 合同未满足即锁 Ft\*。  
5. 用 mapx 与 load 混峰。

---

## 6. 与审计关系

- 状态审计：`Result/Project_State_Audit_20260826/` = 证据账本。  
- 本 Package = **标定前基线锁**；不替代审计，不推翻 ADR 产品冻结。  
- 产品默认 Proxy / CONTACT 架构声明继续有效；本包只锁**标定路径账本**。

---

## 7. 出口条件（进入真正标定执行）

```text
[ ] doc 04 VERDICT 不再是 CONFLICT/NOT READY（显式新决策）
[ ] 标定路径 bond_policy 实跑 = DISTANCE（或锁已合法修订）
[ ] SPACING=0.004 账本与实跑一致（或无 SPACING 时显式等价声明已批准）
[ ] 唯一 P–u 通道按 case 类写死且实文件存在
[ ] 材料 vs 数值表无 CONFLICT 项未标注
```

全部勾选前：只允许文档与审计；**不允许**宣称材料标定开始完成任一步。
