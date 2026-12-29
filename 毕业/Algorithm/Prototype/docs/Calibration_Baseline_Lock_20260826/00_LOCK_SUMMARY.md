# Calibration Baseline Lock — 2026-08-26

**状态：** LOCKED（文档锁；**未改代码 / 未调参 / 未重跑 / 未移动 Result**）  
**前置审计：** `Prototype/Result/Project_State_Audit_20260826/`  
**目的：** 为下一阶段 DEM 材料标定钉死唯一基线；消除路径灰区。

---

## 拍板摘要（本锁唯一有效）

| 项 | 锁定值 | 备注 |
|----|--------|------|
| SPACING | **0.004** | 当前 `driver_br2_fracture.c` 基准；0.005 = archived |
| bond_policy（**标定路径**） | **DISTANCE** | 不解冻产品/架构 CONTACT 声明 |
| Ft | **Ft\* = 待标定材料参数** | 50/500 = archived 诊断档 |
| kn / ks | **CALIBRATABLE** | 非已标定终值 |
| PureDEM calib driver | 指向现有 `br2_bpm_cal` 族 | 核实结果：**CONFLICT / NOT READY**（见下） |
| 历史 Result | **archived evidence only** | 不得混入新基线数字 |

---

## 本目录文件

| 文件 | 内容 |
|------|------|
| `00_LOCK_SUMMARY.md` | 本文件 |
| `01_SPACING.md` | SPACING 最终基准 |
| `02_bond_policy.md` | 标定路径 vs 产品声明 |
| `03_Ft_semantics.md` | Ft 语义与档位 |
| `04_driver_br2_bpm_cal_readiness.md` | driver 核实与 NOT READY |
| `05_force_displacement_channel.md` | 唯一力–位移读数规则 |
| `06_parameter_taxonomy.md` | 材料 vs 数值/离散；kn/ks |
| `07_Calibration_Case_Package.md` | Case Package |
| `08_archived_evidence_rule.md` | 历史结果归档规则 |
| `15_MC_Bond_strength_calibration_protocol.md` | **FROZEN** MC-Bond 强度协议：UCS=220；c_ref/φ_ref 仅宏观参考；禁直接赋 Bond c/φ；禁未标定 Brazilian |

---

## MC-Bond 强度目标（2026-08-26 追加冻结）

| 项 | 锁定 |
|----|------|
| 材料带 | LDB **实验室峰值**（非损伤折减） |
| UCS_target | **220 MPa** |
| c_ref, φ_ref | ~30 MPa, ~59°（**连续体参考包络 only**） |
| Bond c*, φ* | **已锁**：c*=280 MPa，φ*=30°（见 `Result/CALIB_LOCK/`，2026-09-01） |
| MC Brazilian | 协议门 OPEN；**盘心物理验收另线**（不回拧材料） |

详见 `15_MC_Bond_strength_calibration_protocol.md` 与 `Result/CALIB_LOCK/CALIB_TRACK_CLOSEOUT.txt`。

---

## 总闸门

```text
Calibration Baseline Lock = DOC LOCKED
Calibration Execution     = NOT READY
Reason: designated driver family fails unique PureDEM+DISTANCE contract
        (see 04_driver_br2_bpm_cal_readiness.md)
```

在 `04` 中 CONFLICT 未以**显式新决策**解除前：  
**禁止**把任何新跑数写入“已标定材料参数”，禁止混用 archived Ft/SPACING/policy。
