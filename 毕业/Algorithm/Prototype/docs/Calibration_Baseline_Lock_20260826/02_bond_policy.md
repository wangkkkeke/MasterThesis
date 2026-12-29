# 02 — bond_policy 最终基准

**锁定日期：** 2026-08-26  
**状态：** LOCKED（分层；无灰区）

---

## 两层，禁止合并

| 层 | policy | 含义 | 可否与标定结果混比 |
|----|--------|------|-------------------|
| **A. 产品 / 架构声明** | `CONTACT` = DEFAULT (frozen) | `proto_types.h`；产品/历史架构基线 | **否**（与标定分账） |
| **B. PureDEM 材料标定路径** | **DISTANCE** | 本锁唯一标定拓扑基线 | 标定账本只认此层 |

---

## 标定路径锁定（B）

```text
Calibration path bond_policy := DISTANCE
```

- **不解冻**产品默认 CONTACT。  
- **不改代码**；本文件只规定：一旦进入“材料标定执行”，必须以 DISTANCE 为唯一拓扑基线。  
- CONTACT 路径上的历史强度/断裂数字 → **archived**，不可写入 Ft\*/E_model 终值。

---

## 核实冲突（必须知情）

| 对象 | 实际 policy | 与本锁 B |
|------|-------------|----------|
| `driver_br2_bpm_cal.c` `install_cs_bonds` | **`BOND_POLICY_CONTACT`** | **CONFLICT** |
| `driver_br2_fracture.c` 非 BPM 段 | 常强制 DISTANCE | 接近 B，但≠独立 calib driver |
| BPM pack / 部分 PureDEM | CONTACT | archived / 非本锁标定路径 |

→ 指定 driver 族与锁定标定 policy **不一致** → 见 `04_driver_br2_bpm_cal_readiness.md` → **Calibration Execution = NOT READY**。

---

## 规则

1. 口头或报告中禁止写“默认 CONTACT，标定也差不多”。  
2. 任何标定表头必须含：`bond_policy=DISTANCE (calibration lock)` 或明确标 `NON-BASELINE`。  
3. 解除 CONFLICT 只能靠**新的显式决策**（本锁不授权改码）。
