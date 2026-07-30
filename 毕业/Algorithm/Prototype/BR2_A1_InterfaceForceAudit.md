# BR2-A.1 — Interface Force Audit（验收规范 · FROZEN）

**状态：** Design Frozen（2026-07-22）  
**前置：** BR2-A 首轮 FAIL（`BR2_A_LoadPath_Analysis.md`）  
**纪律：** **只观察，不修复**。禁止改 rcut / bond_create / InterfaceBond / kn / Wall / dt / damping / packing。

---

## 1. 验收问题

不回答「怎么让 DEM 承力」，而回答：

> 当前 Proxy–Free 网络是否具备承担 Brazilian 裂纹带传力的基本条件？

区分：

| 情形 | 含义 |
|------|------|
| 拓扑不足 | `N_PF` 过少 → Case A |
| 有力学键但传力弱 | `N_PF` 够、平衡 PASS、`η` 小 → Case B |
| Bond 数学错误 | `PF_force_balance_error` 大 → Case C |
| 界面传力可接受 | Case D → 可进 BR2-B |

---

## 2. 输出目录

```
Result/BR2_A1/
  curve/interface_force.csv
  topology/pf_bond_stat.csv
  geometry/pf_gap.csv
  geometry/pf_spatial_stepXXXXX.csv   (平台期快照)
  log/report.txt
```

---

## 3. 统计量（列名冻结）

### 3.1 `topology/pf_bond_stat.csv`

```csv
step,N_PF,N_FF,N_PP
```

### 3.2 `geometry/pf_gap.csv`

```csv
step,PF_gap_min,PF_gap_mean,PF_gap_max,gap_lt_tol,gap_lt_11R
```

`gap` = 球心距 − 2R（面间隙）；`gap_lt_tol` 用 `proto_bond_gap_tol`；`gap_lt_11R` 用 `gap < 1.1*R`。

### 3.3 `curve/interface_force.csv`

```csv
step,time,wall,F_proxy_bond,F_free_bond,F_map,PF_force_balance_error,PF_force_transfer_ratio,N_PF
```

| 列 | 定义 |
|----|------|
| `F_proxy_bond` | PF 键在 Proxy 侧力矢量和的模 |
| `F_free_bond` | PF 键在 Free 侧力矢量和的模 |
| `F_map` | Mapping 后 Proxy 反力映射到节点的模和 |
| `PF_force_balance_error` | \(\|\sum F_p+\sum F_f\|/( \|\sum F_p\|+\epsilon)\) |
| `PF_force_transfer_ratio` | η = \(\|F_\mathrm{free,PF}\| / \|F_\mathrm{wall}\|\) |

### 3.4 `geometry/pf_spatial_step*.csv`

```csv
bond_id,proxy_id,free_id,cx,cy,cz,force_mag,gap
```

---

## 4. Report 四问

| # | 问题 | 判据 |
|---|------|------|
| Q1 | PF 网络存在吗？ | `N_PF > 0` → YES |
| Q2 | PF 力学守恒？ | `PF_force_balance_error < 1e-8` → PASS |
| Q3 | PF 传宏观载荷？ | `η = ?` |
| Q4 | 失败类型？ | Case A / B / C / D |

### Case 分类（平台期末快照）

| Case | 条件 |
|------|------|
| **A** | `N_PF < N_PF_MIN`（默认 4） |
| **C** | `PF_force_balance_error >= 1e-6` |
| **B** | `N_PF` 够、平衡 PASS、`η < 0.05` |
| **D** | `N_PF` 够、平衡 PASS、`η >= 0.05` |

---

## 5. 实现入口

```
make br2_a1
proto_br2_a1.exe
```

驱动：`driver/driver_br2_a1_interface_force_audit.c`  
配置：BR1.3 + `coupling_step` SYNC（与 BR2-A 相同）。

---

## 6. 边界

- 不修改 BR2-A 冻结 CSV 十列  
- BR2-B 在 BR2-A.1 报告 Case 分类前不得启动
