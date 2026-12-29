# ADR027 — Phase C′：Region-aware Packing + Geometry Validation

**状态：** COMPLETE（2026-08-12）  
**目标：** strip 内 t=0 无重叠（`overlap=0`, `min_λ≥1`），同一 Neighbor→Bond 管线  
**汇总：** `Result/BR2_Projection_PhaseC_RA/summary.csv`

---

## 1. 方法

- **RSA-RA / DENSE-RA：** `inside_strip_dem_iface` 回调（DEM+INTERFACE + 盘内 Rd−R），不再「全域 RSA → 裁剪」
- **薄 z 板：** `z∈[−1e-6,1e-6]`，避免 `z=0` 压扁导致 xy 重叠
- **硬门 GEOM_GATE：** `overlap_pairs=0` 且 `min_lambda≥1`
- **SC：** 原 clip 流程（对照）

---

## 2. 结果

| Case | GEOM_GATE | n | init_ov | min_λ | bond | Z | max_δ_ss | 首裂 | M1 |
|------|-----------|---|---------|-------|------|---|----------|------|-----|
| SC | PASS | 112 | 0 | 1.00 | 199 | 3.55 | 8.6e-5 | r/Rd=0.71 | PASS |
| RSA-RA | PASS | 80 | 0 | 1.006 | **0** | 0 | 2.5e-4 | 无键 | FAIL |
| DENSE-RA | PASS | 87 | 0 | 1.001 | **0** | 0 | 5.7e-4 | 无键 | FAIL |

---

## 3. 结论

### 几何层（本节点目标）

**PASS。** 三档均 `GEOM_GATE=PASS`。  
Phase C 中 RSA/DENSE 的初态重叠来自 **生成→裁剪流程**（含薄 z 压扁），不是「随机算法必然重叠」。

### 力学/嵌入对比（尚不能闭合）

RSA-RA / DENSE-RA 在 strip 内 **过疏**：`min_λ≈1` 但 **n_bond=0**（CONTACT+rcut 下无邻接），无法首裂、无法与 SC 做断裂对照。  
动态 δ 虽低于 Phase C 坏 RSA（2.2e-3），但仍高于 SC，且 **无键网** 使峰值/load 路径不可比。

### 与 Phase C 关系

| | Phase C RSA | Phase C′ RSA-RA |
|--|-------------|-----------------|
| init overlap | 11 | **0** |
| max_δ_ss | 2.2e-3 | 2.5e-4 |
| bonds | 11 | 0 |

---

## 4. 停靠点

> **Phase C′ PASS — Geometry gate closed; packing optimization / fair RSA-vs-SC mechanics not closed.**

下一步（若继续）：在 **GEOM_GATE PASS** 前提下，保证随机堆积 **Z>0**（更小 R、调 rcut/gap、或条带内密填策略），再比动态 penetration。

---

## 5. 产物

- 驱动：`driver/driver_br2_projection_phase_c_ra.c` · `make br2_proj_phase_c_ra`
- 脚本：`tools/run_phase_c_ra.ps1`
- OUT：`Result/BR2_Projection_PhaseC_RA_{SC,RSA,DENSE}/`
- 每档：`report/geometry_gate.csv`
