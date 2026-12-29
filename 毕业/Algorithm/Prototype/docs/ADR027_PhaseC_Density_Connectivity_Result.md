# ADR027 — Phase C″：Density / Connectivity 结果

**状态：** COMPLETE（观测）· **连通性未闭合**（2026-08-12）  
**汇总：** `Result/BR2_Projection_PhaseC_Density/summary.csv`

---

## 1. 硬门（不变）

`overlap=0` · `min_λ≥1` — **五档全部 PASS**

## 2. 对照

| pack | n | min_λ | bond | Z | max_δ_ss | GEOM | 首裂 |
|------|---|-------|------|---|----------|------|------|
| SC | 112 | 1.00 | 199 | 3.55 | 8.6e-5 | PASS | r/Rd=0.71 |
| RSA_LOOSE | 80 | 1.006 | 0 | 0 | 2.5e-4 | PASS | 无 |
| RSA_TOUCH | 87 | 1.003 | 0 | 0 | 6.0e-4 | PASS | 无 |
| RSA_TOUCH_R09 | 108 | 1.001 | 0 | 0 | 1.8e-3 | PASS | 无 |
| DENSE_TOUCH | 87 | 1.001 | 0 | 0 | 5.7e-4 | PASS | 无 |

---

## 3. 结论

### GEOM 层

仍闭合。`min_center_lambda` 从 LOOSE→TOUCH、提高 n_target、R×0.9 均保持合法初态。

### 连通性（本节点核心）

**未解决。** 全部 RSA 档 `n_cand=0` · `bond=0`。

原因（机制，非 Bond 管线 bug）：

```text
CONTACT 建键：surface_gap = d−2R ≤ gap_tol ≈ 1e−6·R
RSA-RA 实际：min_λ ≈ 1.001–1.006 → gap ≈ (0.1–0.6)%·2R ≫ gap_tol
```

即：**几何合法（无重叠）≠ CONTACT 意义下的“接触可建键”**。  
SC 因规则格点 `min_λ=1` 天然满足；RSA 在 strip 内即使允许相切采样，随机序仍留 ~0.3% 间隙。

### 动态嵌入（合法初态内）

RSA_TOUCH 系列 δ 仍高于 SC，但低于 Phase C 坏 RSA（2.2e-3）。**不能**据此说 RSA 优于 SC。

---

## 4. 停靠点

> **Phase C″ PASS（观测）— GEOM 门保持；region-aware RSA 在固定 CONTACT+gap_tol 下未能形成 bond 网络。**

已回答：调 `min_center_lambda`/n_target/R 能否在 **GEOM PASS** 下提高填充？  
→ 可提高 n（R09→108），但 **bond 仍为 0**。

未回答：随机/致密是否在力学上可优于 SC（需先有连通 DEM 网络）。

---

## 5. 若继续（非本阶段）

在 **不改 Bond/Contact 主线** 前提下，候选方向：

1. **Jittered-SC / 格点微扰**（region-aware，目标 min_λ→1.0）
2. **Pack-to-contact 后处理**（仅几何 snap，overlap 仍=0）
3. 单独标定 **gap_tol 与 packing 目标间隙** 的匹配（诊断，非改主线）

---

## 6. 产物

- `packing_generate_rsa_region_minlambda()` · `packing/packing_rsa.c`
- `driver/driver_br2_projection_phase_c_density.c` · `tools/run_phase_c_density.ps1`
- OUT：`Result/BR2_Projection_PhaseC_Density_*/`
