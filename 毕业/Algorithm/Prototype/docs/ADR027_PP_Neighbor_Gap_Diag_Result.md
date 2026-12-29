# ADR027 — PP Neighbor Contact-Gap 判据诊断

**状态：** COMPLETE（2026-08-12）  
**固定：** Phase C″ 五档几何 · CONTACT policy · rcut=spacing×1.42 · gap_tol=1e−6·R  
**未改：** packing · Projection · loading · kn/ks · bond force  
**汇总：** `Result/BR2_PP_Neighbor_Gap_Diag/summary_all.csv`

---

## 1. 判据表（每档 12 条）

| 判据 | 含义 |
|------|------|
| API_BASELINE_neighbor | 生产 `neighbor_search_all_pairs` |
| STRICT_gap_le_0 | surface_gap ≤ 0 |
| BASELINE_gap_1e-6R | gap ≤ 1e−6·R |
| GAP_le_*R | gap ≤ k·R |
| LAM_le_* | λ = d/(Ri+Rj) ≤ 阈值 |
| RCUT_search_only | d ≤ rcut（无 gap 门） |

每判据输出：`report/criterion_summary.csv` · `pairs/{criterion}.csv`

---

## 2. 核心结果（n_cand = n_bond）

| pack | min_λ | BASELINE | LAM≤1.005 | LAM≤1.010 | RCUT_only |
|------|-------|----------|-----------|-----------|-----------|
| SC | 1.000 | 199 | 199 | 199 | 377 |
| RSA_LOOSE | 1.006 | 0 | 0 | 2 | 120 |
| RSA_TOUCH | 1.003 | 0 | 3 | 8 | 148 |
| RSA_TOUCH_R09 | 1.001 | 0 | 6 | 10 | 179 |
| DENSE_TOUCH | 1.001 | 0 | 9 | 16 | 144 |

---

## 3. 诊断结论

### (1) BASELINE 与几何 min_λ 的关系

RSA 档 **GEOM PASS** 但 **min_λ≈1.001–1.006** → 最近邻 surface_gap ≈ **(0.1–0.6)%·2R** ≫ gap_tol≈**1e−6·R**。  
故 **合法非相切颗粒在现行 CONTACT 判据下不是 Neighbor** — 与 Phase C″ bond=0 一致。

### (2) 放宽判据后何时出现 Candidate

- **λ≤1.005**：RSA_TOUCH 起出现 3–9 对（仍远少于 SC 的 199）
- **λ≤1.010**：16 对以内
- **RCUT_only**：120–179 对 — 含大 gap 球对，**不是**接触邻域，仅搜索包络

### (3) 对「合法颗粒是否应为 PP neighbor」的回答

**应区分三层：**

```text
GEOM 合法 (overlap=0, λ≥1)
    ≠
CONTACT Neighbor (gap ≤ gap_tol)     ← 当前 Bond 管线
    ≠
RCUT 几何近邻 (d ≤ rcut)           ← 搜索预过滤，非物理接触
```

**合法 RSA 颗粒：** 在 **不修改 packing** 前提下，若 PP Contact 要识别它们，Neighbor 判据需 **显式宽于 gap_tol**（例如 λ 阈值或 gap∝R），且 **与 RCUT-only 脱钩**。

### (4) Contact vs BPM 邻域入口（建议，非实施）

| 路径 | 建议 Neighbor 语义 |
|------|-------------------|
| **Bond-led (现主线)** | 保持 gap_tol 严格相切/近相切 |
| **PP Contact（未来）** | 可诊断性采用 gap ≤ k·R 或 λ≤λ\*（本数据：λ\*≈1.005 起有对） |
| **PP BPM（未来）** | 可与 Contact 共享 Candidate 集，或独立 λ 门；**不应**用 RCUT-only 代替 gap |

---

## 4. 产物

- `driver/driver_br2_pp_neighbor_gap_diag.c` · `make br2_pp_gap_diag`
- `tools/run_pp_neighbor_gap_diag.ps1`
- `Result/BR2_PP_Neighbor_Gap_Diag/{SC,RSA_*}/pairs/*.csv`

*Diagnostic only. No production Neighbor/Bond/Force change.*
