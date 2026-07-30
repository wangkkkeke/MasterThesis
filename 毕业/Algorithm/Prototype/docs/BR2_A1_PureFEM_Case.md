# BR2-A1 — Pure FEM Brazilian vs Hondros

**Status:** Accepted (Validated) — ratio err≈3.7%; see Report  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/BR2_A1_PureFEM_Case.md`

**Related:** `docs/BR2_CasePackage.md`（共生盘案卷）、`docs/BR2_Elastic_Acceptance.md`（不推翻）

---

## Purpose

> Provide a **quantitative** center-stress anchor against Hondros using a **pure FEM** disc under the **same ADR015 Rigid Plate** loading recipe as BR2 — without DEM void / Proxy / Bond.

BR2 symbiotic center is DEM void → absolute Hondros not a gate.  
A1 answers: **can Prototype FEM + Plate recover Brazilian center stress at all?**

---

## Configuration

| Item | Value |
|------|------:|
| Mesh | `gmsh/brazilian/disk_br15.msh` |
| FEM Physical IDs | **1, 2, 3**（条带也当 FEM，圆心可采样） |
| Spheres / Bond | **None** |
| Loading | ADR015 Rigid Plate Contact（与 BR2 同 `kn`/`disp`/`T_RAMP`/`gap`） |
| E, ν, ρ | 60 GPa, 0.20, 2000 |
| dt / LAG | 1e-8 / LAG-style pure FEM step（advance → apply plate → fem_step） |

---

## Probe & Analytic

Center window: `|x| < 0.1 Rd`, `|y| < 0.1 Rd`

```text
P      = 0.5 * (|R_top| + |R_bot|)
σ_t^a  =  2 P / (π D t)
σ_c^a  = -6 P / (π D t)
ratio^a = -1/3
```

Report: `err_t`, `err_c`, `err_ratio`（**观察指标**，不改 BR2 Acceptance）。

Also export diameter profile `monitor/SigmaXx_profile_y0.csv`（可选趋势）。

---

## Outputs

```text
Result/BR2_A1/
  curve/history.csv
  monitor/CenterStress.csv
  monitor/SigmaXx_profile_y0.csv
  vtk/Solid_step_*.vtk
  report/BR2_A1_Report.md
  debug/console.txt
```

---

## Success (A1)

```text
Converged + residual OK
Center FEM sxx opposite sign to syy (tension vs compression)
err_ratio meaningfully small OR documented contact/P caveat
```

Absolute `err_t < X%` is **aspirational**; if plate–P scale still wrong, document and proceed to A2 profile / seating fix — do **not** patch `contact_plate` in this task.
