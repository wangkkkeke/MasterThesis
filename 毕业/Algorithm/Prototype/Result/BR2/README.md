# Result/BR2 — Field Dictionary（Elastic）

**Case:** Brazilian symbiotic elastic（ADR015 Plate）  
**Observation Spec:** `docs/BR2_ObservationSpec.md`  
**Acceptance:** `docs/BR2_Elastic_Acceptance.md`（gates unchanged）

Elastic stage: **no crack / peak-strength claims**. `*_broken` columns stay 0.

---

## Directory

```text
curve/     history, DAT, force_displacement, bond_history
monitor/   CenterStress；P1 probe_mid / probe_surface
vtk/       Solid / Particle / Bond / InterfaceBond / Crack / Plate frames
events/    bond_break.csv（header only in elastic）
report/    BR2_Report.md
debug/     console.txt
```

---

## `curve/force_displacement.csv`

| Column | Meaning |
|--------|---------|
| step | Time step index |
| time | Simulation time [s] |
| disp | Platen travel \|u_top\|+\|u_bot\| from plate_motion [m] |
| load | Derived Load = 0.5·(\|R_top\|+\|R_bot\|) [N] — **not** a force BC |
| reaction_top | Measured top plate penalty reaction [N] |
| reaction_bottom | Measured bottom plate penalty reaction [N] |
| residual | \|R_top−R_bot\|/max(R) |

**Planned Fig:** Fig5-8 Load–Displacement；Fig5-13 Reaction Balance.

---

## `curve/bond_history.csv`

| Column | Meaning |
|--------|---------|
| PP_total / PF_total / FF_total | Bond count by topology |
| PP_alive / PF_alive / FF_alive | Not broken（含 PP 的力-INACTIVE 拓扑键） |
| PP_broken / PF_broken / FF_broken | `BOND_BROKEN`（elastic → 0） |

Note: PP 在 `bond_create` 中为力 INACTIVE（只保留拓扑）；弹性阶段仍应 `alive == total`。

**Planned Fig:** Fig5-10 Bond Statistics（elastic flatline；fracture → Broken Ratio）.

---

## `curve/history.csv`

| Column | Meaning |
|--------|---------|
| load, disp | Same as force_displacement |
| reaction_top/bottom, residual | Same |
| KE, SE, TotalEnergy | Kinetic / strain(+bond) / sum |
| PF_force, FF_force | Σ\|Fn\| on active PF / FF bonds |
| PF_active | Count of PF bonds with \|Fn\| > floor |
| bond_break | Dynamic break count（elastic → 0） |
| gap_u_max | Max PF displacement jump |
| tx_ok, pfa_ok, bal_ok | Sample flags（1/0）for Layer2 windows |

**Planned Fig:** Fig5-9 PF Active Ratio（from `PF_active` vs time）.

---

## `monitor/CenterStress.csv`

Near FEM–DEM band probe（geometric center is DEM void）.  
Absolute Hondros vs plate-P is **not** a BR2 gate（see A1 for quantitative Hondros）.

| Column | Meaning |
|--------|---------|
| P | Same load definition |
| sxx_fem, syy_fem | Mean Voigt stress in probe window |
| sxx_hondros, syy_hondros | Center analytic from P |
| err_t, err_c, err_ratio | Relative errors / ratio error |
| n_tet | Probe tet count |

---

## `monitor/probe_mid.csv` / `probe_surface.csv`（P1）

Diameter line probe vs Hondros（Irazu Fig.9 style）.

| Column | Meaning |
|--------|---------|
| distance | y along loading [m] |
| y_over_R | y/R |
| sigma_xx / sigma_yy | FEM mean Voigt in window |
| sigma_*_hondros | Analytic on diameter（α=25°） |
| n_tet | Samples in window（0 = empty） |
| x_probe / z_probe | Probe line location |

BR2: `x_probe = BAND + 0.5·spacing`（x=0 is DEM void）. A1: `x_probe ≈ 0`.

**Planned Fig:** Fig5-9b Stress along diameter.

---

## VTK

| File | Use |
|------|-----|
| `Solid_step_*.vtk` | Displacement / mesh（Fig5-11） |
| `stress_step_*.vtk` | CELL σxx/σyy/σxy contour（P2） |
| `Particle_step_*.vtk` | Proxy / Free |
| `Bond_step_*.vtk` | Bond topology |
| `InterfaceBond_step_*.vtk` | PF-focused view（same writer, distinct name） |
| `Crack_step_*.vtk` | Reserved name；elastic = bond dump, not fracture claim |
| `Plate_step_*.vtk` | Phys 4/5 display-only rigid plates（moves with `cur_offset`） |

---

## Loading note

Displacement-controlled rigid platen + penalty contact.  
`load` in CSV is **measured average reaction**, not a prescribed force.

---

## How to plot quickly

1. P–u: `force_displacement.csv` → `load` vs `disp`  
2. Balance: `reaction_top` & `reaction_bottom` vs `time`  
3. Bond: `PF_alive` / `PF_total` vs `time`（elastic ≈ 1）  
4. ParaView: open `vtk/Solid_step_*.vtk` series  
5. Diameter stress: `probe_mid.csv` / `probe_surface.csv` → σ vs `y_over_R`  
6. Contour: `vtk/stress_step_*.vtk` → color by `sigma_xx` 
