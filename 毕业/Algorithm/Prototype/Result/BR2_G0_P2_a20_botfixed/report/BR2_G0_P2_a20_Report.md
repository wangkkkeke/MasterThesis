# BR2_G0_P2 Classical Brazilian (α=20°) — contact arc scan

**Role:** Experiment P2 (not default). Baseline remains `Result/BR2_G0_F`. Does not overwrite P1.
**Scientific Q:** How to approach Hondros-field characteristics under FEM–DEM symbiotic disc?
**Not:** recovery of continuum Hondros closed form.
**Delta only vs G0:** face_y0=±Rd; contact half-width `Rd·sin(α)`; display seat+width match; α=20°.
**Unchanged:** packing, Ft, T_ramp, U_MAX, bond break criterion, dual-plate motion (same G0).
**Contrast P1:** P1 = local DEM contact / force-chain; P2 = geometric boundary + finite arc.

## Phase status

| Phase | Role | Status |
|-------|------|--------|
| 1 | Definition | Frozen |
| 2 | Observation Pipeline | PASS (Frozen) |
| 3 | Physical Observation & Visualization | COMPLETE |

```text
U_MAX=3.000e-03 Ft=5.000e+01  (temporary verification; not calibration)
ADR016 untouched | event_count==Δbroken retained
```

## Phase-2 Gates (Frozen)

| Gate | Value | Result |
|------|------:|--------|
| Driver OK | — | PASS |
| Break activity | 0 → 104 | PASS |
| Event exists | 104 | PASS |
| event_count == Δbroken | 104 vs 104 | PASS |
| Census | PP 362+0=362; PF 0+36=36; FF 61+68=129 | PASS |

## P2 Classical gates (informative)

Goal: **approach** Hondros-field characteristics (not recover continuum solution).

| Gate | Value | Criterion | Result |
|------|------:|-----------|--------|
| α (contact half-angle) | 20° | fixed | info |
| Early breaks N | 20 | first 20 by step | info |
| **A Polar crush** | polar_frac=0.000 | <20% in |y|>=0.80 Rd | **PASS** |
| B Centroid y/Rd | 0.347 | near 0 preferred | info |
| C Lateral share | 1.000 | high preferred | info |

CSV: `monitor/p2_gates.csv`, `monitor/p2_early_breaks.csv`

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=344 step=303 t=3.030e-06 at (1.088e-02,3.702e-02,2.507e-03))
        |
        v
Broken Ratio begins to increase  (final=0.1973)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=34  prop≈(-0.262,-0.965,-0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 3.03000000e-06 |
| First Break Step | 303 |
| First Break Location (x,y,z) | 1.088171e-02, 3.702496e-02, 2.506808e-03 |
| First Break BondType | 1 |
| Broken Ratio (final) | 1.973435e-01 |
| Largest Connected Broken Cluster | 34 |
| Crack Propagation Direction (unit) | -0.2622, -0.9650, -0.0001 |
| Crack VTK | YES (broken-bond PolyData) |

CSV: `monitor/layer3_observations.csv`

## Planned Figures（ObservationSpec closure）

| Figure | Source |
|--------|--------|
| Fig. A Force–Displacement | `curve/force_displacement.csv` |
| Fig. B Broken Ratio | `curve/broken_ratio.csv` |
| Fig. C Crack VTK | `vtk/Crack_step_*.vtk` |
| Fig. D First Break Timeline (optional) | `events/bond_break.csv` |

## Exports

| Channel | Present |
|---------|:-------:|
| bond_history.csv | YES |
| broken_ratio.csv | YES |
| events/bond_break.csv | YES |
| force_displacement.csv | YES |
| Crack_step_*.vtk (broken PolyData) | YES |
| layer3_observations.csv | YES |

## Case amplitude note

**Temporary verification parameters. Not used for material calibration.**

**Layer3 Observation Complete: YES**

Peak load / crack angle / experiment match remain out of Phase-3 hard gates.
