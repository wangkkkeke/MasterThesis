# BR2_G0_P2 Classical Brazilian (α=10°) — contact arc scan

**Role:** Experiment P2 (not default). Baseline remains `Result/BR2_G0_F`. Does not overwrite P1.
**Scientific Q:** How to approach Hondros-field characteristics under FEM–DEM symbiotic disc?
**Not:** recovery of continuum Hondros closed form.
**Delta only vs G0:** face_y0=±Rd; contact half-width `Rd·sin(α)`; display seat+width match; α=10°.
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
| Break activity | 0 → 91 | PASS |
| Event exists | 91 | PASS |
| event_count == Δbroken | 91 vs 91 | PASS |
| Census | PP 362+0=362; PF 17+19=36; FF 57+72=129 | PASS |

## P2 Classical gates (informative)

Goal: **approach** Hondros-field characteristics (not recover continuum solution).

| Gate | Value | Criterion | Result |
|------|------:|-----------|--------|
| α (contact half-angle) | 10° | fixed | info |
| Early breaks N | 20 | first 20 by step | info |
| **A Polar crush** | polar_frac=0.200 | <20% in |y|>=0.80 Rd | **FAIL** |
| B Centroid y/Rd | 0.632 | near 0 preferred | info |
| C Lateral share | 0.000 | high preferred | info |

CSV: `monitor/p2_gates.csv`, `monitor/p2_early_breaks.csv`

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=233 step=55018 t=5.502e-04 at (-7.693e-03,4.166e-02,2.500e-03))
        |
        v
Broken Ratio begins to increase  (final=0.1727)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=37  prop≈(0.197,-0.980,-0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 5.50180000e-04 |
| First Break Step | 55018 |
| First Break Location (x,y,z) | -7.693278e-03, 4.166474e-02, 2.500002e-03 |
| First Break BondType | 2 |
| Broken Ratio (final) | 1.726755e-01 |
| Largest Connected Broken Cluster | 37 |
| Crack Propagation Direction (unit) | 0.1975, -0.9803, -0.0000 |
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
