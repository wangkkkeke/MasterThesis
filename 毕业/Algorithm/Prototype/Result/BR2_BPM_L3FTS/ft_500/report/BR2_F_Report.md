# BR2 Fracture Report — Phase 3 Physical Observation

**Definition:** `docs/BR2_Fracture_Definition.md`
**Verdict class:** Layer3 Observation Complete (not Fracture Validation PASS)

## Phase status

| Phase | Role | Status |
|-------|------|--------|
| 1 | Definition | Frozen |
| 2 | Observation Pipeline | PASS (Frozen) |
| 3 | Physical Observation & Visualization | COMPLETE |

```text
U_MAX=3.000e-03 Ft=5.000e+02  (temporary verification; not calibration)
ADR016 untouched | event_count==Δbroken retained
```

## Phase-2 Gates (Frozen)

| Gate | Value | Result |
|------|------:|--------|
| Driver OK | — | PASS |
| Break activity | 0 → 248 | PASS |
| Event exists | 248 | PASS |
| event_count == Δbroken | 248 vs 248 | PASS |
| Census | PP 0+0=0; PF 11+92=103; FF 155+156=311 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=120 step=1325 t=1.325e-05 at (-7.274e-03,-2.732e-02,2.804e-07))
        |
        v
Broken Ratio begins to increase  (final=0.5990)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=118  prop≈(-0.936,-0.346,0.071)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 1.32500000e-05 |
| First Break Step | 1325 |
| First Break Location (x,y,z) | -7.274017e-03, -2.732092e-02, 2.803917e-07 |
| First Break BondType | 2 |
| Broken Ratio (final) | 5.990338e-01 |
| Largest Connected Broken Cluster | 118 |
| Crack Propagation Direction (unit) | -0.9357, -0.3456, 0.0706 |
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
