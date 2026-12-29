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
U_MAX=5.000e-04 Ft=5.000e+01  (temporary verification; not calibration)
ADR016 untouched | event_count==Δbroken retained
```

## Phase-2 Gates (Frozen)

| Gate | Value | Result |
|------|------:|--------|
| Driver OK | — | PASS |
| Break activity | 0 → 52 | PASS |
| Event exists | 52 | PASS |
| event_count == Δbroken | 52 vs 52 | PASS |
| Census | PP 352+0=352; PF 1+37=38; FF 161+15=176 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=193 step=162303 t=1.623e-03 at (-1.227e-02,4.496e-02,1.829e-05))
        |
        v
Broken Ratio begins to increase  (final=0.0919)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=3  prop≈(0.279,-0.960,-0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 1.62303000e-03 |
| First Break Step | 162303 |
| First Break Location (x,y,z) | -1.226814e-02, 4.496269e-02, 1.828842e-05 |
| First Break BondType | 1 |
| Broken Ratio (final) | 9.187279e-02 |
| Largest Connected Broken Cluster | 3 |
| Crack Propagation Direction (unit) | 0.2787, -0.9604, -0.0004 |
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
