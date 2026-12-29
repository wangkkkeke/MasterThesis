# BR2 Fracture Report — Phase 3 Physical Observation

**Definition:** `docs/BR2_Fracture_Definition.md`
**Verdict class:** Layer3 Observation Complete (not Fracture Validation PASS)

## Phase status

| Phase | Role | Status |
|-------|------|--------|
| 1 | Definition | Frozen |
| 2 | Observation Pipeline | FAIL (Frozen) |
| 3 | Physical Observation & Visualization | INCOMPLETE |

```text
U_MAX=3.000e-03 Ft=1.000e+12  (temporary verification; not calibration)
ADR016 untouched | event_count==Δbroken retained
```

## Phase-2 Gates (Frozen)

| Gate | Value | Result |
|------|------:|--------|
| Driver OK | — | PASS |
| Break activity | 0 → 0 | FAIL |
| Event exists | 0 | FAIL |
| event_count == Δbroken | 0 vs 0 | PASS |
| Census | PP 0+0=0; PF 125+0=125; FF 485+0=485 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (not observed)
        |
        v
Broken Ratio begins to increase  (final=0.0000)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=0  prop≈(0.000,0.000,0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | -1.00000000e+00 |
| First Break Step | -1 |
| First Break Location (x,y,z) | 0.000000e+00, 0.000000e+00, 0.000000e+00 |
| First Break BondType | -1 |
| Broken Ratio (final) | 0.000000e+00 |
| Largest Connected Broken Cluster | 0 |
| Crack Propagation Direction (unit) | 0.0000, 0.0000, 0.0000 |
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

**Layer3 Observation Complete: NO**

Peak load / crack angle / experiment match remain out of Phase-3 hard gates.
