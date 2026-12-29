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
U_MAX=3.000e-03 Ft=5.000e+01  (temporary verification; not calibration)
ADR016 untouched | event_count==Δbroken retained
```

## Phase-2 Gates (Frozen)

| Gate | Value | Result |
|------|------:|--------|
| Driver OK | — | FAIL |
| Break activity | 0 → 358 | PASS |
| Event exists | 358 | PASS |
| event_count == Δbroken | 358 vs 358 | PASS |
| Census | PP 0+0=0; PF 0+103=103; FF 56+255=311 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=315 step=194 t=1.940e-06 at (-4.368e+04,-1.200e+05,3.530e+04))
        |
        v
Broken Ratio begins to increase  (final=0.8647)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=228  prop≈(-0.999,0.015,-0.035)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 1.94000000e-06 |
| First Break Step | 194 |
| First Break Location (x,y,z) | -4.368406e+04, -1.200246e+05, 3.530235e+04 |
| First Break BondType | 2 |
| Broken Ratio (final) | 8.647343e-01 |
| Largest Connected Broken Cluster | 228 |
| Crack Propagation Direction (unit) | -0.9993, 0.0145, -0.0354 |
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
