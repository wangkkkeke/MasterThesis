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
| Break activity | 0 → 169 | PASS |
| Event exists | 169 | PASS |
| event_count == Δbroken | 169 vs 169 | PASS |
| Census | PP 0+0=0; PF 21+7=28; FF 150+162=312 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=102 step=1832 t=1.832e-05 at (6.425e-03,2.714e-02,9.983e-06))
        |
        v
Broken Ratio begins to increase  (final=0.4971)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=60  prop≈(-0.251,-0.968,-0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 1.83200000e-05 |
| First Break Step | 1832 |
| First Break Location (x,y,z) | 6.425362e-03, 2.713551e-02, 9.982545e-06 |
| First Break BondType | 2 |
| Broken Ratio (final) | 4.970588e-01 |
| Largest Connected Broken Cluster | 60 |
| Crack Propagation Direction (unit) | -0.2511, -0.9680, -0.0004 |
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
