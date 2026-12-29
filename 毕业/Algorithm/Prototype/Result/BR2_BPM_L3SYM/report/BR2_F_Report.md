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
U_MAX=3.000e-03 Ft=5.000e+02  (temporary verification; not calibration)
ADR016 untouched | event_count==Δbroken retained
```

## Phase-2 Gates (Frozen)

| Gate | Value | Result |
|------|------:|--------|
| Driver OK | — | FAIL |
| Break activity | 0 → 265 | PASS |
| Event exists | 265 | PASS |
| event_count == Δbroken | 265 vs 265 | PASS |
| Census | PP 0+0=0; PF 103+0=103; FF 46+265=311 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=280 step=47 t=4.700e-07 at (1.992e-02,-2.895e-02,-1.514e-03))
        |
        v
Broken Ratio begins to increase  (final=0.6401)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=171  prop≈(-0.489,0.872,-0.026)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 4.70000000e-07 |
| First Break Step | 47 |
| First Break Location (x,y,z) | 1.992287e-02, -2.894641e-02, -1.514283e-03 |
| First Break BondType | 2 |
| Broken Ratio (final) | 6.400966e-01 |
| Largest Connected Broken Cluster | 171 |
| Crack Propagation Direction (unit) | -0.4887, 0.8721, -0.0258 |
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
