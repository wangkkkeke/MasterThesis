# BR2_G0_F Fracture Acceptance — ADR024 no-BC pack

**Geometry:** Extractor → SC → Clip DELETE; BC=OFF; plate x=[-0.010,+0.010]; face_y0=DEM polar envelope
**Vs BR2_F:** not identity; narrative observables only
**Not:** default driver promote (needs this + prior elastic A/B)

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
| Break activity | 0 → 581 | PASS |
| Event exists | 581 | PASS |
| event_count == Δbroken | 581 vs 581 | PASS |
| Census | PP 980+0=980; PF 132+0=132; FF 0+581=581 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=558 step=156 t=1.560e-06 at (-1.049e-02,-4.351e-02,5.489e-06))
        |
        v
Broken Ratio begins to increase  (final=0.3432)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=168  prop≈(0.235,0.972,-0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 1.56000000e-06 |
| First Break Step | 156 |
| First Break Location (x,y,z) | -1.048512e-02, -4.350505e-02, 5.488522e-06 |
| First Break BondType | 2 |
| Broken Ratio (final) | 3.431778e-01 |
| Largest Connected Broken Cluster | 168 |
| Crack Propagation Direction (unit) | 0.2347, 0.9721, -0.0000 |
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
