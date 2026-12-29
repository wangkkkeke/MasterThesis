# BR2_G0_F Fracture Acceptance — ADR024 no-BC pack

**Geometry:** Extractor → SC → Clip DELETE; BC=OFF; plate x=[-0.010,+0.010]; face_y0=DEM polar envelope
**Vs BR2_F:** not identity; narrative observables only
**Not:** default driver promote (needs this + prior elastic A/B)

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
| Break activity | 0 → 266 | PASS |
| Event exists | 266 | PASS |
| event_count == Δbroken | 266 vs 266 | PASS |
| Census | PP 508+0=508; PF 44+0=44; FF 39+266=305 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=462 step=6641 t=6.641e-05 at (-2.089e-02,2.227e-02,-6.025e-08))
        |
        v
Broken Ratio begins to increase  (final=0.3104)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=168  prop≈(0.657,-0.754,0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 6.64100000e-05 |
| First Break Step | 6641 |
| First Break Location (x,y,z) | -2.088950e-02, 2.227485e-02, -6.025053e-08 |
| First Break BondType | 2 |
| Broken Ratio (final) | 3.103851e-01 |
| Largest Connected Broken Cluster | 168 |
| Crack Propagation Direction (unit) | 0.6566, -0.7543, 0.0000 |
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
