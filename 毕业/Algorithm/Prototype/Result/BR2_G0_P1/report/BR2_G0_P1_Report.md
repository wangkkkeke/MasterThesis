# BR2_G0_P1 Plate-B A/B — DEM envelope + fixed bottom

**Role:** Experiment B (not default). Compare vs `Result/BR2_G0_F` (A).
**Pack:** same ADR024 Extractor→SC→Clip; BC=OFF.
**Delta only:** (1) face_y0 = DEM y_top/y_bot; (2) bottom u=0, top -U_MAX; (3) contact/display half-width = DEM envelope x_half (not full ±Rd); (4) VTK seat = face match (seat+cur_offset).
**Unchanged:** packing, bond, Ft, contact algorithm.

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
| Break activity | 0 → 146 | PASS |
| Event exists | 146 | PASS |
| event_count == Δbroken | 146 vs 146 | PASS |
| Census | PP 362+0=362; PF 3+33=36; FF 16+113=129 | PASS |

## Expected Physical Narrative（Informative — Observed）

```text
Elastic loading
        |  Observe: P–u rises; Broken Ratio flat
        v
First bond break observed  (id=233 step=438 t=4.380e-06 at (-1.196e-02,3.832e-02,2.500e-03))
        |
        v
Broken Ratio begins to increase  (final=0.2770)
        |
        v
Discrete crack becomes visually identifiable
        |  Observe: Crack_step_*.vtk broken-bond PolyData
        v
Crack propagates through additional bond failures
        |  Observe: cluster_max=109  prop≈(0.276,-0.961,0.000)
        v
Post-peak response (if observed in force_displacement.csv)
```

All steps are **Observed / May**; none are Must / PASS gates.

## Layer3 Observations（no numeric gates）

| Observation | Value |
|-------------|------:|
| First Break Time | 4.38000000e-06 |
| First Break Step | 438 |
| First Break Location (x,y,z) | -1.195916e-02, 3.832339e-02, 2.499796e-03 |
| First Break BondType | 2 |
| Broken Ratio (final) | 2.770398e-01 |
| Largest Connected Broken Cluster | 109 |
| Crack Propagation Direction (unit) | 0.2761, -0.9611, 0.0000 |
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
