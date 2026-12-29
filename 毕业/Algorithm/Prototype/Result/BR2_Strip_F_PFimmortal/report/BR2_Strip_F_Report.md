# BR2_Strip_F — ADR025 Stage7 Fracture Observation

**Morphology:** far FEM + DEM strip + Proxy + FF/PF bonds  
**Bond Break:** ON (Ft_FF/PF=5.0e+01, PP strong)  
**BC:** OFF

## Setup

| Item | Value |
|------|------:|
| spheres (proxy/free) | 112 (36/76) |
| FAR spheres | 0 |
| bonds | 199 |
| overlap | 0 |
| U_MAX / Ft | 2.500e-03 / 5.000e+01 |

## Fracture

| Item | Value |
|------|------:|
| broken | 0 → 38 |
| events | 38 |
| first break | bond 144 @ step 32170 |
| FF/PF/PP broken | 38 / 0 / 0 |
| broken_ratio | 1.909548e-01 |
| peak_load (total) | 1.172406e+05 |
| peak_load_dem (plate→DEM only) | 5.597704e+04 |
| peak_load_fem (plate→FEM only) | 6.132052e+04 |
| max FEM contacts | 8 |

## Phase2

| Gate | Result |
|------|--------|
| geometry (far=0, proxy/free) | PASS |
| broken increases | PASS |
| event_count==Δbroken | PASS |
| no NaN | PASS |
| peak_load>1 | PASS |

**Phase2: FAIL**

## Layer3 Observation

| Artifact | Present |
|----------|:-------:|
| events/bond_break.csv | YES |
| curve/broken_ratio.csv | YES |
| Crack_step_*.vtk | YES |

**Layer3 Observation Complete: NO**

Next: Stage8 `br2_dem` pure DEM ≤20% (S5).
