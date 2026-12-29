# BR2_DEM — Stage8 Pure DEM / S5 (P_dem metric)

**Morphology:** full-disk SC+clip, all FREE, plate→DEM  
**S5 primary:** P_dem plate contact on FREE spheres  
**Ref:** `Result/BR2_Strip_F/report/dem_subdomain_reaction.csv`  
**Total plate reaction:** INFO only (path-incomparable)

## Setup

| Item | Value |
|------|------:|
| spheres | 282 (all FREE) |
| bonds | 527 |
| overlap | 0 |
| U_MAX / Ft | 2.500e-03 / 5.000e+01 |

## Run

| Item | Value |
|------|------:|
| broken | 0 → 36 |
| events | 36 |
| first break | bond 165 @ 34813 |
| peak P_dem | 5.622684e+04 |
| peak P_total | 5.622684e+04 |
| max DEM contacts | 4 |

## S5 ≤20% on P_dem

| Item | Value |
|------|------:|
| peak P_dem strip | 5.622479e+04 |
| rel_err P_dem | 3.655770e-05 (0.0037%) |
| rel_err P_total (info) | 0.4951 (49.5%) |
| tol | 20% |
| **S5 primary** | **PASS** |

**Run integrity: PASS**
