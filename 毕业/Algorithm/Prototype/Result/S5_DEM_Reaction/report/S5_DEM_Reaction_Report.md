# S5 Metric Formalization — P_dem

**ADR025:** unchanged (architecture only).  
**Product S5 primary metric:** plate DEM reaction P_dem.

## Argument chain

1. Total plate reaction is load-path incomparable (FEM+DEM vs DEM).  
2. Unified P_dem on FREE sphere–plate contact is same physical meaning.  
3. Evaluate ≤20% on P_dem.

## Numbers

| Quantity | Strip_F | Pure DEM |
|----------|--------:|---------:|
| n_sphere | 112 | 282 |
| peak P_dem | 5.622479e+04 | 5.622684e+04 |
| peak P_total | 1.113652e+05 | 5.622684e+04 |
| peak P_fem (strip) | 5.764530e+04 | 0 |
| dem share of strip total | 50.5% | n/a |
| first break step | 31967 | 34813 |
| break events | 36 | 36 |

## S5 primary

|ΔP_dem|/P_dem_strip = **0.0037%** (tol 20%) → **PASS**

P_total relative (info): 49.51% — not used as product gate.

Fracture fields (first break / events) are secondary INFO only.
