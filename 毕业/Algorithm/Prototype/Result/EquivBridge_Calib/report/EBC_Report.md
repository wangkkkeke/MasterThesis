# Equivalent Bridge Stiffness Calibration (Baseline V2)

**Phase:** V2-Implementation  
**Architecture:** LEFT | GAP | RIGHT + DEM fill  
**Identity:** `Bridge_VERIFIED` (never `C0_VERIFIED`)  

## Ruler

| Item | Value |
|------|-------|
| tip_pure (solid mesh) | -1.354571e-02 |
| design e_tip | ≤ 25% |
| accept e_tip | ≤ 50% |
| kn_ref | E×0.005 (fixed) |

## Best

| Item | Value |
|------|-------|
| spacing | 0.005 |
| kn_scale | 2.00 |
| tip_sym | -6.023000e-01 |
| e_tip | 43.4643 |
| Bridge_VERIFIED | **NO** |

### Bridge Load Path (best)

| Class | sum\|Fn\| | share |
|-------|----------|-------|
| PF | 7.845321e+01 | 0.388 |
| FF | 1.235696e+02 | 0.612 |
| max\|Fn\| | 1.583329e+01 | — |

## Order executed

1. Bridge Topology (spacing screen, kn=1)
2. Equivalent Material (kn screen @ best spacing)
3. Interface — deferred (next if Bridge soft-pass but PF-dominated)

Campaign: `curve/campaign.csv` · Load path: `report/bridge_load_path.csv`
