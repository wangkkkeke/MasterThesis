# C1 — Field Continuity & Softening Source

**Question:** Where does tip softening (vs same-mesh Pure FEM) arise?  
**Primary ref:** Pure FEM centerline. EB not used for ranking.

## Verdict (Prototype field pack)

| Gate | Status |
|------|--------|
| C1 package (profiles+diags) | **PASS** |
| Softening source hypothesis | GLOBAL_STIFFNESS (gap distributed along beam) |

## Tip (context)

| Method | tip_Uz |
|--------|------:|
| Pure FEM | -1.354571e-02 |
| Symbiotic | -6.028192e-01 |
| rel vs pure | 43.5026 |

## Centerline du/dx (theta_est) by region

| Region | Pure FEM | Symbiotic |
|--------|---------:|----------:|
| FEM left | -7.3524e-03 | 3.5070e-03 |
| DEM strip band | -1.4999e-02 | -4.3472e-01 |
| FEM right | -1.9344e-02 | -1.2348e+00 |

## Relative centerline mismatch

| Metric | Value |
|--------|------:|
| max rel\|uz\| | 43.5026 @ x=1.0000 |
| RMS rel far-FEM | 24.0867 |
| RMS rel strip-band | 1.9641 |

## DEM / interface (see CSVs)

    zone,n,mean_uz,rms_uz,note
    DEM_CORE,20,8.93409803e-04,1.73444232e-03,FREE_bulk
    IFACE_FREE,0,0.00000000e+00,,
    IFACE_PROXY,4,7.75183436e-03,,
    IFACE_JUMP,,0.00000000e+00,,mean_|uz_free-uz_proxy|
    SHELL,0,0.00000000e+00,,

## Files

- `curve/centerline_pure.csv` / `centerline_sym.csv` / `centerline_compare.csv`
- `curve/iface_profile.csv` (per-sphere uz + band_s)
- `curve/dem_zones.csv`
- `curve/pf_force_list.csv` + `report/pf_summary.csv`

## Interpretation notes (thesis-safe)

- If strip RMS ≫ far RMS → flexibility concentrated near DEM strip.  
- If global RMS high everywhere → bulk DEM strip stiffness / bond kn.  
- Large IFACE_JUMP vs tip scale → InterfaceBond / PF mapping.  
- High edge PF forces → focus kn/geometry at interface corridor.  
- Do **not** claim stiffness match; C1 localizes error for calibration.
