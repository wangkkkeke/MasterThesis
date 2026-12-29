# BR2 Report — Physical Consistency (Elastic Stage)

**Definition:** `docs/BR2_Definition.md` (Accepted Frozen)
**Case package:** `docs/BR2_CasePackage.md`
**Postprocess:** `docs/Prototype_Postprocess_Standard.md` v1.0

```text
BR2 Geometry Loaded:     YES  (gmsh/brazilian/disk_br15.msh)
BR2 Benchmark Loaded:    YES
Loading:                 ADR015 Rigid Plate Contact
ADR015 modules untouched: YES
```

## Topology

```text
Mesh
  source = gmsh/brazilian/disk_br15.msh

Particles
  total = 293
  proxy = 198
  free  = 95

Bonds
  total = 548
  PP = 344
  PF = 38
  FF = 166
```

## Layer 1 — Numerical (Inherited ADR014 Phase 3)

| Gate | Value | Result |
|------|------:|--------|
| Converged | 0 | FAIL |
| Residual | 0.000000 | PASS |
| gap_u/u_span | 0.000000 | PASS |
| Energy / No birth | — | PASS |
| No NaN | — | PASS |

**Layer 1: FAIL**

## Layer 2 — Physical (BR2)

| Gate | Metric | Result |
|------|--------|--------|
| Macroscopic equilibrium (Reaction balance) | post-ramp bal_ok ratio=1.000 (n=100/100), final residual=0.000000 | PASS |
| Transmission continuity | PF>tol & FF>0 ratio=0.000 (n=0/100); final PF=4.372e-08 FF=7.598e-08 | FAIL |
| PF active ratio | n_pf_active>0 ratio=1.000 (n=100/100); final n_pf_active=31 | PASS |

**Layer 2: FAIL**

## Center stress vs Hondros (report only)

Geometric center is DEM void — FEM probe = near-band interface tets (|y|<0.0025, 0.0125<|x|<0.0225).

Absolute P from plate penalty may not match continuum scale; ratio `sxx/syy` is the P-independent anchor (Hondros center ratio = -1/3).
**Hondros absolute error is NOT a PASS gate.**

| Quantity | Value |
|----------|------:|
| P | 0.000000e+00 |
| sxx_fem (near-center) | 2.665976e-05 |
| syy_fem (near-center) | -9.458677e-05 |
| sxx_hondros (center analytic) | 0.000000e+00 |
| syy_hondros (center analytic) | -0.000000e+00 |
| err_t | 26659759124933216777011200.0000 |
| err_c | 94586770926246538755702784.0000 |
| ratio_fem | -0.281855 |
| ratio_hondros | -0.333333 |
| err_ratio | 0.1544 |
| n_tet | 40 |

CSV: `monitor/CenterStress.csv`

## Postprocess export

| Channel | Present |
|---------|:-------:|
| history.csv | YES |
| force_displacement.csv | YES |
| contact_diagnostics.csv | YES |
| bond_history.csv | YES |
| prototype_history.dat | YES |
| CenterStress.csv | YES |
| probe_mid.csv / probe_surface.csv | YES |
| events/bond_break.csv (header) | YES |
| VTK Solid/.../Plate + stress_step | YES |

Field dictionary: `Result/BR2/README.md`  
Observation Spec: `docs/BR2_ObservationSpec.md`

Loading: displacement-controlled rigid platen (plate_motion ramp); reaction measured.

Line Probe (P1): mid/surface along loading axis at x=BAND+0.5h (DEM void on x=0). CSV vs Hondros columns included.
## Success Criterion

> BR2 passes if Layer 1 numerical gates remain satisfied while Layer 2 confirms physically continuous force transmission and macroscopic reaction balance under ADR015.

**BR2 VERDICT: FAIL**

steps_end=600000  max_ke_tot=9.652e-18
