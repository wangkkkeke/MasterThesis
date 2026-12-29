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
| Converged | 1 | PASS |
| Residual | 1.000000 | FAIL |
| gap_u/u_span | 86.437276 | FAIL |
| Energy / No birth | — | PASS |
| No NaN | — | PASS |

**Layer 1: FAIL**

## Layer 2 — Physical (BR2)

| Gate | Metric | Result |
|------|--------|--------|
| Macroscopic equilibrium (Reaction balance) | post-ramp bal_ok ratio=0.333 (n=9/27), final residual=1.000000 | FAIL |
| Transmission continuity | PF>tol & FF>0 ratio=1.000 (n=27/27); final PF=1.951e+06 FF=5.293e+06 | PASS |
| PF active ratio | n_pf_active>0 ratio=1.000 (n=27/27); final n_pf_active=38 | PASS |

**Layer 2: FAIL**

## Center stress vs Hondros (report only)

Geometric center is DEM void — FEM probe = near-band interface tets (|y|<0.0025, 0.0125<|x|<0.0225).

Absolute P from plate penalty may not match continuum scale; ratio `sxx/syy` is the P-independent anchor (Hondros center ratio = -1/3).
**Hondros absolute error is NOT a PASS gate.**

| Quantity | Value |
|----------|------:|
| P | 8.913352e+03 |
| sxx_fem (near-center) | 3.037050e+08 |
| syy_fem (near-center) | -4.931633e+09 |
| sxx_hondros (center analytic) | 1.134883e+07 |
| syy_hondros (center analytic) | -3.404649e+07 |
| err_t | 25.7609 |
| err_c | 143.8499 |
| ratio_fem | -0.061583 |
| ratio_hondros | -0.333333 |
| err_ratio | 0.8153 |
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

steps_end=455000  max_ke_tot=9.928e+05
