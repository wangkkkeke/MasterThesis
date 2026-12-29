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
| Residual | 1.000000 | FAIL |
| gap_u/u_span | 88.237933 | FAIL |
| Energy / No birth | — | PASS |
| No NaN | — | PASS |

**Layer 1: FAIL**

## Layer 2 — Physical (BR2)

| Gate | Metric | Result |
|------|--------|--------|
| Macroscopic equilibrium (Reaction balance) | post-ramp bal_ok ratio=0.000 (n=0/100), final residual=1.000000 | FAIL |
| Transmission continuity | PF>tol & FF>0 ratio=1.000 (n=100/100); final PF=5.887e+05 FF=1.267e+06 | PASS |
| PF active ratio | n_pf_active>0 ratio=1.000 (n=100/100); final n_pf_active=38 | PASS |

**Layer 2: FAIL**

## Center stress vs Hondros (report only)

Geometric center is DEM void — FEM probe = near-band interface tets (|y|<0.0025, 0.0125<|x|<0.0225).

Absolute P from plate penalty may not match continuum scale; ratio `sxx/syy` is the P-independent anchor (Hondros center ratio = -1/3).
**Hondros absolute error is NOT a PASS gate.**

| Quantity | Value |
|----------|------:|
| P | 1.889398e+05 |
| sxx_fem (near-center) | -1.059122e+08 |
| syy_fem (near-center) | -7.511489e+09 |
| sxx_hondros (center analytic) | 2.405656e+08 |
| syy_hondros (center analytic) | -7.216968e+08 |
| err_t | 1.4403 |
| err_c | 9.4081 |
| ratio_fem | 0.014100 |
| ratio_hondros | -0.333333 |
| err_ratio | 1.0423 |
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

steps_end=600000  max_ke_tot=9.547e+05
