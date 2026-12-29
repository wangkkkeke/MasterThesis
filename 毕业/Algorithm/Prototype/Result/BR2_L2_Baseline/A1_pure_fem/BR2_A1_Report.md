# BR2-A1 Report — Pure FEM vs Hondros

**Case:** `docs/BR2_A1_PureFEM_Case.md`
**Loading:** ADR015 Rigid Plate Contact (same recipe as BR2)

```text
Mesh:     gmsh/brazilian/disk_br15.msh
FEM IDs:  1,2,3 (full disk incl. former DEM strip)
Spheres:  0
Bonds:    0
nodes=1008  tets=2947
```

## Settlement

| Item | Value |
|------|------:|
| Converged | 1 |
| steps_end | 455000 |
| residual | 0.000164 |
| R_top | 8.993821e+02 |
| R_bot | 8.992346e+02 |
| P | 8.993083e+02 |
| KE | 0.000000e+00 |
| SE | 7.641049e-03 |

## Center stress vs Hondros

Probe: mean over FEM tets with |cx|<0.1 Rd, |cy|<0.1 Rd.

Absolute P from plate penalty may not match continuum scale; ratio `sxx/syy` is the P-independent anchor (Hondros center ratio = -1/3).
**Absolute Hondros error is observational, not a BR2 gate.**

| Quantity | Value |
|----------|------:|
| sxx_fem | 1.098196e+06 |
| syy_fem | -3.421683e+06 |
| sxx_hondros | 1.145035e+06 |
| syy_hondros | -3.435105e+06 |
| err_t | 0.0409 |
| err_c | 0.0039 |
| ratio_fem | -0.320952 |
| ratio_hondros | -0.333333 |
| err_ratio | 0.0371 |
| n_tet | 30 |

## Exports

| Channel | Present |
|---------|:-------:|
| history.csv | YES |
| CenterStress.csv | YES |
| SigmaXx_profile_y0.csv | YES |
| probe_mid.csv / probe_surface.csv | YES |
| VTK Solid | YES |

## A1 Success

> Converged + residual OK + center FEM sxx opposite sign to syy.

**BR2-A1 VERDICT: PASS**

fail_conv=0 fail_balance=0 fail_nan=0 fail_birth=0 max_ke=1.949e-06
