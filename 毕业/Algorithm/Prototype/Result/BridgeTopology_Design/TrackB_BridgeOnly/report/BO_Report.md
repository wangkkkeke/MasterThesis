# Bridge-only mechanism (S/R)

Freeze: T2, sp=0.005, kn_scale=2. Left FEM fixed, right FEM rigid prescribed. Not U1/C2B/kn/cantilever scan.

Continuum ruler: Kt=GA/L=1.0000e+08 N/m, Kb=EI/L=2.0000e+03 N m/rad.

Kinematics gate: measured iface Delta vs applied, tol=5%. K computed only if gate PASS.

## Case S (lateral)

| ks/kn | kin | du_meas | du_err | dth_meas | Ft | Fn | K_t | K_t/cont |
|------|:---:|--------:|-------:|---------:|---:|---:|----:|---------:|
| 0.000 | PASS | 1.000e-04 | 0.000 | 0.000e+00 | 0.000e+00 | 8.305e+02 | 5.884e+02 | 0.000 |
| 0.050 | PASS | 1.000e-04 | 0.000 | 0.000e+00 | 1.200e+04 | 4.800e+02 | 2.400e+07 | 0.240 |
| 0.100 | PASS | 1.000e-04 | 0.000 | 0.000e+00 | 2.400e+04 | 4.800e+02 | 4.800e+07 | 0.480 |
| 0.200 | PASS | 1.000e-04 | 0.000 | 0.000e+00 | 4.800e+04 | 4.800e+02 | 9.600e+07 | 0.960 |
| 0.500 | PASS | 1.000e-04 | 0.000 | 0.000e+00 | 1.200e+05 | 4.800e+02 | 2.400e+08 | 2.400 |
| 1.000 | PASS | 1.000e-04 | 0.000 | 0.000e+00 | 2.400e+05 | 4.800e+02 | 4.800e+08 | 4.800 |

## Case R (rotation)

| ks/kn | kin | dth_meas | dth_err | du_meas | Ft | Fn | K_b | K_b/cont |
|------|:---:|---------:|--------:|--------:|---:|---:|----:|---------:|
| 0.000 | PASS | 2.000e-02 | 0.000 | 2.467e-19 | 0.000e+00 | 1.204e+05 | -2.999e+03 | -1.500 |
| 0.050 | PASS | 2.000e-02 | 0.000 | 2.467e-19 | 9.669e+03 | 1.201e+05 | -2.078e+03 | -1.039 |
| 0.100 | PASS | 2.000e-02 | 0.000 | 2.467e-19 | 1.617e+04 | 1.202e+05 | -1.514e+03 | -0.757 |
| 0.200 | PASS | 2.000e-02 | 0.000 | 2.467e-19 | 2.448e+04 | 1.202e+05 | -8.878e+02 | -0.444 |
| 0.500 | PASS | 2.000e-02 | 0.000 | 2.467e-19 | 3.600e+04 | 1.202e+05 | -2.727e+02 | -0.136 |
| 1.000 | PASS | 2.000e-02 | 0.000 | 2.467e-19 | 4.373e+04 | 1.202e+05 | -7.177e+01 | -0.036 |

## Mechanism

Only ks intervened. Ft=ks*|us| is constitutive.

| Check | Result |
|------|--------|
| S kin pass | 6/6 |
| R kin pass | 6/6 |
| S first-step Ft recover | YES |
| R first-step Ft recover | YES |
| S Ft nondec | 5/5 |
| R Ft nondec | 5/5 |
| verdict | CAUSAL_SUPPORT_BRIDGE |

Over-stiff vs cantilever ks>=0.05: if K/K_cont > 1 at ks=0.05, the discrete shear bridge is stiffer than the continuum gap it replaced; that is the source of kappa>1, not a cantilever BC artifact.
