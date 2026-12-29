# Bridge-only R 鈥?kn_scale scan

Freeze: T2, sp=0.005, ks/kn=0.05, R kinematics. Scan kn_scale. No ks scan / U1 / C2B / cantilever.

Kb_cont = EI/L = 2.0000e+03. K computed only if Delta theta gate PASS.

| kn_scale | kin | dth_meas | dth_err | Fn | Ft | K_b | |K_b|/(EI/L) |
|------|:---:|---------:|--------:|---:|---:|----:|-----------:|
| 0.25 | PASS | 2.0000e-02 | 0.000 | 1.501e+04 | 1.209e+03 | -2.598e+02 | 0.130 |
| 0.50 | PASS | 2.0000e-02 | 0.000 | 3.003e+04 | 2.417e+03 | -5.195e+02 | 0.260 |
| 1.00 | PASS | 2.0000e-02 | 0.000 | 6.006e+04 | 4.835e+03 | -1.039e+03 | 0.520 |
| 2.00 | PASS | 2.0000e-02 | 0.000 | 1.201e+05 | 9.669e+03 | -2.078e+03 | 1.039 |

## Mechanism

| Check | Result |
|------|--------|
| R kin pass | 4/4 |
| |Kb|/cont rises with kn | 3/3 |
| |Kb|/cont at kn=0.25 | 0.130 |
| |Kb|/cont at kn=2 | 1.039 |
| verdict | KN_SECTION_OVERSTIFF_SUPPORTED |

If |Kb|/(EI/L) tracks kn_scale and exceeds 1 at kn=2, V2 over-stiff is consistent with T2+kn discrete section rotation stiffness, not a cantilever loading artifact.
