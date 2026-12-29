# BTD Track B — mech

# V2 Mechanism — shear ks (frozen geometry)

Freeze: T2, spacing=0.005, kn_scale=2, dt/Fz unchanged. Only ks/kn scanned. Not U1, not C2B, kn not retuned, V1 5.9% not a target.

tip_pure=-1.354571e-02  peak_load frozen = |Fz|=80.0 N

| ks/kn | tip_U | e_tip | peak_load | Fn_sum | Ft_sum | uz_mean | rot | kappa |
|------:|------:|------:|----------:|-------:|-------:|--------:|----:|------:|
| 0.000 | -6.0230e-01 | 43.4643 | 80 | 2.0202e+02 | 0.0000e+00 | 1.1160e-03 | -1.2965e-05 | 0.0225 |
| 0.050 | -7.9835e-03 | 0.4106 | 80 | 3.9451e+04 | 6.5649e+03 | -8.4221e-04 | -6.2348e-08 | 1.6967 |
| 0.100 | -6.6996e-03 | 0.5054 | 80 | 3.1610e+04 | 7.8918e+03 | -7.0486e-04 | -1.9038e-08 | 2.0219 |
| 0.200 | -5.8888e-03 | 0.5653 | 80 | 2.9533e+04 | 8.9658e+03 | -6.1055e-04 | -2.9958e-10 | 2.3002 |
| 0.500 | -5.1017e-03 | 0.6234 | 80 | 2.6372e+04 | 9.6102e+03 | -5.4845e-04 | 1.2110e-08 | 2.6551 |
| 1.000 | -4.6427e-03 | 0.6573 | 80 | 2.3802e+04 | 9.6880e+03 | -5.1831e-04 | 2.0675e-08 | 2.9177 |

## Correlation vs causality

Intervention: only ks changed (experimental causal design). Ft = ks*|us| is constitutive, so ks->Ft is not an independent fact.

| Check | Result |
|------|--------|
| ks=0 => Ft~0 | YES |
| first step Ft up and e_tip down | YES |
| link1 ks↑ => Ft↑ (nondec) | 5/5 |
| link2 ks↑ => kappa↑ (transfer) | 5/5 |
| link3 ks↑ => e_tip↓ (noninc) | 1/5 |
| |uz_mean| noninc | 5/5 |
| |rot| noninc | 3/5 |
| verdict | CAUSAL_SUPPORT_PARTIAL |

kappa = |tip_pure|/|tip| (bending transfer; 1 = match pure FEM). Full monotone chain = CAUSAL_SUPPORT_FULL. First step holds but later reversal = CAUSAL_SUPPORT_PARTIAL (Ft not a sufficient mediator). Do not read this as V1 5.9% recovery.

`curve/mechanism_chain.csv`
