# BTD Track B — recheck

# Cantilever recheck — kn_scale=1 vs TrackB_Mech

Freeze: T2, sp=0.005, ks/kn=0.05, this run kn_scale=1. Refs from TrackB_Mech (kn=2). No scan / U1 / C2B.

tip_pure=-1.354571e-02  peak_load=|Fz|=80 N

| case | kn_scale | ks/kn | tip_U | e_tip | peak | Fn | Ft | kappa |
|------|--------:|------:|------:|------:|-----:|---:|---:|------:|
| TrackB_Mech ks=0 | 2 | 0 | -6.0230e-01 | 43.4643 | 80 | 2.020e+02 | 0 | 0.0225 |
| TrackB_Mech ks=0.05 | 2 | 0.05 | -7.9835e-03 | 0.4106 | 80 | 3.945e+04 | 6.565e+03 | 1.697 |
| this run | 1 | 0.05 | -1.2245e-02 | 0.0961 | 80 | 4.338e+04 | 5.627e+03 | 1.106 |

kappa=|tip_pure|/|tip|; >1 means over-stiff vs pure FEM.
verdict=OVERSTIFF_REDUCED
