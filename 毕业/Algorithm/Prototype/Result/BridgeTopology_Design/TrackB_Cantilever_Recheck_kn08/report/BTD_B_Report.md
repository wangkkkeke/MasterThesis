# BTD Track B — recheck

# Cantilever recheck — kn_scale=0.8 vs kn=1

Freeze: T2, sp=0.005, ks/kn=0.05, this run kn_scale=0.8. Ref from TrackB_Cantilever_Recheck (kn=1). No scan / U1 / C2B.

tip_pure=-1.354571e-02  peak_load=|Fz|=80 N

| case | kn_scale | ks/kn | tip_U | e_tip | peak | Fn | Ft | kappa |
|------|--------:|------:|------:|------:|-----:|---:|---:|------:|
| Recheck kn=1 | 1 | 0.05 | -1.2245e-02 | 0.0961 | 80 | 4.338e+04 | 5.627e+03 | 1.106 |
| this run | 0.8 | 0.05 | -1.4377e-02 | 0.0613 | 80 | 4.459e+04 | 5.412e+03 | 0.942 |

kappa=|tip_pure|/|tip|; >1 means over-stiff vs pure FEM.
verdict=OVERSTIFF_GONE
