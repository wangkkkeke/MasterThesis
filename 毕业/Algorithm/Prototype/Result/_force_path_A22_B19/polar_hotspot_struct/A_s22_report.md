# Polar hotspot structure–force | A_s22
baseline step=15786 (first_break_pre; util from snap)
polar: |y|/Rd>=0.8; compare within polar TENSILE only; hotspot util>=0.5
N_polar=83 N_polar_ten=10 N_hot=6 N_ten_nonhot=4 N_polar_comp=73

## hotspot vs ten_nonhot (polar tensile only)
feature                  hot_mean    hot_med  cold_mean   cold_med      delta
util                       0.6843     0.5802     0.2602     0.2796     0.4241
Zmean                         3.5          3        3.5        3.5          0
bond_dens               1.293e+05  1.194e+05  1.293e+05  1.293e+05          0
fabric_aniso                 0.16     0.1841    0.04651    0.05201     0.1135
phi_from_y_deg              63.68      62.42      74.81      73.92     -11.14
d_platen                 0.004069    0.00347   0.006045   0.005527  -0.001977
rf                         0.9048     0.9218     0.9045       0.93  0.0003339
yf                         0.8462      0.854     0.8423     0.8359   0.003876

## signature read
- coordination similar (among tensile polar)
- platen distance similar
- hotspot bonds more load-aligned (vertical)
- local bond density similar
- hotspot neighborhood more anisotropic fabric

### verdict
Structural features with |delta| above threshold: 2/5
→ polar hotspot shows a **repeatable local structure signature** (not util-only).

## hotspot bonds
- bond=900 util=1.000 y=0.819 Z=NA dplat=0.0031 phi=NA dens=119366.2
- bond=964 util=0.832 y=0.864 Z=3.0 dplat=0.0038 phi=45.2 dens=119366.2
- bond=699 util=0.584 y=0.845 Z=3.0 dplat=0.0017 phi=53.7 dens=139260.6
- bond=695 util=0.577 y=0.879 Z=3.0 dplat=0.0041 phi=68.2 dens=99471.8
- bond=415 util=0.565 y=0.865 Z=5.0 dplat=0.0019 phi=89.0 dens=179049.3
- bond=690 util=0.548 y=0.806 Z=3.5 dplat=0.0098 phi=62.4 dens=119366.2
