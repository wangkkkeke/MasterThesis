BR2 Physical Validation — Layer A2 outputs
========================================
probe_*_A2.csv : FEM + line(alpha=0.5deg) + uniform(alpha=25deg)
Same Pa units.

How to plot (ParaView / Excel):
  x = y_over_R
  series = sigma_xx , sigma_xx_line , sigma_xx_uniform
  (same for yy)

Primary quantitative A2.1 target (USE THIS FOR PAPER PLOTS):
  Result/BR2_A1/monitor/probe_mid_A2.csv
  Result/BR2_A1/monitor/probe_surface_A2.csv
  FEM on exact diameter x=0; same Pa as analytics.
  Recommended series: sigma_xx (FEM), sigma_xx_line_center (classic),
                      sigma_xx_uniform (alpha=25deg).

A2.1 mid observation (not conclusion): FEM/classic_line ~ 0.97;
  FEM vs Hondros-family uniform(alpha=25) differs more — interpret carefully.

Caveats:
1) BR2 symbiotic probes sample a finite FEM corridor (x=BAND+0.5s), not x=0.
   The current probe samples the numerical field within a finite corridor
   rather than an exact analytical diameter. Consequently, quantitative
   agreement should be interpreted with caution until a true centerline
   probe is available (A2.1 = A1 diameter probe).
2) Primary magnitude baseline remains A1 CenterStress vs classic line load
   sigma = 2P/(pi D t), -6P/(pi D t).
3) Columns *_line / *_uniform use the SAME Hondros finite-arc family with
   different alpha. The alpha->0 limit of that family is NOT identical to the
   classic center formulas used in A1; treat *_line as "near-line reference
   in the Hondros-arc family", not a second copy of A1 center formulas.
4) Observation (not conclusion): for alpha=25deg, mid-diameter uniform/line
   tensile prediction is about ~0.92 in the current Hondros-family columns;
   joint FEM comparison follows after A2.1.
5) Parabolic candidate = A3 (deferred until A2.1 closed). Measured p(theta)=A4.

Script: tools/br2_a2_probe_compare.py
