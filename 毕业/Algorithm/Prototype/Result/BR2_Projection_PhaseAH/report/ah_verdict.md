# Phase AH multi-hop kinematics (AD0 step 32011)

## Scope
- Fixed AG/AD0 product topology/params
- Chain: FEM → ATTACH(hop0) → hop1 → hop2/CENTER
- max_hop=2 (no hop3+)
- Read-only; no M2; no cure

## Hop particle kinematics
- hop0: n=36 center=6 ux_out_mean=4.888889e-09 (pos=8/neg=6) ur=-6.402742e-08 ut=1.163959e-11 fem_ur=-3.381617e-07 uy_match=1.000
- hop1: n=38 center=10 ux_out_mean=-2.336579e-09 (pos=6/neg=14) ur=-5.876155e-09 ut=-7.848669e-13 fem_ur=-6.409317e-07 uy_match=0.947
- hop2: n=38 center=10 ux_out_mean=-4.513158e-10 (pos=6/neg=14) ur=-3.997398e-10 ut=2.618493e-13 fem_ur=-6.440063e-07 uy_match=0.895

## Bond role kinematics
- cross_0_1: alive=68/70 du_n_mean=-1.500813e-08 dL_mean=-1.061224e-10 dL_geom_mean=-1.500739e-08 fn_mean=-4.459745e+00 fn_sum=-3.032627e+02 dL+/dL-=18/50 fn+/fn-=18/50
- cross_1_2: alive=110/110 du_n_mean=-2.243163e-09 dL_mean=-1.451772e-11 dL_geom_mean=-2.243150e-09 fn_mean=-6.618766e-01 fn_sum=-7.280642e+01 dL+/dL-=42/68 fn+/fn-=42/68
- within_0: alive=34/34 du_n_mean=-5.563235e-08 dL_mean=-2.781674e-10 dL_geom_mean=-5.563231e-08 fn_mean=-1.650125e+01 fn_sum=-5.610425e+02 dL+/dL-=6/28 fn+/fn-=6/28
- within_1: alive=36/36 du_n_mean=-1.627778e-09 dL_mean=-8.141700e-12 dL_geom_mean=-1.627748e-09 fn_mean=-4.757468e-01 fn_sum=-1.712688e+01 dL+/dL-=10/26 fn+/fn-=10/26
- within_2: alive=91/91 du_n_mean=-4.742349e-10 dL_mean=-2.964274e-12 dL_geom_mean=-4.742347e-10 fn_mean=-1.386565e-01 fn_sum=-1.261774e+01 dL+/dL-=33/58 fn+/fn-=33/58

## cross_0_1 oblique split
- down: n=34 dL_mean=-1.060453e-10 dL_geom=-1.499719e-08 fn_sum=-1.515226e+02
- up: n=34 dL_mean=-1.061996e-10 dL_geom=-1.501758e-08 fn_sum=-1.517401e+02

## Center horizontal (theory=tension)
- n=9 alive=9 mismatch_compress=2 ok_tension=7
- mismatch by role: {'cross_1_2': 2}
- ok by role: {'cross_1_2': 4, 'within_2': 3}
  bond85 cross_1_2 ha/hb=1/2 du_n=0.000000e+00 dL=5.524227e-17 dL_geom=0.000000e+00 fn=3.310113e-06 actual=tension
  bond89 cross_1_2 ha/hb=1/2 du_n=0.000000e+00 dL=-1.206934e-17 dL_geom=0.000000e+00 fn=-7.244205e-07 actual=compress
  bond93 cross_1_2 ha/hb=1/2 du_n=0.000000e+00 dL=3.628955e-16 dL_geom=0.000000e+00 fn=2.176983e-05 actual=tension
  bond158 within_2 ha/hb=2/2 du_n=0.000000e+00 dL=6.986599e-18 dL_geom=0.000000e+00 fn=4.186755e-07 actual=tension
  bond162 within_2 ha/hb=2/2 du_n=0.000000e+00 dL=5.778798e-17 dL_geom=0.000000e+00 fn=3.467279e-06 actual=tension
  bond166 within_2 ha/hb=2/2 du_n=0.000000e+00 dL=2.438414e-16 dL_geom=0.000000e+00 fn=1.462866e-05 actual=tension
  bond231 cross_1_2 ha/hb=2/1 du_n=0.000000e+00 dL=5.436623e-17 dL_geom=0.000000e+00 fn=3.260413e-06 actual=tension
  bond235 cross_1_2 ha/hb=2/1 du_n=0.000000e+00 dL=-1.166168e-17 dL_geom=0.000000e+00 fn=-6.994405e-07 actual=compress
  bond239 cross_1_2 ha/hb=2/1 du_n=0.000000e+00 dL=3.623317e-16 dL_geom=0.000000e+00 fn=2.173652e-05 actual=tension

## Distortion localization
- ATTACH hop0: dem_ur_mean=-6.402742e-08 fem_ur_mean=-3.381617e-07 uy_sign_match=1.000
- FIRST ux_out sign flip: hop0(+4.888889e-09) → hop1(-2.336579e-09)
- FIRST path-role net compression: cross_0_1 dL-/+=50/18 fn_sum=-3.032627e+02 dL_mean=-1.061224e-10

## Verdict: AH_FIRST_DISTORT_HOP0_TO_HOP1
- first_distort_layer: ATTACH→hop1 (cross_0_1)
- center_note: center horiz has some compress, but FIRST continuous-kinematics distortion already at ATTACH→hop1; center is downstream symptom

## Causal sentence
FEM/ATTACH kinematics OK (uy match; hop0 ux_out>0) → cross_0_1 (esp. oblique_down) compress → hop1 ux_out flips inward → downstream hop2/center horizontal tension supply fails.
