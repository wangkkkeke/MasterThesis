# Phase AI ATTACH→hop1 force–displacement (AD0 step 32011)

## Scope
- Fixed AH/AD0 topology/params; read-only; no M2; no cure
- Channels: C2, ATTACH spring, cross_0_1 Bond, other Bond

## ATTACH 4-channel (Fout / Fr / Ft sums)
- n_ATTACH=36 closure_ok=34/36 max_err=5.076e+01
- C2 Fout=3.745305e+01  spring=-1.471222e+01  c01=2.144566e+02  other=9.695500e-07  total=1.655171e+02
- C2 Fr/Ft=1.651408e+01/9.941155e-01
- spring Fr/Ft=-2.351019e+03/5.141427e-01
- c01 Fr/Ft=4.198849e+02/-1.291475e-01
- other Fr/Ft=6.239459e+00/-2.378660e-03
- ATTACH ux_out_mean=4.888889e-09 (still outward)

## hop1 F→a→v→u closure
- n_hop1=38 newton_ok=38/38 (1.000)
- a·u sign match=38/38 (1.000)
- SUM Fout: c01=-2.144566e+02 within_1=6.883177e-21 cross_1_2=5.769817e+01 resid=7.168036e+01 total=-8.507809e+01
- SUM a_out=-3.403124e+05 vx_out=-1.332137e-01 ux_out=-8.879000e-08 ux_neg/pos=14/6 a_neg=16 c01_Fout_neg_n=26
- mean-level F<0 → a<0 → v<0 → u<0 : 1
- power c01/other=4.169372e+01/-1.007179e+01
- hop_layer first loaded hop1: step=32000 ux_out_mean=-1.962657e-09 vx_out=-3.263253e-03 fx_mean=-5.395265e-03

## cross_0_1 groups (on hop1)
- oblique_downxcompression: n=24 du_n=-4.889938e-08 fn_sum=-3.483246e+02 Fout=-2.463181e+02 Fr=-2.886165e+02 Ft=1.446356e-01 Fx=-1.909645e-01 Fy=-2.462874e+02 power=3.539075e+01 work=1.960902e-05
- oblique_downxtension: n=10 du_n=4.066554e-09 fn_sum=1.189072e+01 Fout=8.407979e+00 Fr=-6.684202e+00 Ft=2.301966e-02 Fx=1.954788e-02 Fy=8.408035e+00 power=7.015091e-02 work=2.037005e-08
- oblique_downxzero: n=2 du_n=1.716643e-07 fn_sum=0.000000e+00 Fout=0.000000e+00 Fr=0.000000e+00 Ft=0.000000e+00 Fx=0.000000e+00 Fy=0.000000e+00 power=0.000000e+00 work=0.000000e+00
- oblique_upxcompression: n=26 du_n=-9.238348e-09 fn_sum=-7.088388e+01 Fout=-5.012353e+01 Fr=-5.912560e+01 Ft=-2.478871e-02 Fx=-1.474511e-02 Fy=5.012142e+01 power=1.356207e+00 work=5.886610e-07
- oblique_upxtension: n=8 du_n=4.407045e-08 fn_sum=1.040551e+02 Fout=7.357698e+01 Fr=-6.030737e+01 Ft=3.652144e-03 Fx=-2.841391e-03 Fy=-7.357922e+01 power=4.876607e+00 work=1.847094e-06

## Distortion source
- most-negative hop1 Fout channel: cross_0_1 (-2.144566e+02)
- most-negative c01 bin: oblique_downxcompression (-2.463181e+02)
- c01 / total Fout share=2.521

## Verdict: AI_HOP1_UX_NEG_BY_C01_DOWN_COMPRESS
- hop1_ux_neg_source: cross_0_1 / oblique_downxcompression

## Causal sentence
ATTACH C2+spring leave hop0 ux_out>0; cross_0_1 (oblique_down×compression) delivers net inward Fout onto hop1; F→a→v→u stays inward; within_1/cross_1_2/resid do not reverse the sign.
