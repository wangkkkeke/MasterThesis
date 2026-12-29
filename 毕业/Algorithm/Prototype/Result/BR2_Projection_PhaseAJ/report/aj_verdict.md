# Phase AJ C01 force-transmission counterfactual

## AJ0 ledger (AD0/AI, no solver)
- AD0 c01_net=-2.144566e+02 hop1_Fout=-8.507809e+01 ux_out=-2.336627e-09
- remove down-comp Fout=-2.463181e+02
- AJ0 c01_net=3.186144e+01 (FLIP+)  hop1_Fout=1.612400e+02 (FLIP+)

## AJ1 solver (topology kept; skip apply if C01 down and fn<0)
- n_mark=36 n_skip_at_fb=30 first_break_step=32011
- AJ1 stored-fn c01_net=-2.889165e+02 (dump includes unapplied compression)
- AJ1 applied c01_net=3.422195e+01 (down-comp fout zeroed)
- AJ1 hop1_ux_out=9.244738e-10 hop2_ux_out=2.637269e-11
- gates AD_2_c01_gt0=0 AD_3_hop1_ux_out=1 AD_4_hop2_ux_out=1

## Verdict: AJ_HOP1_UX_FLIP_BY_ZERO_DOWN_COMP_TRANSMIT
- hop1_ux_flip=1 stored_c01_flip=0 applied_c01_flip=1
- M2 not judged
