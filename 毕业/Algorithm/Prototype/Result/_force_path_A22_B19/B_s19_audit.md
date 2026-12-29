# Force-Path Audit B_s19
base: `BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260819u`

## 1. platen_entry | B_s19
source: `mapx_hits_015044.csv`
- top: n=12 x∈[-0.0151,0.0144] sumFn=4462.7 L/R=2088.3/2374.4 (Lfrac=0.468) top3_share=0.459 maxFn=732.7
- bot: n=10 x∈[-0.0139,0.0146] sumFn=4462.7 L/R=2247.2/2215.5 (Lfrac=0.504) top3_share=0.588 maxFn=979.5
- topo file present: `puredem_band_topo.csv`

## 2. path_to_center | B_s19
radial bins (r/Rd): sum(Fn+) / sum(|Fn-|) / Nten
- [0.0,0.1): ten=394.3 comp=1160.2 Nten=6 Ncomp=7
- [0.1,0.2): ten=214.3 comp=3866.4 Nten=8 Ncomp=29
- [0.2,0.3): ten=660.2 comp=6357.9 Nten=13 Ncomp=42
- [0.3,0.4): ten=794.4 comp=11021.6 Nten=21 Ncomp=67
- [0.4,0.5): ten=1043.2 comp=12460.0 Nten=25 Ncomp=82
- [0.5,0.6): ten=1892.3 comp=14028.2 Nten=35 Ncomp=90
- [0.6,0.7): ten=977.4 comp=17185.4 Nten=31 Ncomp=128
- [0.7,0.8): ten=855.2 comp=19090.7 Nten=37 Ncomp=135
- [0.8,0.9): ten=696.4 comp=20606.9 Nten=25 Ncomp=157
- [0.9,1.0): ten=720.4 comp=14811.6 Nten=27 Ncomp=112
zone sums:
- core: sumFn+=2788.7 sum|Fn-|=35806.4 Nbonds=412
- mid: sumFn+=5179.8 sum|Fn-|=64023.8 Nbonds=571
- polar: sumFn+=279.4 sum|Fn-|=20758.7 Nbonds=94
diameter corridor |x|<0.20Rd: sumFn+=2658.0 (n=54) sum|Fn-|=47539.8 (n=227) ratio_ten/comp=0.056
top30 tensile → `B_s19_top_tensile_bonds.csv`
top10 tensile locations:
   1. bond=150 util=1.000 r=0.515 y=0.459 mid
   2. bond=236 util=0.700 r=0.561 y=0.550 mid
   3. bond=915 util=0.666 r=0.880 y=0.780 mid
   4. bond=372 util=0.629 r=0.528 y=0.496 mid
   5. bond=759 util=0.592 r=0.861 y=0.673 mid
   6. bond=1062 util=0.592 r=0.284 y=0.024 core
   7. bond=99 util=0.573 r=0.473 y=0.350 mid
   8. bond=738 util=0.571 r=0.405 y=0.390 mid
   9. bond=883 util=0.556 r=0.549 y=0.516 mid
  10. bond=302 util=0.512 r=0.558 y=0.556 mid

## 3. polar_hotspot | B_s19
first_break id=150 |Y|/Rd=0.459 zone=mid C/P=1.680 uC=0.588 uP=0.490
- core: Nb=412 Nten=86 mean_util+=0.176 max_u=0.592 n(u>0.5)=1 n(u>0.9)=0
- mid: Nb=571 Nten=132 mean_util+=0.213 max_u=1.000 n(u>0.5)=9 n(u>0.9)=1
- polar: Nb=94 Nten=10 mean_util+=0.152 max_u=0.493 n(u>0.5)=0 n(u>0.9)=0
- polar tension U/L = 199.4/80.0 (Ufrac=0.714)
