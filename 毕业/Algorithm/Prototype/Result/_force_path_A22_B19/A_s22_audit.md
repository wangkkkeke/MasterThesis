# Force-Path Audit A_s22
base: `BR2_BPM_L3XBC_PUREDEM_Rbase_fulldisk_m1_L2mech_load_brk_s20260822u`

## 1. platen_entry | A_s22
source: `mapx_hits_015786.csv`
- top: n=9 x∈[-0.0155,0.0150] sumFn=4913.8 L/R=2262.0/2651.7 (Lfrac=0.460) top3_share=0.488 maxFn=844.7
- bot: n=13 x∈[-0.0140,0.0134] sumFn=4913.8 L/R=2261.7/2652.1 (Lfrac=0.460) top3_share=0.440 maxFn=731.4
- topo file present: `puredem_band_topo.csv`

## 2. path_to_center | A_s22
radial bins (r/Rd): sum(Fn+) / sum(|Fn-|) / Nten
- [0.0,0.1): ten=157.0 comp=2108.5 Nten=3 Ncomp=11
- [0.1,0.2): ten=544.2 comp=4380.4 Nten=10 Ncomp=26
- [0.2,0.3): ten=768.5 comp=7100.8 Nten=14 Ncomp=41
- [0.3,0.4): ten=1205.2 comp=10850.9 Nten=22 Ncomp=65
- [0.4,0.5): ten=1026.7 comp=13842.8 Nten=24 Ncomp=77
- [0.5,0.6): ten=947.7 comp=16991.3 Nten=26 Ncomp=107
- [0.6,0.7): ten=1341.0 comp=18943.2 Nten=33 Ncomp=114
- [0.7,0.8): ten=1447.1 comp=21476.2 Nten=33 Ncomp=141
- [0.8,0.9): ten=1433.6 comp=21303.5 Nten=39 Ncomp=150
- [0.9,1.0): ten=1036.3 comp=17212.5 Nten=30 Ncomp=114
zone sums:
- core: sumFn+=3750.5 sum|Fn-|=39853.7 Nbonds=421
- mid: sumFn+=5208.0 sum|Fn-|=71900.6 Nbonds=576
- polar: sumFn+=949.0 sum|Fn-|=22455.8 Nbonds=83
diameter corridor |x|<0.20Rd: sumFn+=2797.9 (n=53) sum|Fn-|=55178.5 (n=234) ratio_ten/comp=0.051
top30 tensile → `A_s22_top_tensile_bonds.csv`
top10 tensile locations:
   1. bond=900 util=1.000 r=0.841 y=0.819 polar
   2. bond=879 util=0.977 r=0.339 y=0.327 mid
   3. bond=66 util=0.851 r=0.247 y=0.244 core
   4. bond=893 util=0.835 r=0.788 y=0.725 mid
   5. bond=964 util=0.832 r=0.935 y=0.864 polar
   6. bond=971 util=0.756 r=0.767 y=0.766 mid
   7. bond=330 util=0.752 r=0.266 y=0.240 core
   8. bond=1036 util=0.747 r=0.810 y=0.766 mid
   9. bond=218 util=0.702 r=0.154 y=0.153 core
  10. bond=393 util=0.688 r=0.279 y=0.043 core

## 3. polar_hotspot | A_s22
first_break id=900 |Y|/Rd=0.819 zone=polar C/P=0.573 uC=0.841 uP=0.989
- core: Nb=421 Nten=98 mean_util+=0.208 max_u=0.851 n(u>0.5)=7 n(u>0.9)=0
- mid: Nb=576 Nten=126 mean_util+=0.224 max_u=0.977 n(u>0.5)=12 n(u>0.9)=1
- polar: Nb=83 Nten=10 mean_util+=0.515 max_u=1.000 n(u>0.5)=6 n(u>0.9)=1
- polar tension U/L = 492.7/456.3 (Ufrac=0.519)
