@echo off
REM Ch4.5 Classic Kirsch (1898) Circular Hole Stress Concentration Benchmark - V100 (ctype=11)

echo === Running K0_PureFEM_ct11 on V100 ===
FemDem.exe K0_PureFEM_ct11.inp
echo === Running K1_Sym_Raw_ct11 on V100 ===
FemDem.exe K1_Sym_Raw_ct11.inp
echo === Running K2_Sym_Match_ct11 on V100 ===
FemDem.exe K2_Sym_Match_ct11.inp
echo ALL 3 KIRSCH BENCHMARK CASES COMPLETED!
pause
