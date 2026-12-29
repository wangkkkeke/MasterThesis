@echo off
REM Ch4.4 Itasca 3D Foundation Settlement Benchmark - V100 (ctype=11) Batch Runner

echo === Running S0_PureFEM_ct11 on V100 (ctype=11) ===
FemDem.exe S0_PureFEM_ct11.inp
echo === Running S1_Sym_Raw_ct11 on V100 (ctype=11) ===
FemDem.exe S1_Sym_Raw_ct11.inp
echo === Running S2_Sym_Match_ct11 on V100 (ctype=11) ===
FemDem.exe S2_Sym_Match_ct11.inp
