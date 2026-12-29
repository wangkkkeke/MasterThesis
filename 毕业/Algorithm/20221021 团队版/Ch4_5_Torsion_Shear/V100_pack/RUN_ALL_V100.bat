@echo off
REM Ch4.5 3D Pure Torsion Benchmark - V100 (ctype=11) Batch Runner

echo === Running T0_PureFEM_ct11 on V100 (ctype=11) ===
FemDem.exe T0_PureFEM_ct11.inp
echo === Running T1_Sym_Raw_ct11 on V100 (ctype=11) ===
FemDem.exe T1_Sym_Raw_ct11.inp
echo === Running T2_Sym_Match_ct11 on V100 (ctype=11) ===
FemDem.exe T2_Sym_Match_ct11.inp
