@echo off
REM V100 (ctype=11) v2 Patch: Exact S0_PureFEM + Native Mode-4 Z-Axis Pure Torsion (T0/T1/T2)

echo === Running S0_PureFEM_v2_ct11 on V100 ===
FemDem.exe S0_PureFEM_v2_ct11.inp
echo === Running T0_PureFEM_v2_ct11 on V100 ===
FemDem.exe T0_PureFEM_v2_ct11.inp
echo === Running T1_Sym_Raw_v2_ct11 on V100 ===
FemDem.exe T1_Sym_Raw_v2_ct11.inp
echo === Running T2_Sym_Match_v2_ct11 on V100 ===
FemDem.exe T2_Sym_Match_v2_ct11.inp
echo ALL 4 V2 CASES COMPLETED!
pause
