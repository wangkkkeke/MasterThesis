@echo off
REM One-click V100 (ctype=11) Batch Runner for Ch4.4 (Settlement) & Ch4.5 (Pure Torsion)

echo === Running S0_PureFEM_ct11 on V100 (ctype=11) ===
FemDem.exe S0_PureFEM_ct11.inp
echo === Running S1_Sym_Raw_ct11 on V100 (ctype=11) ===
FemDem.exe S1_Sym_Raw_ct11.inp
echo === Running S2_Sym_Match_ct11 on V100 (ctype=11) ===
FemDem.exe S2_Sym_Match_ct11.inp
echo === Running T0_PureFEM_ct11 on V100 (ctype=11) ===
FemDem.exe T0_PureFEM_ct11.inp
echo === Running T1_Sym_Raw_ct11 on V100 (ctype=11) ===
FemDem.exe T1_Sym_Raw_ct11.inp
echo === Running T2_Sym_Match_ct11 on V100 (ctype=11) ===
FemDem.exe T2_Sym_Match_ct11.inp
echo ALL 6 CH4.4 + CH4.5 CASES COMPLETED ON V100!
pause
