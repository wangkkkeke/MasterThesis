@echo off
REM Ch4.5 3D Pure Shear Tangential Transfer Benchmark - V100 (ctype=11)

echo === Running SH0_PureFEM_ct11 on V100 ===
FemDem.exe SH0_PureFEM_ct11.inp
echo === Running SH1_Sym_Raw_ct11 on V100 ===
FemDem.exe SH1_Sym_Raw_ct11.inp
echo === Running SH2_Sym_Match_ct11 on V100 ===
FemDem.exe SH2_Sym_Match_ct11.inp
echo ALL 3 PURE SHEAR CASES COMPLETED!
pause
