@echo off
REM Re-run ONLY K1 & K2 with exact 4-wall 25um snap (K0_PureFEM_ct11 is already verified!)
echo === Running K1_Sym_Raw_ct11 (4-wall 25um snap) ===
FemDem.exe K1_Sym_Raw_ct11.inp
echo === Running K2_Sym_Match_ct11 (4-wall 25um snap) ===
FemDem.exe K2_Sym_Match_ct11.inp
echo K1 & K2 COMPLETED!
pause
