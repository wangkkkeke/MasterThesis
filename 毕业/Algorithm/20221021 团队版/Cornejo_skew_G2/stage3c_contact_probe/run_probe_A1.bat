@echo off
cd /d "D:\WK\??\Algorithm\20221021 ???\Cornejo_skew_G2\solver_sandbox"
FemDem.exe Cornejo_stage3c_probe_A1_nobreak.inp < NUL > "D:\WK\??\Algorithm\20221021 ???\Cornejo_skew_G2\stage3c_contact_probe\logs\probe_A1.log" 2>&1
echo EXITCODE=%ERRORLEVEL% >> "D:\WK\??\Algorithm\20221021 ???\Cornejo_skew_G2\stage3c_contact_probe\logs\probe_A1.log"
