@echo off
chcp 65001 >NUL
cd /d "%~dp0"
FemDem.exe Cornejo_stage3c_C3_Dection_v1_alg24.inp
echo EXITCODE=%ERRORLEVEL%> "D:\WK\??\Algorithm\20221021 ???\Cornejo_skew_G2\stage3c_contact_probe\C3_Dection_v1_alg24_b1116\logs\exit.txt"
