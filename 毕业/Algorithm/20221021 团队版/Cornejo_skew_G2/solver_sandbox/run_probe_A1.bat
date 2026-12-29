@echo off
chcp 65001 >NUL
FemDem.exe Cornejo_stage3c_probe_A1_nobreak.inp < NUL > probe_A1_console.log 2>&1
echo EXITCODE=%ERRORLEVEL%>> probe_A1_console.log
