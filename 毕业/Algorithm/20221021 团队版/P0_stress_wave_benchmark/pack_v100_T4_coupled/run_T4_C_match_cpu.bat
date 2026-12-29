@echo off
chcp 65001 >nul
echo P0 Task T4 [2/2]: Model C-match (46,000 steps, CPU CalulationType=1)
if not exist "FemDem.exe" (echo [ERROR] FemDem.exe missing! & pause & exit /b 1)
FemDem.exe P0_C_match_coupled.inp
echo [DONE] Exit code: %errorlevel%
pause
