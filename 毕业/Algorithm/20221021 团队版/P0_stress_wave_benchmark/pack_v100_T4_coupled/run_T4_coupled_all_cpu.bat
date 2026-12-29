@echo off
chcp 65001 >nul
echo ======================================================================
echo P0 Stress Wave Task T4: Model C-raw & Model C-match (46,000 steps)
echo STRICT MODE: CPU Multi-Core (CalulationType=1) ONLY!
echo (DO NOT switch to CalulationType=11 GPU: gpu_VBoundary ignores itype=101)
echo Please run inside Build 8.7.97 (2026-11-16) dir alongside FemDem.exe!
echo ======================================================================
if not exist "FemDem.exe" (
    echo [ERROR] FemDem.exe not found in current directory!
    pause
    exit /b 1
)
if not exist "P0_C_raw_coupled.inp" (
    echo [ERROR] P0_C_raw_coupled.inp not found!
    pause
    exit /b 1
)
if not exist "P0_C_match_coupled.inp" (
    echo [ERROR] P0_C_match_coupled.inp not found!
    pause
    exit /b 1
)

echo.
echo [1/2] Starting P0_C_raw_coupled.inp at %date% %time% ...
FemDem.exe P0_C_raw_coupled.inp
echo [1/2] P0_C_raw_coupled finished with exit code %errorlevel% at %date% %time%
if not "%errorlevel%"=="0" (
    echo [ERROR] P0_C_raw_coupled failed! Aborting.
    pause
    exit /b %errorlevel%
)

echo.
echo [2/2] Starting P0_C_match_coupled.inp at %date% %time% ...
FemDem.exe P0_C_match_coupled.inp
echo [2/2] P0_C_match_coupled finished with exit code %errorlevel% at %date% %time%

echo.
echo ======================================================================
echo [ALL DONE] Please copy back BOTH folders to local machine:
echo   1) out-P0_C_raw_coupled
echo   2) out-P0_C_match_coupled
echo into: D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark\pack_v100_T4_coupled\
echo ======================================================================
pause
