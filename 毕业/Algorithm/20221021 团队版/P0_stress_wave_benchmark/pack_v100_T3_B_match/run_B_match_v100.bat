@echo off
chcp 65001 >nul
echo ============================================================
echo P0 Stress Wave T3-C: Model B-match (46,000 steps, CPU ct=1)
echo Please ensure this script is in the Build 8.7.97 (2026-11-16)
echo directory alongside FemDem.exe and original VBoundary.dll!
echo ============================================================
if not exist "FemDem.exe" (
    echo [ERROR] FemDem.exe not found in current directory!
    pause
    exit /b 1
)
if not exist "P0_B_match_dem.inp" (
    echo [ERROR] P0_B_match_dem.inp not found in current directory!
    pause
    exit /b 1
)
FemDem.exe P0_B_match_dem.inp
echo.
echo [DONE] Exit code: %errorlevel%
pause
