# Fabric audit (pack-only) + band15 control for one seed.
param([int]$Seed = 20260819)

$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)

$env:BR2_PACK_SEED = "$Seed"
$env:BR2_FABRIC_ONLY = "1"

Write-Host "=== fabric audit baseline seed=$Seed ==="
Remove-Item Env:BR2_BAND_HALF_SCALE -ErrorAction SilentlyContinue
& .\proto_br2_d3_p3.exe
if ($LASTEXITCODE -ne 0) { throw "fabric audit failed" }

Write-Host "=== fabric ctrl band15 seed=$Seed ==="
$env:BR2_BAND_HALF_SCALE = "1.5"
& .\proto_br2_d3_p3.exe
if ($LASTEXITCODE -ne 0) { throw "band15 fabric failed" }

Remove-Item Env:BR2_FABRIC_ONLY -ErrorAction SilentlyContinue
Remove-Item Env:BR2_BAND_HALF_SCALE -ErrorAction SilentlyContinue

& powershell -NoProfile -ExecutionPolicy Bypass -File scripts/analyze_fabric_stages.ps1 -Seed $Seed
