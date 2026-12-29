# Multi-seed first-break study: T1b45+T2+P7t2+P8 stack only.
# Usage: from Prototype/: powershell -File scripts/run_multiseed_p8.ps1

$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)

$seeds = @(20260819, 20260820, 20260821, 20260822, 20260823, 20260824, 20260825, 20260826)
$summaryDir = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_multiseed"
$summaryCsv = "$summaryDir/first_break_multiseed.csv"

New-Item -ItemType Directory -Force -Path $summaryDir | Out-Null
"pack_seed,step,bond_id,x,y,r_over_Rd,x_over_Rd,y_over_Rd,geom_zone,on_load_axis,distance_to_axis_over_Rd" | Set-Content $summaryCsv -Encoding utf8

foreach ($s in $seeds) {
    Write-Host "=== PACK_SEED=$s ==="
    $env:BR2_PACK_SEED = "$s"
    & .\proto_br2_d3_p3.exe
    if ($LASTEXITCODE -ne 0) { throw "run failed seed=$s exit=$LASTEXITCODE" }
    $diag = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms$s/report/first_break_diag.csv"
    if (-not (Test-Path $diag)) { throw "missing $diag" }
    Get-Content $diag | Select-Object -Skip 1 | Add-Content $summaryCsv -Encoding utf8
}

Write-Host "Wrote $summaryCsv"
