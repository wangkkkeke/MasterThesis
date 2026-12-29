# Center mechanism experiments: Fn/orientation diag + longer chain + smaller R.
param([int]$Seed = 20260819)

$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)
$msDir = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_multiseed"
New-Item -ItemType Directory -Force -Path $msDir | Out-Null

$env:BR2_PACK_SEED = "$Seed"
Remove-Item Env:BR2_FABRIC_ONLY -ErrorAction SilentlyContinue
Remove-Item Env:BR2_BAND_HALF_SCALE -ErrorAction SilentlyContinue
Remove-Item Env:BR2_R_SCALE -ErrorAction SilentlyContinue

function Run-Case($label, $centerSeed, $rScale) {
    Write-Host "=== $label seed=$Seed center=$centerSeed rscale=$rScale ==="
    if ($centerSeed -gt 0) { $env:BR2_CENTER_SEED = "$centerSeed" } else { Remove-Item Env:BR2_CENTER_SEED -ErrorAction SilentlyContinue }
    if ($rScale -gt 0) { $env:BR2_R_SCALE = "$rScale" } else { Remove-Item Env:BR2_R_SCALE -ErrorAction SilentlyContinue }
    & .\proto_br2_d3_p3.exe
    if ($LASTEXITCODE -ne 0) { throw "failed $label" }
}

Run-Case "center_seed_n3" 3 0
Run-Case "center_seed_n7" 7 0
Run-Case "rscale075" 0 0.75

$rows = @()
foreach ($case in @(
    @{ tag = "baseline"; dir = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms$Seed" },
    @{ tag = "center_n3"; dir = "Result/BR2_D3_P3_center_seed_n3_ms$Seed" },
    @{ tag = "center_n7"; dir = "Result/BR2_D3_P3_center_seed_n7_ms$Seed" },
    @{ tag = "rscale075"; dir = "Result/BR2_D3_P3_fabric_ctrl_rscale075_ms$Seed" }
)) {
    $fb = Join-Path $case.dir "report/first_break_diag.csv"
    if (-not (Test-Path $fb)) { continue }
    $r = Import-Csv $fb | Select-Object -First 1
    $center = $null
    $cp = Join-Path $case.dir "report/center_ff_bonds_pre_first_break.csv"
    if (Test-Path $cp) {
        $center = Import-Csv $cp | Where-Object { [double]$_.r_over_Rd -lt 0.05 -and $_.active -eq '1' }
    }
    $rows += [pscustomobject]@{
        case = $case.tag
        first_r = $r.r_over_Rd
        first_x = $r.x_over_Rd
        on_axis = $r.on_load_axis
        center_ff_n = if ($center) { $center.Count } else { '' }
        center_tensile_n = if ($center) { ($center | Where-Object { $_.tensile -eq '1' }).Count } else { '' }
        center_max_util = if ($center -and $center.Count -gt 0) { ($center | ForEach-Object { [double]$_.util } | Measure-Object -Maximum).Maximum } else { '' }
    }
}

$outCsv = Join-Path $msDir "center_experiments_summary.csv"
$rows | Export-Csv $outCsv -NoTypeInformation -Encoding utf8
Write-Host "Wrote $outCsv"
$rows | Format-Table -AutoSize
