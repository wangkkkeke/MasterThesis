# Summarize multi-seed first-break geometry (x/Rd, y/Rd, r/Rd).
param(
    [string]$SummaryCsv = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_multiseed/first_break_multiseed.csv"
)

Set-Location (Split-Path $PSScriptRoot -Parent)
if (-not (Test-Path $SummaryCsv)) { throw "missing $SummaryCsv — run run_multiseed_p8.ps1 first" }

$rows = Import-Csv $SummaryCsv
if ($rows.Count -lt 1) { throw "no data in $SummaryCsv" }

function Get-Stats($vals) {
    $n = $vals.Count
    $mu = ($vals | Measure-Object -Average).Average
    $var = 0.0
    foreach ($v in $vals) { $var += ($v - $mu) * ($v - $mu) }
    $var = if ($n -gt 1) { $var / ($n - 1) } else { 0.0 }
    [pscustomobject]@{
        n    = $n
        mean = $mu
        std  = [math]::Sqrt($var)
        min  = ($vals | Measure-Object -Minimum).Minimum
        max  = ($vals | Measure-Object -Maximum).Maximum
    }
}

$xr = $rows | ForEach-Object { [double]$_.x_over_Rd }
$yr = $rows | ForEach-Object { [double]$_.y_over_Rd }
$rr = $rows | ForEach-Object { [double]$_.r_over_Rd }
$onAxis = ($rows | Where-Object { $_.on_load_axis -eq '1' }).Count

$sx = Get-Stats $xr
$sy = Get-Stats $yr
$sr = Get-Stats $rr

$outDir = Split-Path $SummaryCsv -Parent
$statsCsv = Join-Path $outDir "first_break_multiseed_stats.csv"

@(
    [pscustomobject]@{ metric = 'x_over_Rd'; n = $sx.n; mean = $sx.mean; std = $sx.std; min = $sx.min; max = $sx.max }
    [pscustomobject]@{ metric = 'y_over_Rd'; n = $sy.n; mean = $sy.mean; std = $sy.std; min = $sy.min; max = $sy.max }
    [pscustomobject]@{ metric = 'r_over_Rd'; n = $sr.n; mean = $sr.mean; std = $sr.std; min = $sr.min; max = $sr.max }
    [pscustomobject]@{ metric = 'on_load_axis_frac'; n = $rows.Count; mean = [double]$onAxis / $rows.Count; std = ''; min = ''; max = '' }
) | Export-Csv $statsCsv -NoTypeInformation -Encoding utf8

Write-Host "Seeds: $($rows.Count)"
Write-Host ("x/Rd: mean={0:N4} std={1:N4} range=[{2:N4},{3:N4}]" -f $sx.mean, $sx.std, $sx.min, $sx.max)
Write-Host ("y/Rd: mean={0:N4} std={1:N4} range=[{2:N4},{3:N4}]" -f $sy.mean, $sy.std, $sy.min, $sy.max)
Write-Host ("r/Rd: mean={0:N4} std={1:N4} range=[{2:N4},{3:N4}]" -f $sr.mean, $sr.std, $sr.min, $sr.max)
Write-Host "on_load_axis: $onAxis / $($rows.Count)"
Write-Host "Wrote $statsCsv"

$rows | Format-Table pack_seed, step, x_over_Rd, y_over_Rd, r_over_Rd, on_load_axis, geom_zone -AutoSize
