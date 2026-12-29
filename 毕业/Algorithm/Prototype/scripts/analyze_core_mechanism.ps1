# Aggregate pre-first-break radial tensile bins across multiseed runs.
Set-Location (Split-Path $PSScriptRoot -Parent)
$msDir = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_multiseed"
$seeds = @(20260819, 20260820, 20260821, 20260822, 20260823, 20260824, 20260825, 20260826)
$outCsv = "$msDir/core_mechanism_radial_summary.csv"

$rows = @()
foreach ($s in $seeds) {
    $pre = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms$s/report/pre_first_break_radial_bins.csv"
    $fab = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms$s/report/sphere_fabric_radial_bins.csv"
    $fb = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms$s/report/first_break_diag.csv"
    if (-not (Test-Path $pre)) { Write-Warning "missing $pre"; continue }
    $preRows = Import-Csv $pre
    $fbRow = Import-Csv $fb | Select-Object -First 1
    $fabMap = @{}
    if (Test-Path $fab) {
        Import-Csv $fab | ForEach-Object {
            $key = "$($_.bin_lo)-$($_.bin_hi)"
            $fabMap[$key] = $_
        }
    }
    foreach ($b in $preRows) {
        $key = "$($b.bin_lo)-$($b.bin_hi)"
        $sp = if ($fabMap.ContainsKey($key)) { [int]$fabMap[$key].n_spheres } else { '' }
        $rows += [pscustomobject]@{
            pack_seed        = $s
            pre_step         = $b.step
            first_r_over_Rd  = $fbRow.r_over_Rd
            bin_lo           = $b.bin_lo
            bin_hi           = $b.bin_hi
            n_ff_tensile     = $b.n_ff_tensile
            max_util         = $b.max_util
            mean_fn_tensile  = $b.mean_fn_tensile
            n_spheres        = $sp
        }
    }
}
if ($rows.Count -lt 1) { throw "no radial bin data — re-run multiseed with core diag enabled" }
$rows | Export-Csv $outCsv -NoTypeInformation -Encoding utf8

Write-Host "Wrote $outCsv"
$peak = $rows | Group-Object pack_seed | ForEach-Object {
    $max = ($_.Group | Sort-Object { [double]$_.max_util } -Descending | Select-Object -First 1)
    [pscustomobject]@{ pack_seed = $_.Name; peak_bin = "$($max.bin_lo)-$($max.bin_hi)"; peak_max_util = $max.max_util; first_r = $max.first_r_over_Rd }
}
Write-Host "`nPeak tensile-util bin per seed:"
$peak | Format-Table -AutoSize
