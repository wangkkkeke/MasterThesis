param([int]$Seed = 20260819)

Set-Location (Split-Path $PSScriptRoot -Parent)
$msDir = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_multiseed"
$base = "Result/BR2_D3_P3_fabric_audit_ms$Seed"
$ctrl = "Result/BR2_D3_P3_fabric_ctrl_band15_ms$Seed"
$outTxt = "$msDir/fabric_diagnosis_s$Seed.txt"

function Show-Stage($label, $dir) {
    $stages = @("post_pack", "post_geom_clip", "post_mask_clip")
    Write-Output ""
    Write-Output "[$label] OUT=$dir"
    foreach ($st in $stages) {
        $p = Join-Path $dir "report/sphere_fabric_radial_$st.csv"
        if (-not (Test-Path $p)) { Write-Output "  missing $st"; continue }
        $rows = Import-Csv $p
        $center = ($rows | Where-Object { $_.bin_lo -eq '0.0000' } | Select-Object -First 1).n_spheres
        $y0 = $null
        $yp = Join-Path $dir "report/strip_axis_y_$st.csv"
        if (Test-Path $yp) {
            $y0 = (Import-Csv $yp | Where-Object { $_.bin_lo -eq '0.0000' } | Select-Object -First 1).n_spheres_on_axis_strip
        }
        $n = ($rows | Measure-Object -Property n_spheres -Sum).Sum
        Write-Output ("  {0}: n_total={1} center_r_bin={2} axis_y0_bin={3}" -f $st, $n, $center, $y0)
    }
}

$lines = @()
$lines += "BR2 fabric diagnosis seed=$Seed"
$lines += "Question: why is disk-center FF fabric empty before load?"
$lines += ""
$lines += Show-Stage "BASELINE band_scale=1.0" $base
$lines += Show-Stage "CONTROL band_scale=1.5" $ctrl

$lines += ""
$lines += "Interpretation hints:"
$lines += "- center_r_bin = spheres in r/Rd [0,0.05)"
$lines += "- axis_y0_bin = on-axis strip (|x|/Rd<0.05) spheres in |y|/Rd [0,0.05)"
$lines += "- if post_pack has center but post_mask_clip loses it -> strip clip removes center"
$lines += "- if axis_y0_bin=0 at post_mask -> no load-axis sphere at geometric center"

$lines | Set-Content $outTxt -Encoding utf8
Write-Host "Wrote $outTxt"
Get-Content $outTxt
