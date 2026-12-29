# Backfill BR2 multiseed verdict fields into per-seed gates.csv
Set-Location (Split-Path $PSScriptRoot -Parent)
$msDir = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_multiseed"
$verdict = Get-Content "$msDir/multiseed_verdict.txt" -Raw

$seeds = Import-Csv "$msDir/first_break_multiseed.csv"
foreach ($row in $seeds) {
    $s = $row.pack_seed
    $gates = "Result/BR2_D3_P3_t1b45_t2_p7t2_p8_ms$s/report/gates.csv"
    if (-not (Test-Path $gates)) { Write-Warning "skip $gates"; continue }
    $lines = Get-Content $gates
    $lines = $lines | Where-Object {
        $_ -notmatch '^(br2_verdict|interface_controlled_first_break|off_axis_first_break|off_center_first_break|off_axis_class),'
    }
    $onAxis = [double]$row.on_load_axis -eq 1
    $rRd = [double]$row.r_over_Rd
    $iface = if ($row.geom_zone -eq 'INTERFACE') { 'YES' } else { 'NO' }
    $offAxis = if ($onAxis) { 'NO' } else { 'YES' }
    $offCenter = if ($rRd -gt 0.15) { 'YES' } else { 'NO' }
    $lines += "br2_verdict,P3 CORE-PASS / BRAZILIAN-STRICT-FAIL"
    $lines += "interface_controlled_first_break,$iface"
    $lines += "off_axis_first_break,$offAxis"
    $lines += "off_center_first_break,$offCenter"
    $lines += "off_axis_class,RANDOM PACKING + MILD SYSTEMATIC BIAS"
    $lines | Set-Content $gates -Encoding utf8
    Write-Host "patched $gates"
}

Write-Host "verdict file: $msDir/multiseed_verdict.txt"
