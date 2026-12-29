# Periodic progress tick for Lh50 6-layer (every 2 hours). ASCII-only body.
$ErrorActionPreference = "SilentlyContinue"
Set-Location -LiteralPath $PSScriptRoot
Set-Location ..
$log = Join-Path (Get-Location) 'run_cantilever_fe_Lh50_6layer.log'
$tip = Join-Path (Get-Location) 'out-cantilever_fe_Lh50_6layer\zMonitor-Node-tip_center.csv'
$status = Join-Path (Get-Location) 'out-slender_Lh50_benchmark\RUN_STATUS_6layer.txt'
$nstep = 16560722

while ($true) {
    Start-Sleep -Seconds 7200
    $step = '?'
    $done = 'False'
    if (Test-Path $tip) {
        $last = Get-Content $tip -Tail 1
        if ($last -match '^\s*(\d+)\s*,') { $step = $Matches[1] }
    }
    if (Test-Path $log) {
        $raw = Get-Content $log -Raw -ErrorAction SilentlyContinue
        if ($raw -match 'all-') { $done = 'True' }
        $m = [regex]::Matches([string]$raw, 'step:\s+(\d+)')
        if ($m.Count -gt 0) { $step = $m[$m.Count - 1].Groups[1].Value }
    }
    $pct = '?'
    $eta_h = '?'
    if ($step -match '^\d+$') {
        $s = [double]$step
        $pct = [math]::Round(100.0 * $s / $nstep, 2)
        $start = Get-Date '2026-09-26 17:01:49'
        $elapsed = ((Get-Date) - $start).TotalSeconds
        if ($elapsed -gt 0 -and $s -gt 0) {
            $rate = $s / $elapsed
            if ($rate -gt 0) {
                $eta_h = [math]::Round(($nstep - $s) / $rate / 3600.0, 1)
            }
        }
        $msg = "Lh50 6-layer Pure FE - RUNNING`r`nUpdated: $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')`r`nstep=$step / $nstep ($pct pct)`r`nETA_h~$eta_h`r`ndone=$done`r`nPost: tools/post_Lh50_4vs6layer.py`r`nNo 8-layer / no retune.`r`n"
        Set-Content -Encoding utf8 -Path $status -Value $msg
    }
    Write-Output "AGENT_LOOP_TICK_lh50_6layer {`"prompt`":`"Check Lh50 6-layer progress step=$step pct=$pct ETA_h=$eta_h done=$done. If finished run post_Lh50_4vs6layer.py and report. Else update status only. No 8-layer. No retune.`"}"
}
