# Monitor Lh50 6-layer FemDem; wake when PID exits. ASCII paths via relative cwd.
$ErrorActionPreference = "SilentlyContinue"
Set-Location -LiteralPath $PSScriptRoot
Set-Location ..
$log = Join-Path (Get-Location) 'run_cantilever_fe_Lh50_6layer.log'
$pidFile = Join-Path (Get-Location) 'out-slender_Lh50_benchmark\femdem_6layer.pid'
$targetPid = 30416
if (Test-Path $pidFile) {
    $t = (Get-Content $pidFile -Raw).Trim()
    if ($t -match '^\d+$') { $targetPid = [int]$t }
}

while ($true) {
    Start-Sleep -Seconds 120
    $alive = Get-Process -Id $targetPid -ErrorAction SilentlyContinue
    if ($null -eq $alive) {
        $ok = $false
        if (Test-Path $log) {
            $txt = Get-Content $log -Raw -ErrorAction SilentlyContinue
            if ($txt -match 'all-|step 16560722') { $ok = $true }
        }
        if ($ok) {
            Write-Output 'AGENT_LOOP_WAKE_lh50_6layer_done {"prompt":"Lh50 6-layer FemDem finished. Run python tools/post_Lh50_4vs6layer.py and deliver final report per user section 11. No 8-layer. No retune."}'
        } else {
            Write-Output 'AGENT_LOOP_WAKE_lh50_6layer_done {"prompt":"Lh50 6-layer FemDem process exited early. Inspect log and out dir. Do not start 8-layer. Do not retune."}'
        }
        break
    }
}
