$ErrorActionPreference = "Continue"
Set-Location -LiteralPath (Join-Path $PSScriptRoot "..")

function Wait-Exclusive {
    while ($true) {
        $p = Get-CimInstance Win32_Process -Filter "Name='FemDem.exe'"
        if (-not $p) { return }
        Write-Output ("WAIT other FemDem running: " + (($p | ForEach-Object { ($_.CommandLine -split '\\')[-1] }) -join '; ') + " " + (Get-Date -Format s))
        Start-Sleep -Seconds 300
    }
}

function Check-Done([string]$Stem, [int]$N) {
    $tip = Join-Path (Get-Location) "out-$Stem\zMonitor-Node-tip.csv"
    if (-not (Test-Path $tip)) { return "no monitor" }
    $last = Get-Content $tip -Tail 1
    if ($last -match 'nan|inf') { return "NaN/Inf in last row" }
    if ($last -notmatch '^\s*(\d+)') { return "bad last row" }
    if ([int]$Matches[1] -lt $N) { return "stopped at step $($Matches[1])" }
    return "OK"
}

$runs = @(
    @{ Stem = "cantilever_fe_static_refined_C3_lc0048"; N = 2006100 },
    @{ Stem = "cantilever_fe_static_refined_C3_lc0040"; N = 2338200 }
)
foreach ($r in $runs) {
    Wait-Exclusive
    Write-Output ("START " + $r.Stem + " " + (Get-Date -Format s))
    python tools/run_cantilever_static.py ($r.Stem + ".inp")
    $st = Check-Done $r.Stem $r.N
    Write-Output ("END " + $r.Stem + " status=" + $st + " " + (Get-Date -Format s))
    if ($st -ne "OK") { Write-Output "CHAIN_STOP"; exit 1 }
}
Write-Output "CHAIN_DONE"
