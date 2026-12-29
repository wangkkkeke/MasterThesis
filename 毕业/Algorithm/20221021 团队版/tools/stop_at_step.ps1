param(
    [Parameter(Mandatory = $true)][string]$Stem,
    [Parameter(Mandatory = $true)][int]$TargetStep
)
$ErrorActionPreference = "SilentlyContinue"
Set-Location -LiteralPath (Join-Path $PSScriptRoot "..")
$tip = Join-Path (Get-Location) "out-$Stem\zMonitor-Node-tip.csv"
while ($true) {
    Start-Sleep -Seconds 10
    $proc = Get-CimInstance Win32_Process -Filter "Name='FemDem.exe'" | Where-Object { $_.CommandLine -match [regex]::Escape("$Stem.inp") }
    if (-not $proc) { Write-Output "STOPWATCH_EXIT solver not running"; break }
    if (Test-Path $tip) {
        $last = Get-Content $tip -Tail 1
        if ($last -match '^\s*\d+\s*,\s*(\d+)') {
            if ([int]$Matches[1] -ge $TargetStep) {
                $proc | ForEach-Object { Stop-Process -Id $_.ProcessId -Force }
                Write-Output "STOPWATCH_KILLED at step $($Matches[1])"
                break
            }
        }
    }
}
