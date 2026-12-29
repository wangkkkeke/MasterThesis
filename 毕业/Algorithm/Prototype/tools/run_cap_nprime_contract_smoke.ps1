# CAP-N′ / Contact / Bond Builder contract smoke (synthetic only; no BR2)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)

make adr027_cap_nprime_smoke
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

$exe = "proto_adr027_cap_nprime_smoke"
if (-not (Test-Path $exe)) { $exe = ".\proto_adr027_cap_nprime_smoke.exe" }

& $exe
exit $LASTEXITCODE
