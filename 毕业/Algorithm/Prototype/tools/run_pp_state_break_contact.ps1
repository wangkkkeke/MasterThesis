# PP State / Break→Contact Capability (no BR2/coupling)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)
$env:Path = "C:\msys64\ucrt64\bin;" + $env:Path

$srcs = @(
  "mesh/proto_soa.c", "mesh/proto_memory.c", "mesh/proto_init.c",
  "bond/bond_search_neighbor.c", "bond/candidate_list.c",
  "bond/interaction_build_bonds.c", "bond/interaction_build_contacts.c",
  "bond/neighbor_search_geom.c", "bond/pp_contact_table.c",
  "bond/bond_create.c", "bond/bond_force.c", "bond/bond_break.c",
  "bond/bond_result_emit.c",
  "result/interaction_result.c", "assembly/interaction_assembly.c",
  "interaction/pp_contact_force.c", "interaction/pp_interaction_apply.c",
  "interaction/pp_state_policy.c",
  "driver/driver_adr027_pp_state_break_contact.c"
)
$exe = "proto_adr027_pp_state.exe"
gcc -std=c99 -Wall -Wextra -O0 -g -Iinclude -Ivis -o $exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& ".\$exe"
exit $LASTEXITCODE
