# CAP-N′ Topology Builder Capability Verification (no force/coupling/BR2)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)

$srcs = @(
  "mesh/proto_soa.c", "mesh/proto_memory.c", "mesh/proto_init.c",
  "bond/bond_search_neighbor.c", "bond/candidate_list.c",
  "bond/interaction_build_bonds.c", "bond/interaction_build_contacts.c",
  "bond/neighbor_search_geom.c", "bond/pp_contact_table.c", "bond/bond_create.c",
  "interaction/pp_state_policy.c",
  "driver/driver_adr027_cap_nprime_builder_capability.c"
)
$exe = "proto_adr027_cap_nprime_builder.exe"
gcc -std=c99 -Wall -Wextra -O0 -g -Iinclude -Ivis -o $exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& ".\$exe"
exit $LASTEXITCODE
