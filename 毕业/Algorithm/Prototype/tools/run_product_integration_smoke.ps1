# ADR027 Product Integration Smoke (CAP-N′…State under coupling; no BR2 default)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)
$env:Path = "C:\msys64\ucrt64\bin;" + $env:Path

$srcs = @(
  "mesh/proto_soa.c", "mesh/proto_memory.c", "mesh/proto_init.c",
  "geometry/point_in_tet.c", "geometry/barycentric.c", "geometry/shape_function.c",
  "sphere/sphere_generate.c", "sphere/sphere_generate_regular.c",
  "sphere/sphere_classify.c", "sphere/sphere_clear_force.c",
  "sphere/sphere_find_host_tet.c", "sphere/sphere_proxy_update.c",
  "bond/bond_search_neighbor.c", "bond/candidate_list.c",
  "bond/interaction_build_bonds.c", "bond/interaction_build_contacts.c",
  "bond/neighbor_search_geom.c", "bond/pp_contact_table.c",
  "bond/bond_create.c", "bond/bond_force.c", "bond/bond_break.c",
  "bond/bond_result_emit.c",
  "result/interaction_result.c", "assembly/interaction_assembly.c",
  "interaction/pp_contact_force.c", "interaction/pp_interaction_apply.c",
  "interaction/pp_state_policy.c", "interaction/pc_attach.c",
  "fem/driver_fem_step.c", "fem/fem_solver.c", "dem/dem_solver.c",
  "coupling/force_mapping_proxy_to_tet.c", "coupling/coupling_step.c",
  "driver/driver_adr027_product_integration_smoke.c"
)
$exe = "proto_adr027_product_integration_smoke.exe"
gcc -std=c99 -Wall -Wextra -O0 -g -Iinclude -Ivis -o $exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& ".\$exe"
exit $LASTEXITCODE
