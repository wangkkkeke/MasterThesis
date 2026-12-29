# Phase D: D0 vs D1 widen DEM strip (freeze all else)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)
$env:Path = "C:\msys64\ucrt64\bin;" + $env:Path

$srcs = @(
  "mesh/proto_soa.c","mesh/proto_memory.c","mesh/proto_init.c",
  "geometry/point_in_tet.c","geometry/barycentric.c","geometry/shape_function.c",
  "sphere/sphere_generate.c","sphere/sphere_generate_regular.c",
  "sphere/sphere_classify.c","sphere/sphere_clear_force.c",
  "sphere/sphere_find_host_tet.c","sphere/sphere_proxy_update.c",
  "bond/bond_search_neighbor.c","bond/candidate_list.c",
  "bond/interaction_build_bonds.c","bond/bond_create.c","bond/bond_force.c",
  "bond/bond_result_emit.c","bond/bond_break.c",
  "interaction/pp_contact_force.c","interaction/pp_interaction_apply.c",
  "interaction/pp_state_policy.c","bond/pp_contact_table.c",
  "bond/interaction_build_contacts.c","bond/neighbor_search_geom.c",
  "fem/driver_fem_step.c","fem/fem_solver.c","dem/dem_solver.c",
  "coupling/force_mapping_proxy_to_tet.c","coupling/coupling_step.c",
  "interaction/pc_attach.c",
  "geometry/geometry_extractor.c","geometry/geometry_mask.c",
  "sphere/sphere_pack_clip.c","mesh/mesh_import_gmsh.c",
  "contact/contact_plate.c","contact/plate_motion.c",
  "result/interaction_result.c","assembly/interaction_assembly.c",
  "vtk/vtk_write.c","vtk/vtk_write_detail.c",
  "driver/driver_br2_projection_phase_d.c"
)
$exe = "proto_br2_proj_phase_d.exe"
Write-Host "Building Phase D..."
gcc -std=c99 -Wall -Wextra -O0 -g -Iinclude -Ivis -o $exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

foreach ($case in @("D0", "D1")) {
  Write-Host "Running Phase D $case ..."
  & ".\$exe" $case
  if ($LASTEXITCODE -ne 0) {
    Write-Host "Phase D $case failed exit=$LASTEXITCODE"
    exit $LASTEXITCODE
  }
}
Write-Host "Phase D runs done. Postprocess compare..."
python tools/phase_d_compare.py
exit $LASTEXITCODE
