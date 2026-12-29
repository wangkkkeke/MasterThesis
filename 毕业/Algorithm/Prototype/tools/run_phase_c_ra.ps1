$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = (Get-Item "D:\WK\*\Algorithm\Prototype" -ErrorAction SilentlyContinue | Select-Object -First 1).FullName
if (-not $root) { $root = "D:\WK\毕业\Algorithm\Prototype" }
Set-Location $root

$srcs = @(
  'mesh/proto_soa.c','mesh/proto_memory.c','mesh/proto_init.c',
  'geometry/point_in_tet.c','geometry/barycentric.c','geometry/shape_function.c',
  'geometry/geometry_extractor.c','geometry/geometry_mask.c',
  'sphere/sphere_generate.c','sphere/sphere_generate_regular.c',
  'sphere/sphere_classify.c','sphere/sphere_clear_force.c',
  'sphere/sphere_find_host_tet.c','sphere/sphere_proxy_update.c','sphere/sphere_pack_clip.c','sphere/sphere_proxy_layer.c',
  'bond/bond_search_neighbor.c','bond/candidate_list.c','bond/interaction_build_bonds.c',
  'bond/bond_create.c','bond/bond_force.c','bond/bond_result_emit.c','bond/bond_break.c',
  'interaction/pp_contact_force.c','interaction/pp_interaction_apply.c','interaction/pc_attach.c',
  'fem/driver_fem_step.c','fem/fem_solver.c','dem/dem_solver.c',
  'coupling/force_mapping_proxy_to_tet.c','coupling/coupling_step.c',
  'mesh/mesh_import_gmsh.c','contact/contact_plate.c','contact/plate_motion.c',
  'result/interaction_result.c','assembly/interaction_assembly.c',
  'vtk/vtk_write.c','vtk/vtk_write_detail.c',
  'packing/packing_uniform_random.c','packing/packing_rsa.c',
  'driver/driver_br2_projection_phase_c_ra.c'
)
& gcc -std=c99 -Wall -Wextra -O2 -Iinclude -Ivis -o proto_br2_proj_phase_c_ra.exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit 1 }

$cases = @(
  @{ label='C0'; pack='SC';       out='Result/BR2_Projection_PhaseC_RA_SC' },
  @{ label='C1'; pack='RSA_RA';   out='Result/BR2_Projection_PhaseC_RA_RSA' },
  @{ label='C2'; pack='DENSE_RA'; out='Result/BR2_Projection_PhaseC_RA_DENSE' }
)

$rows = @()
foreach ($c in $cases) {
  Write-Host "=== Phase C-RA $($c.label) pack=$($c.pack) ==="
  & .\proto_br2_proj_phase_c_ra.exe --out $c.out --pack $c.pack --label $c.label
  $rc = $LASTEXITCODE
  $sens = Join-Path $c.out "report/sensitivity.csv"
  $gate = Join-Path $c.out "report/geometry_gate.csv"
  $h = @{}; $g = @{}
  if (Test-Path $sens) {
    Get-Content $sens | Select-Object -Skip 1 | ForEach-Object {
      $p = $_ -split ',', 2; if ($p.Count -ge 2) { $h[$p[0]] = $p[1] }
    }
  }
  if (Test-Path $gate) {
    Get-Content $gate | Select-Object -Skip 1 | ForEach-Object {
      $p = $_ -split ',', 2; if ($p.Count -ge 2) { $g[$p[0]] = $p[1] }
    }
  }
  $rows += [PSCustomObject]@{
    label=$c.label; pack=$c.pack; exit=$rc
    GEOM_GATE=$g['GEOM_GATE']
    n_sphere=$h['n_sphere']; Z=$h['coordination_Z']
    init_overlap=$h['init_overlap_pairs']
    max_delta_ss=$h['max_delta_ss_run']
    r_over_Rd=$h['first_break_r_over_Rd']
    peak=$h['peak_load']; M1=$h['M1']; iface=$h['iface_breaks']
  }
}

$sumDir = "Result/BR2_Projection_PhaseC_RA"
New-Item -ItemType Directory -Force -Path $sumDir | Out-Null
$rows | Export-Csv "$sumDir/summary.csv" -NoTypeInformation
$rows | Format-Table -AutoSize
Write-Host "Wrote $sumDir/summary.csv"
