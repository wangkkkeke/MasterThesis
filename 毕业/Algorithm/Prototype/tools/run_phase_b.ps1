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
  'driver/driver_br2_projection_phase_b.c'
)
& gcc -std=c99 -Wall -Wextra -O2 -Iinclude -Ivis -o proto_br2_proj_phase_b.exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit 1 }

$cases = @(
  @{ sweep='B2'; label='slow';   out='Result/BR2_Projection_PhaseB_B2_ramp_slow';   ramp='8.0e-4'; kn='1.0' },
  @{ sweep='B2'; label='baseline'; out='Result/BR2_Projection_PhaseB_B2_ramp_baseline'; ramp='5.0e-4'; kn='1.0' },
  @{ sweep='B2'; label='fast';   out='Result/BR2_Projection_PhaseB_B2_ramp_fast';   ramp='1.25e-4'; kn='1.0' },
  @{ sweep='B1'; label='small';  out='Result/BR2_Projection_PhaseB_B1_kn_small';  ramp='5.0e-4'; kn='0.25' },
  @{ sweep='B1'; label='baseline'; out='Result/BR2_Projection_PhaseB_B1_kn_baseline'; ramp='5.0e-4'; kn='1.0' },
  @{ sweep='B1'; label='large';  out='Result/BR2_Projection_PhaseB_B1_kn_large';  ramp='5.0e-4'; kn='4.0' }
)

$rows = @()
foreach ($c in $cases) {
  Write-Host "=== $($c.sweep) $($c.label) ==="
  & .\proto_br2_proj_phase_b.exe --out $c.out --sweep $c.sweep --label $c.label --ramp $c.ramp --kn-scale $c.kn
  $rc = $LASTEXITCODE
  $sens = Join-Path $c.out "report/sensitivity.csv"
  if (Test-Path $sens) {
    $h = @{}
    Get-Content $sens | Select-Object -Skip 1 | ForEach-Object {
      $p = $_ -split ',', 2
      if ($p.Count -ge 2) { $h[$p[0]] = $p[1] }
    }
    $rows += [PSCustomObject]@{
      sweep = $c.sweep; label = $c.label; exit = $rc
      r_over_Rd = $h['first_break_r_over_Rd']
      x = $h['first_break_x']; y = $h['first_break_y']
      max_v = $h['max_sphere_speed']; max_pen = $h['max_pen_plate_dem']
      peak = $h['peak_load']; sigma_t = $h['peak_sigma_t_eq']
      M1 = $h['M1']; M2 = $h['M2']; iface = $h['iface_breaks']
    }
  }
}

$sumDir = "Result/BR2_Projection_PhaseB"
New-Item -ItemType Directory -Force -Path $sumDir | Out-Null
$rows | Export-Csv -Path "$sumDir/summary.csv" -NoTypeInformation
$rows | Format-Table -AutoSize
Write-Host "Wrote $sumDir/summary.csv"
