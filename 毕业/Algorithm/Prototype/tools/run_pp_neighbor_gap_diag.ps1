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
  'sphere/sphere_find_host_tet.c','sphere/sphere_proxy_update.c','sphere/sphere_pack_clip.c',
  'bond/bond_search_neighbor.c','bond/candidate_list.c','bond/interaction_build_bonds.c',
  'packing/packing_uniform_random.c','packing/packing_rsa.c',
  'mesh/mesh_import_gmsh.c',
  'driver/driver_br2_pp_neighbor_gap_diag.c'
)
& gcc -std=c99 -Wall -Wextra -O2 -Iinclude -Ivis -o proto_pp_gap_diag.exe @srcs -lm
if ($LASTEXITCODE -ne 0) { exit 1 }

$rootOut = "Result/BR2_PP_Neighbor_Gap_Diag"
New-Item -ItemType Directory -Force -Path $rootOut | Out-Null

$cases = @(
  @{ label='C0'; pack='SC';            out="$rootOut/SC" },
  @{ label='C1'; pack='RSA_LOOSE';     out="$rootOut/RSA_LOOSE" },
  @{ label='C2'; pack='RSA_TOUCH';     out="$rootOut/RSA_TOUCH" },
  @{ label='C3'; pack='RSA_TOUCH_R09'; out="$rootOut/RSA_TOUCH_R09" },
  @{ label='C4'; pack='DENSE_TOUCH';   out="$rootOut/DENSE_TOUCH" }
)

$all = @()
foreach ($c in $cases) {
  Write-Host "=== $($c.pack) ==="
  & .\proto_pp_gap_diag.exe --out $c.out --pack $c.pack --label $c.label
  $sum = Join-Path $c.out "report/criterion_summary.csv"
  if (Test-Path $sum) {
    Get-Content $sum | Select-Object -Skip 1 | ForEach-Object {
      $all += "$($c.pack),$_"
    }
  }
}

$hdr = "pack,label,criterion,mode,param,n_cand,n_bond,rcut,baseline_gap_tol,R_sphere"
@($hdr) + $all | Set-Content "$rootOut/summary_all.csv" -Encoding UTF8
Write-Host "Wrote $rootOut/summary_all.csv ($($all.Count) rows)"
