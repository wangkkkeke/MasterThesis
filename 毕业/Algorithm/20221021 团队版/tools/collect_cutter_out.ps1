# Collect a small subset of a cutter out-directory. Does not delete originals.
# Run from the out folder, or pass the out folder:
#   powershell -NoProfile -ExecutionPolicy Bypass -File collect_cutter_out.ps1
#   powershell -NoProfile -ExecutionPolicy Bypass -File collect_cutter_out.ps1 D:\w-brazil\out-disc_cutter_roll_dem_leftcut
$ErrorActionPreference = "Stop"
$KeepEvery = 10000

function Resolve-OutDir([string]$Arg) {
    if ($Arg) {
        if (-not (Test-Path -LiteralPath $Arg)) { throw "folder not found: $Arg" }
        return (Resolve-Path -LiteralPath $Arg).Path
    }
    $here = Get-Location
    $bondsHere = @(Get-ChildItem -LiteralPath $here -Filter "*-dem-bonds-*.vtk" -File -ErrorAction SilentlyContinue)
    if ($bondsHere.Count -gt 0) { return $here.Path }
    $child = Join-Path $here "out-disc_cutter_roll_dem_leftcut"
    if (Test-Path -LiteralPath $child) { return (Resolve-Path -LiteralPath $child).Path }
    throw "no out folder. cd into out-disc_cutter_roll_dem_leftcut, or pass that path."
}

function Get-Step([string]$Name) {
    return [int]($Name.Substring(0, $Name.LastIndexOf(".")) -split "-")[-1]
}

function Get-BondBroken([string]$Path) {
    $n = 0
    $broken = 0
    $mode = ""
    $sr = New-Object System.IO.StreamReader($Path)
    try {
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("CELL_DATA")) {
                $n = [int]($line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)[1])
                continue
            }
            if ($line.StartsWith("SCALARS broken")) { $mode = "lookup"; continue }
            if ($mode -eq "lookup") { $mode = "flags"; continue }
            if ($mode -eq "flags") {
                if ($line.StartsWith("SCALARS") -or $line.StartsWith("CELL")) { break }
                $s = $line.Trim()
                if ($s.Length -gt 0 -and -not $s.StartsWith("L")) {
                    if ([double]$s -ne 0) { $broken++ }
                }
            }
        }
    } finally { $sr.Close() }
    return @($n, $broken)
}

function Get-ParticleBox([string]$Path) {
    $sr = New-Object System.IO.StreamReader($Path)
    try {
        $n = 0
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("POINTS")) {
                $n = [int]($line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)[1])
                break
            }
        }
        $xmin = 1e99; $xmax = -1e99; $ymin = 1e99; $ymax = -1e99
        for ($i = 0; $i -lt $n; $i++) {
            $parts = $sr.ReadLine().Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
            $x = [double]$parts[0]; $y = [double]$parts[1]
            if ($x -lt $xmin) { $xmin = $x }; if ($x -gt $xmax) { $xmax = $x }
            if ($y -lt $ymin) { $ymin = $y }; if ($y -gt $ymax) { $ymax = $y }
        }
        return @($n, $xmin, $xmax, $ymin, $ymax)
    } finally { $sr.Close() }
}

$out = Resolve-OutDir $(if ($args.Count -gt 0) { $args[0] } else { $null })
$bonds = @(Get-ChildItem -LiteralPath $out -Filter "*-dem-bonds-*.vtk" -File | Sort-Object { Get-Step $_.Name })
if ($bonds.Count -eq 0) { throw "no dem-bonds vtk in $out" }
$partMap = @{}
Get-ChildItem -LiteralPath $out -Filter "*-dem-particles-*.vtk" -File | ForEach-Object { $partMap[(Get-Step $_.Name)] = $_.FullName }
$bondMap = @{}
$steps = @()
foreach ($b in $bonds) {
    $s = Get-Step $b.Name
    $bondMap[$s] = $b.FullName
    $steps += $s
}
$last = $steps[-1]
$want = @{ 1 = $true; $last = $true }
for ($t = $KeepEvery; $t -lt $last; $t += $KeepEvery) { $want[$t] = $true }
$keep = New-Object System.Collections.Generic.List[int]
foreach ($t in ($want.Keys | Sort-Object)) {
    if ($bondMap.ContainsKey($t)) { if (-not $keep.Contains($t)) { $keep.Add($t) }; continue }
    $near = $steps | Sort-Object { [Math]::Abs($_ - $t) }, { $_ } | Select-Object -First 1
    if (([Math]::Abs($near - $t) -le $KeepEvery) -and -not $keep.Contains($near)) { $keep.Add($near) }
}

$parent = Split-Path -Parent $out
$summary = Join-Path $parent "leftcut_summary.csv"
$zpath = Join-Path $parent "leftcut_collect.zip"
$rows = New-Object System.Collections.Generic.List[string]
$rows.Add("step,n_particles,n_bonds,n_broken,xmin,xmax,ymin,ymax")
Write-Host "out: $out"
Write-Host ("bond frames {0}, keep {1}" -f $bonds.Count, $keep.Count)
$i = 0
foreach ($step in $keep) {
    $i++
    $bb = Get-BondBroken $bondMap[$step]
    if ($partMap.ContainsKey($step)) {
        $pb = Get-ParticleBox $partMap[$step]
    } else {
        $pb = @(0, "nan", "nan", "nan", "nan")
    }
    $rows.Add(("{0},{1},{2},{3},{4},{5},{6},{7}" -f $step, $pb[0], $bb[0], $bb[1], $pb[1], $pb[2], $pb[3], $pb[4]))
    Write-Host ("  [{0}/{1}] step {2}: particles {3}, bonds {4}, broken {5}" -f $i, $keep.Count, $step, $pb[0], $bb[0], $bb[1])
}
[IO.File]::WriteAllLines($summary, $rows)

if (Test-Path -LiteralPath $zpath) { Remove-Item -LiteralPath $zpath -Force }
Add-Type -AssemblyName System.IO.Compression
Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [System.IO.Compression.ZipFile]::Open($zpath, [System.IO.Compression.ZipArchiveMode]::Create)
try {
    [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $summary, "leftcut_summary.csv")
    foreach ($pat in @("zMonitor-Node-*.csv", "zConsolePrint-*.dat", "zmhis.csv", "z-time-step.dat")) {
        Get-ChildItem -LiteralPath $out -Filter $pat -File -ErrorAction SilentlyContinue | ForEach-Object {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $_.FullName, $_.Name)
        }
    }
    foreach ($step in $keep) {
        [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $bondMap[$step], [IO.Path]::GetFileName($bondMap[$step]))
        if ($partMap.ContainsKey($step)) {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $partMap[$step], [IO.Path]::GetFileName($partMap[$step]))
        }
    }
} finally { $zip.Dispose() }

$mb = [Math]::Round((Get-Item -LiteralPath $zpath).Length / 1MB, 1)
Write-Host "summary: $summary"
Write-Host "zip:     $zpath  ($mb MB)"
Write-Host "original files were not deleted."
