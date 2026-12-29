# Health check for disc_cutter_roll_dem_formal_s5k. No Python required.
# Does not delete solver files.
#   powershell -NoProfile -ExecutionPolicy Bypass -File collect_formal_s5k.ps1 D:\w-brazil\out-disc_cutter_roll_dem_formal_s5k
$ErrorActionPreference = "Stop"
$Cx0 = -0.04136895172
$Cy = 0.28699442388
$Rim = 0.216
$Rp = 0.0028
$Zlim = 0.0113

function Resolve-OutDir([string]$Arg) {
    if ($Arg) {
        if (-not (Test-Path -LiteralPath $Arg)) { throw "folder not found: $Arg" }
        return (Resolve-Path -LiteralPath $Arg).Path
    }
    $here = Get-Location
    $hit = @(Get-ChildItem -LiteralPath $here -Filter "*-dem-particles-*.vtk" -File -ErrorAction SilentlyContinue)
    if ($hit.Count -gt 0) { return $here.Path }
    throw "pass the out folder, for example D:\w-brazil\out-disc_cutter_roll_dem_formal_s5k"
}

function Get-Step([string]$Name) {
    return [int]($Name.Substring(0, $Name.LastIndexOf(".")) -split "-")[-1]
}

function Parse-Double([string]$Text) {
    return [double]::Parse($Text, [Globalization.CultureInfo]::InvariantCulture)
}

function Read-Monitor([string]$Path) {
    $rows = New-Object System.Collections.Generic.List[object]
    $lines = [IO.File]::ReadAllLines($Path)
    for ($i = 1; $i -lt $lines.Length; $i++) {
        $line = $lines[$i].Trim()
        if ($line.Length -eq 0) { continue }
        $c = $line.Split(",")
        if ($c.Length -lt 18) { continue }
        $rows.Add([pscustomobject]@{
            Step = [int](Parse-Double $c[0].Trim())
            Ux   = Parse-Double $c[3].Trim()
            Fx   = Parse-Double $c[15].Trim()
            Fy   = Parse-Double $c[16].Trim()
            Fz   = Parse-Double $c[17].Trim()
        })
    }
    return $rows
}

function Read-Particles([string]$Path) {
    $sr = New-Object System.IO.StreamReader($Path)
    $mode = ""
    $need = 0
    $xyz = $null; $vel = $null; $disp = $null; $mass = $null
    $ix = 0; $iv = 0; $id = 0; $im = 0
    try {
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("POINTS ")) {
                $need = [int]($line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)[1])
                $xyz = New-Object "double[]" ($need * 3)
                $mode = "xyz"; $ix = 0
                continue
            }
            if ($line.StartsWith("SCALARS mass ")) { $mode = "mass-lookup"; continue }
            if ($line.StartsWith("VECTORS velocity")) {
                $vel = New-Object "double[]" ($need * 3)
                $mode = "vel"; $iv = 0
                continue
            }
            if ($line.StartsWith("VECTORS displacement")) {
                $disp = New-Object "double[]" ($need * 3)
                $mode = "disp"; $id = 0
                continue
            }
            if ($mode -eq "mass-lookup") { $mode = "mass"; $mass = New-Object "double[]" $need; $im = 0; continue }
            if ($mode -eq "xyz") {
                $p = $line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
                $xyz[$ix] = Parse-Double $p[0]
                $xyz[$ix + 1] = Parse-Double $p[1]
                $xyz[$ix + 2] = Parse-Double $p[2]
                $ix += 3
                if ($ix -ge $need * 3) { $mode = "" }
                continue
            }
            if ($mode -eq "vel") {
                $p = $line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
                $vel[$iv] = Parse-Double $p[0]
                $vel[$iv + 1] = Parse-Double $p[1]
                $vel[$iv + 2] = Parse-Double $p[2]
                $iv += 3
                if ($iv -ge $need * 3) { $mode = "" }
                continue
            }
            if ($mode -eq "disp") {
                $p = $line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
                $disp[$id] = Parse-Double $p[0]
                $disp[$id + 1] = Parse-Double $p[1]
                $disp[$id + 2] = Parse-Double $p[2]
                $id += 3
                if ($id -ge $need * 3) { $mode = "" }
                continue
            }
            if ($mode -eq "mass") {
                $mass[$im] = Parse-Double $line.Trim()
                $im++
                if ($im -ge $need) { $mode = "" }
            }
        }
    } finally { $sr.Close() }
    if ($null -eq $xyz -or $null -eq $vel -or $null -eq $mass) { throw "particle vtk missing fields: $Path" }
    return @{ N = $need; Xyz = $xyz; Vel = $vel; Disp = $disp; Mass = $mass }
}

function Measure-Frame($Part, [double]$Ux) {
    $cx = $Cx0 + $Ux
    $n = $Part.N
    $xyz = $Part.Xyz; $vel = $Part.Vel; $disp = $Part.Disp; $mass = $Part.Mass
    $ncon = 0
    $maxOv = 0.0
    $xmin = 1e99; $xmax = -1e99
    $ymax = -1e99
    $nfly = 0
    $mx = 0.0; $my = 0.0; $mz = 0.0; $mt = 0.0
    $reach = $Rim + $Rp
    for ($i = 0; $i -lt $n; $i++) {
        $x = $xyz[3 * $i]; $y = $xyz[3 * $i + 1]; $z = $xyz[3 * $i + 2]
        if ($y -gt $ymax) { $ymax = $y }
        $fly = $false
        if ($null -ne $disp) {
            $dx = $disp[3 * $i]; $dy = $disp[3 * $i + 1]; $dz = $disp[3 * $i + 2]
            $mag = [Math]::Sqrt($dx * $dx + $dy * $dy + $dz * $dz)
            if ($mag -gt 0.005 -or $y -gt 0.09) { $fly = $true }
        } elseif ($y -gt 0.09) { $fly = $true }
        if ($fly) { $nfly++ }
        if ($y -gt 0.006) {
            $m = $mass[$i]
            $mt += $m
            $mx += $m * $vel[3 * $i]
            $my += $m * $vel[3 * $i + 1]
            $mz += $m * $vel[3 * $i + 2]
        }
        if ([Math]::Abs($z) -gt $Zlim) { continue }
        $dx = $x - $cx; $dy = $y - $Cy
        $dist = [Math]::Sqrt($dx * $dx + $dy * $dy)
        $ov = $reach - $dist
        if ($ov -gt 0) {
            $ncon++
            if ($ov -gt $maxOv) { $maxOv = $ov }
            if ($x -lt $xmin) { $xmin = $x }
            if ($x -gt $xmax) { $xmax = $x }
        }
    }
    $vcm = 0.0
    if ($mt -gt 0) {
        $vx = $mx / $mt; $vy = $my / $mt; $vz = $mz / $mt
        $vcm = [Math]::Sqrt($vx * $vx + $vy * $vy + $vz * $vz)
    }
    if ($ncon -eq 0) { $xmin = ""; $xmax = "" }
    return [pscustomobject]@{
        Ncontact = $ncon
        MaxOverlapMm = $maxOv * 1000.0
        ContactXmin = $xmin
        ContactXmax = $xmax
        Ymax = $ymax
        Nfly = $nfly
        Vcm = $vcm
    }
}

$out = Resolve-OutDir $(if ($args.Count -gt 0) { $args[0] } else { $null })
$parent = Split-Path -Parent $out
$monFile = Get-ChildItem -LiteralPath $out -Filter "zMonitor-Node-cutter.csv" -File | Select-Object -First 1
if ($null -eq $monFile) { throw "missing zMonitor-Node-cutter.csv in $out" }
$mons = Read-Monitor $monFile.FullName
$byStep = @{}
foreach ($m in $mons) { $byStep[$m.Step] = $m }

$partMap = @{}
Get-ChildItem -LiteralPath $out -Filter "*-dem-particles-*.vtk" -File | ForEach-Object { $partMap[(Get-Step $_.Name)] = $_.FullName }

$lines = New-Object System.Collections.Generic.List[string]
$lines.Add("step,Ux_m,Fx_N,Fy_N,Fz_N,Ncontact,max_overlap_mm,contact_xmin,contact_xmax,ymax_m,n_fly,Vcm_m_s")
$want = @(1, 1000, 2000, 3000, 4000, 5000)
foreach ($s in ($byStep.Keys | Sort-Object)) {
    if ($want -notcontains $s) { continue }
    $m = $byStep[$s]
    $nc = ""; $ov = ""; $x0 = ""; $x1 = ""; $ymax = ""; $nfly = ""; $vcm = ""
    if ($partMap.ContainsKey($s)) {
        Write-Host "reading particles step $s"
        $frame = Measure-Frame (Read-Particles $partMap[$s]) $m.Ux
        $nc = $frame.Ncontact
        $ov = "{0:G6}" -f $frame.MaxOverlapMm
        $x0 = $frame.ContactXmin
        $x1 = $frame.ContactXmax
        $ymax = "{0:G6}" -f $frame.Ymax
        $nfly = $frame.Nfly
        $vcm = "{0:G6}" -f $frame.Vcm
    }
    $lines.Add(("{0},{1:G8},{2:G8},{3:G8},{4:G8},{5},{6},{7},{8},{9},{10},{11}" -f `
        $s, $m.Ux, $m.Fx, $m.Fy, $m.Fz, $nc, $ov, $x0, $x1, $ymax, $nfly, $vcm))
    Write-Host ("step {0} Ux={1:G6} Fx={2:G6} Fy={3:G6} Ncontact={4} overlap_mm={5} Vcm={6} nfly={7}" -f `
        $s, $m.Ux, $m.Fx, $m.Fy, $nc, $ov, $vcm, $nfly)
}

$stemTag = Split-Path -Leaf $out
if ($stemTag.StartsWith("out-")) { $stemTag = $stemTag.Substring(4) }
$summary = Join-Path $parent ($stemTag + "_health.csv")
[IO.File]::WriteAllLines($summary, $lines)
$txt = Join-Path $parent ($stemTag + "_health.txt")
$note = New-Object System.Collections.Generic.List[string]
$note.Add("$stemTag health")
$note.Add("overlap uses the outer rim circle R=0.216 and |z|<0.0113, plus particle radius 0.0028.")
$note.Add("n_fly = displacement > 5 mm or center y > 0.09 m.")
if ($byStep.ContainsKey(1)) {
    $f1 = $byStep[1]
    $big = ([Math]::Abs($f1.Fx) -gt 1e6) -or ([Math]::Abs($f1.Fy) -gt 1e6)
    $note.Add(("step1_MN_impact={0} Fx={1:G6} Fy={2:G6}" -f $big, $f1.Fx, $f1.Fy))
}
$console = Get-ChildItem -LiteralPath $out -Filter "zConsolePrint-*.dat" -File | Select-Object -First 1
if ($null -ne $console) {
    $tail = Get-Content -LiteralPath $console.FullName -Tail 5
    $note.Add("console_tail:")
    foreach ($t in $tail) { $note.Add($t) }
}
$note.Add("")
foreach ($line in $lines) { $note.Add($line) }
[IO.File]::WriteAllLines($txt, $note)

$zpath = Join-Path $parent ($stemTag + "_collect.zip")
if (Test-Path -LiteralPath $zpath) { Remove-Item -LiteralPath $zpath -Force }
Add-Type -AssemblyName System.IO.Compression
Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [System.IO.Compression.ZipFile]::Open($zpath, [System.IO.Compression.ZipArchiveMode]::Create)
try {
    [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $summary, ($stemTag + "_health.csv"))
    [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $txt, ($stemTag + "_health.txt"))
    foreach ($pat in @("zMonitor-Node-*.csv", "zConsolePrint-*.dat", "zmhis.csv", "z-time-step.dat")) {
        Get-ChildItem -LiteralPath $out -Filter $pat -File -ErrorAction SilentlyContinue | ForEach-Object {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $_.FullName, $_.Name)
        }
    }
    foreach ($s in $want) {
        if ($partMap.ContainsKey($s)) {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $partMap[$s], [IO.Path]::GetFileName($partMap[$s]))
        }
        $bond = Get-ChildItem -LiteralPath $out -Filter "*-dem-bonds-$s.vtk" -File -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($null -ne $bond) {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $bond.FullName, $bond.Name)
        }
    }
} finally { $zip.Dispose() }

$mb = [Math]::Round((Get-Item -LiteralPath $zpath).Length / 1MB, 1)
Write-Host "summary: $summary"
Write-Host "text:    $txt"
Write-Host "zip:     $zpath  ($mb MB)"
Write-Host "original files were not deleted."
