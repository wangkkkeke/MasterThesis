# Post-process one full-traverse cutter run. No Python. Does not delete solver files.
# powershell -NoProfile -ExecutionPolicy Bypass -File D:\w-brazil\collect_formal_full.ps1 D:\w-brazil\out-disc_cutter_roll_dem_formal_full_st158
$ErrorActionPreference = "Stop"
$Cx0 = -0.04136895172
$Cy = 0.28699442388
$Rim = 0.216
$Rp = 0.0028
$Zlim = 0.0113
$FyContact = 100.0
$Ux0 = 0.083
$Ux1 = 0.240

function Resolve-OutDir([string]$Arg) {
    if ($Arg) {
        if (-not (Test-Path -LiteralPath $Arg)) { throw "folder not found: $Arg" }
        return (Resolve-Path -LiteralPath $Arg).Path
    }
    throw "pass the out folder"
}

function Get-Step([string]$Name) {
    return [int]($Name.Substring(0, $Name.LastIndexOf(".")) -split "-")[-1]
}

function Parse-Double([string]$Text) {
    return [double]::Parse($Text.Trim(), [Globalization.CultureInfo]::InvariantCulture)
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
            Step = [int](Parse-Double $c[0])
            Ux   = Parse-Double $c[3]
            Fx   = Parse-Double $c[15]
            Fy   = Parse-Double $c[16]
            Fz   = Parse-Double $c[17]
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
                $xyz[$ix] = Parse-Double $p[0]; $xyz[$ix + 1] = Parse-Double $p[1]; $xyz[$ix + 2] = Parse-Double $p[2]
                $ix += 3
                if ($ix -ge $need * 3) { $mode = "" }
                continue
            }
            if ($mode -eq "vel") {
                $p = $line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
                $vel[$iv] = Parse-Double $p[0]; $vel[$iv + 1] = Parse-Double $p[1]; $vel[$iv + 2] = Parse-Double $p[2]
                $iv += 3
                if ($iv -ge $need * 3) { $mode = "" }
                continue
            }
            if ($mode -eq "disp") {
                $p = $line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
                $disp[$id] = Parse-Double $p[0]; $disp[$id + 1] = Parse-Double $p[1]; $disp[$id + 2] = Parse-Double $p[2]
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
    $ncon = 0; $maxOv = 0.0; $xmin = 1e99; $xmax = -1e99; $ymax = -1e99; $nfly = 0; $nfast = 0
    $mx = 0.0; $my = 0.0; $mz = 0.0; $mt = 0.0
    $speeds = New-Object System.Collections.Generic.List[double]
    $reach = $Rim + $Rp
    $binMax = @{}
    for ($i = 0; $i -lt $n; $i++) {
        $x = $xyz[3 * $i]; $y = $xyz[3 * $i + 1]; $z = $xyz[3 * $i + 2]
        if ($y -gt $ymax) { $ymax = $y }
        $spd = 0.0
        $vx = $vel[3 * $i]; $vy = $vel[3 * $i + 1]; $vz = $vel[3 * $i + 2]
        $spd = [Math]::Sqrt($vx * $vx + $vy * $vy + $vz * $vz)
        if ($y -gt 0.006) {
            $speeds.Add($spd)
            if ($spd -gt 1.0) { $nfast++ }
            $m = $mass[$i]
            $mt += $m; $mx += $m * $vx; $my += $m * $vy; $mz += $m * $vz
        }
        if ($null -ne $disp) {
            $dx = $disp[3 * $i]; $dy = $disp[3 * $i + 1]; $dz = $disp[3 * $i + 2]
            $mag = [Math]::Sqrt($dx * $dx + $dy * $dy + $dz * $dz)
            if ($mag -gt 0.005 -or $y -gt 0.09) { $nfly++ }
        } elseif ($y -gt 0.09) { $nfly++ }
        if ([Math]::Abs($z) -lt 0.015 -and $y -gt 0.05) {
            $bin = [int][Math]::Floor($x / 0.01)
            if (-not $binMax.ContainsKey($bin) -or $y -gt $binMax[$bin]) { $binMax[$bin] = $y }
        }
        if ([Math]::Abs($z) -gt $Zlim) { continue }
        $dxc = $x - $cx; $dyc = $y - $Cy
        $dist = [Math]::Sqrt($dxc * $dxc + $dyc * $dyc)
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
        $vxm = $mx / $mt; $vym = $my / $mt; $vzm = $mz / $mt
        $vcm = [Math]::Sqrt($vxm * $vxm + $vym * $vym + $vzm * $vzm)
    }
    $med = ""; $p95 = ""; $smax = ""
    if ($speeds.Count -gt 0) {
        $arr = $speeds.ToArray()
        [Array]::Sort($arr)
        $med = $arr[[int]($arr.Length / 2)]
        $p95 = $arr[[Math]::Min($arr.Length - 1, [int](0.95 * ($arr.Length - 1)))]
        $smax = $arr[$arr.Length - 1]
    }
    if ($ncon -eq 0) { $xmin = ""; $xmax = "" }
    return [pscustomobject]@{
        Ncontact = $ncon; MaxOverlapMm = $maxOv * 1000.0
        ContactXmin = $xmin; ContactXmax = $xmax
        Ymax = $ymax; Nfly = $nfly; Vcm = $vcm
        SpeedMed = $med; SpeedP95 = $p95; SpeedMax = $smax; Nfast = $nfast
        BinMax = $binMax
    }
}

function Read-Bonds([string]$Path) {
    $sr = New-Object System.IO.StreamReader($Path)
    $pts = $null
    $flags = $null
    $np = 0; $nb = 0; $ip = 0; $ib = 0
    $mode = ""
    try {
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("POINTS ")) {
                $np = [int]($line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)[1])
                $pts = New-Object "double[]" ($np * 3)
                $mode = "pts"; $ip = 0
                continue
            }
            if ($line.StartsWith("SCALARS broken")) { $mode = "lookup"; continue }
            if ($mode -eq "lookup") { $mode = "flags"; $nb = [int]($np / 2); $flags = New-Object "int[]" $nb; $ib = 0; continue }
            if ($mode -eq "pts") {
                if ($line.StartsWith("LINES") -or $line.StartsWith("VERTICES") -or $line.StartsWith("POLYGONS")) { $mode = ""; continue }
                $p = $line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
                if ($p.Length -ge 3) {
                    $pts[$ip] = Parse-Double $p[0]; $pts[$ip + 1] = Parse-Double $p[1]; $pts[$ip + 2] = Parse-Double $p[2]
                    $ip += 3
                    if ($ip -ge $np * 3) { $mode = "" }
                }
                continue
            }
            if ($mode -eq "flags") {
                if ($line.StartsWith("SCALARS") -or $line.StartsWith("CELL")) { break }
                $s = $line.Trim()
                if ($s.Length -eq 0) { continue }
                $flags[$ib] = [int](Parse-Double $s)
                $ib++
                if ($ib -ge $nb) { break }
            }
        }
    } finally { $sr.Close() }
    $broken = 0
    $seen = @{}
    $xmin = 1e99; $xmax = -1e99; $ymin = 1e99; $ymax = -1e99; $zmin = 1e99; $zmax = -1e99
    for ($i = 0; $i -lt $nb; $i++) {
        if ($flags[$i] -eq 0) { continue }
        $broken++
        $k0 = 2 * $i
        foreach ($k in @($k0, ($k0 + 1))) {
            $x = $pts[3 * $k]; $y = $pts[3 * $k + 1]; $z = $pts[3 * $k + 2]
            $key = ("{0:F5}|{1:F5}|{2:F5}" -f $x, $y, $z)
            if (-not $seen.ContainsKey($key)) { $seen[$key] = $true }
            if ($x -lt $xmin) { $xmin = $x }; if ($x -gt $xmax) { $xmax = $x }
            if ($y -lt $ymin) { $ymin = $y }; if ($y -gt $ymax) { $ymax = $y }
            if ($z -lt $zmin) { $zmin = $z }; if ($z -gt $zmax) { $zmax = $z }
        }
    }
    if ($broken -eq 0) { $xmin = ""; $xmax = ""; $ymin = ""; $ymax = ""; $zmin = ""; $zmax = "" }
    return [pscustomobject]@{
        Nbond = $nb; Nbroken = $broken; Nparticle = $seen.Count
        Xmin = $xmin; Xmax = $xmax; Ymin = $ymin; Ymax = $ymax; Zmin = $zmin; Zmax = $zmax
    }
}

function Get-WindowStats($rows) {
    $n = $rows.Count
    if ($n -eq 0) { return $null }
    $nc = 0; $sumFy = 0.0; $sumFx = 0.0; $peak = -1e99; $peakFx = 0.0; $minFy = 1e99
    $uxa = $rows[0].Ux; $uxb = $rows[$n - 1].Ux
    foreach ($r in $rows) {
        $sumFy += $r.Fy; $sumFx += $r.Fx
        if ($r.Fy -gt $peak) { $peak = $r.Fy }
        if ([Math]::Abs($r.Fx) -gt [Math]::Abs($peakFx)) { $peakFx = $r.Fx }
        if ($r.Fy -lt $minFy) { $minFy = $r.Fy }
        if ($r.Fy -gt $FyContact) { $nc++ }
    }
    return [pscustomobject]@{
        N = $n; Ncontact = $nc; Frac = $nc / $n
        Ux0 = $uxa; Ux1 = $uxb
        FyAvg = $sumFy / $n; FyPeak = $peak; FyMin = $minFy
        FxAvg = $sumFx / $n; FxPeak = $peakFx
    }
}

function Get-LongestRun($rows) {
    $best = $null; $cur = New-Object System.Collections.Generic.List[object]
    foreach ($r in $rows) {
        if ($r.Fy -gt $FyContact) { $cur.Add($r) }
        else {
            if ($cur.Count -gt 0 -and ($null -eq $best -or $cur.Count -gt $best.Count)) {
                $best = $cur
            }
            $cur = New-Object System.Collections.Generic.List[object]
        }
    }
    if ($cur.Count -gt 0 -and ($null -eq $best -or $cur.Count -gt $best.Count)) { $best = $cur }
    return $best
}

$out = Resolve-OutDir $(if ($args.Count -gt 0) { $args[0] } else { $null })
$parent = Split-Path -Parent $out
$monFile = Get-ChildItem -LiteralPath $out -Filter "zMonitor-Node-cutter.csv" -File | Select-Object -First 1
if ($null -eq $monFile) { throw "missing zMonitor-Node-cutter.csv" }
$mons = @(Read-Monitor $monFile.FullName)
$byStep = @{}
foreach ($m in $mons) { $byStep[$m.Step] = $m }

$partMap = @{}
Get-ChildItem -LiteralPath $out -Filter "*-dem-particles-*.vtk" -File | ForEach-Object { $partMap[(Get-Step $_.Name)] = $_.FullName }
$bondMap = @{}
Get-ChildItem -LiteralPath $out -Filter "*-dem-bonds-*.vtk" -File | ForEach-Object { $bondMap[(Get-Step $_.Name)] = $_.FullName }

$keep = @()
foreach ($s in ($partMap.Keys | Sort-Object)) {
    if ($s -eq 1 -or ($s % 5000) -eq 0) { $keep += $s }
}

$frameLines = New-Object System.Collections.Generic.List[string]
$frameLines.Add("step,Ux_m,Fx_N,Fy_N,Ncontact,max_overlap_mm,contact_xmin,contact_xmax,nbond,nbroken,nbroken_particle,dmg_xmin,dmg_xmax,dmg_ymin,dmg_ymax,dmg_zmin,dmg_zmax,ymax_m,n_fly,Vcm_m_s,speed_med,speed_p95,speed_max,n_fast")
$grooveLines = New-Object System.Collections.Generic.List[string]
$grooveLines.Add("step,x0_m,x1_m,surface_y_m")

foreach ($s in $keep) {
    if (-not $byStep.ContainsKey($s)) { continue }
    $m = $byStep[$s]
    Write-Host "frame $s"
    $fr = Measure-Frame (Read-Particles $partMap[$s]) $m.Ux
    $bd = $null
    if ($bondMap.ContainsKey($s)) { $bd = Read-Bonds $bondMap[$s] }
    $nb = ""; $nbr = ""; $npb = ""; $dx0 = ""; $dx1 = ""; $dy0 = ""; $dy1 = ""; $dz0 = ""; $dz1 = ""
    if ($null -ne $bd) {
        $nb = $bd.Nbond; $nbr = $bd.Nbroken; $npb = $bd.Nparticle
        $dx0 = $bd.Xmin; $dx1 = $bd.Xmax; $dy0 = $bd.Ymin; $dy1 = $bd.Ymax; $dz0 = $bd.Zmin; $dz1 = $bd.Zmax
    }
    $frameLines.Add(("{0},{1:G8},{2:G8},{3:G8},{4},{5:G6},{6},{7},{8},{9},{10},{11},{12},{13},{14},{15},{16},{17:G6},{18},{19:G6},{20},{21},{22},{23}" -f `
        $s, $m.Ux, $m.Fx, $m.Fy, $fr.Ncontact, $fr.MaxOverlapMm, $fr.ContactXmin, $fr.ContactXmax, `
        $nb, $nbr, $npb, $dx0, $dx1, $dy0, $dy1, $dz0, $dz1, $fr.Ymax, $fr.Nfly, $fr.Vcm, $fr.SpeedMed, $fr.SpeedP95, $fr.SpeedMax, $fr.Nfast))
    foreach ($bin in ($fr.BinMax.Keys | Sort-Object)) {
        $x0 = $bin * 0.01
        $surf = $fr.BinMax[$bin] + $Rp
        if ($surf -lt 0.0745) {
            $grooveLines.Add(("{0},{1:G6},{2:G6},{3:G6}" -f $s, $x0, ($x0 + 0.01), $surf))
        }
    }
}

$cand = @($mons | Where-Object { $_.Ux -ge $Ux0 -and $_.Ux -le $Ux1 })
$candStats = Get-WindowStats $cand
$adopt = $cand
$adoptName = "candidate_0.083_0.240"
if ($null -eq $candStats) {
    $adoptName = "empty"
} elseif ($candStats.Frac -lt 0.8) {
    $run = Get-LongestRun $cand
    if ($null -ne $run -and $run.Count -gt 1 -and (($run[$run.Count - 1].Ux - $run[0].Ux) -ge 0.03)) {
        $adopt = @($run)
        $adoptName = "longest_contact_inside_candidate"
    } else {
        $adoptName = "candidate_not_confirmed"
    }
}
$ad = Get-WindowStats $adopt

$detach = 0; $prev = $false; $first = $null; $last = $null
foreach ($r in $mons) {
    $on = $r.Fy -gt $FyContact
    if ($on -and $null -eq $first) { $first = $r }
    if ($on) { $last = $r }
    if ($prev -and -not $on) { $detach++ }
    $prev = $on
}

$note = New-Object System.Collections.Generic.List[string]
$note.Add("formal full traverse. Engaged window is Ux 0.083-0.240 m.")
$note.Add("Fn = Fy. Fx is the kinematic constraint force. CC is not the main result.")
$note.Add("Contact sample: Fy > 100 N. Overlap uses rim R=0.216 and |z|<0.0113.")
$note.Add("Broken particle = unique endpoint of a bond with broken=1.")
$note.Add("Groove rows are x-bins whose surface y is below 0.0745 m.")
$note.Add(("monitor_rows={0} vtk_frames={1}" -f $mons.Count, $keep.Count))
if ($null -ne $first) { $note.Add(("first_contact step={0} Ux={1:G6} Fy={2:G6}" -f $first.Step, $first.Ux, $first.Fy)) }
if ($null -ne $last) { $note.Add(("last_contact step={0} Ux={1:G6} Fy={2:G6}" -f $last.Step, $last.Ux, $last.Fy)) }
$note.Add(("detachments={0}" -f $detach))
if ($null -ne $candStats) {
    $note.Add(("candidate Ux {0:G6}..{1:G6} n={2} contact_frac={3:G4} Fy_avg={4:G6} Fy_peak={5:G6} Fy_min={6:G6} Fx_avg={7:G6} Fx_peak={8:G6}" -f `
        $candStats.Ux0, $candStats.Ux1, $candStats.N, $candStats.Frac, $candStats.FyAvg, $candStats.FyPeak, $candStats.FyMin, $candStats.FxAvg, $candStats.FxPeak))
}
$note.Add(("adopted={0}" -f $adoptName))
if ($null -ne $ad) {
    $cc = ""
    if ([Math]::Abs($ad.FyAvg) -gt 1.0) { $cc = "{0:G4}" -f ([Math]::Abs($ad.FxAvg) / [Math]::Abs($ad.FyAvg)) }
    $note.Add(("ADOPT Fn_avg={0:G6} Fn_peak={1:G6} Fx_avg={2:G6} Fx_peak={3:G6} contact_frac={4:G4} Ux={5:G6}..{6:G6} CC_not_primary={7}" -f `
        $ad.FyAvg, $ad.FyPeak, $ad.FxAvg, $ad.FxPeak, $ad.Frac, $ad.Ux0, $ad.Ux1, $cc))
}
$old = @($mons | Where-Object { $_.Ux -ge 0.06 -and $_.Ux -le 0.12 })
$oldStats = Get-WindowStats $old
if ($null -ne $oldStats) {
    $note.Add(("prior_window Ux 0.06..0.12 n={0} contact_frac={1:G4} Fy_avg={2:G6} Fx_avg={3:G6}" -f $oldStats.N, $oldStats.Frac, $oldStats.FyAvg, $oldStats.FxAvg))
}
$s1 = $byStep[1]
if ($null -ne $s1) {
    $big = ([Math]::Abs($s1.Fx) -gt 1e6) -or ([Math]::Abs($s1.Fy) -gt 1e6)
    $note.Add(("step1_MN_impact={0} Fx={1:G6} Fy={2:G6}" -f $big, $s1.Fx, $s1.Fy))
}
$console = Get-ChildItem -LiteralPath $out -Filter "zConsolePrint-*.dat" -File | Select-Object -First 1
if ($null -ne $console) {
    $raw = [IO.File]::ReadAllText($console.FullName)
    $note.Add(("console_has_all_done={0}" -f ($raw.Contains("all-"))))
}
$note.Add("")
foreach ($line in $frameLines) { $note.Add($line) }

$stemTag = Split-Path -Leaf $out
if ($stemTag.StartsWith("out-")) { $stemTag = $stemTag.Substring(4) }
$summary = Join-Path $parent ($stemTag + "_health.csv")
$txt = Join-Path $parent ($stemTag + "_health.txt")
$groove = Join-Path $parent ($stemTag + "_groove.csv")
[IO.File]::WriteAllLines($summary, $frameLines)
[IO.File]::WriteAllLines($txt, $note)
[IO.File]::WriteAllLines($groove, $grooveLines)

$zpath = Join-Path $parent ($stemTag + "_collect.zip")
if (Test-Path -LiteralPath $zpath) { Remove-Item -LiteralPath $zpath -Force }
Add-Type -AssemblyName System.IO.Compression
Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [System.IO.Compression.ZipFile]::Open($zpath, [System.IO.Compression.ZipArchiveMode]::Create)
try {
    foreach ($f in @($summary, $txt, $groove)) {
        [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $f, [IO.Path]::GetFileName($f))
    }
    foreach ($pat in @("zMonitor-Node-*.csv", "zConsolePrint-*.dat", "zmhis.csv", "z-time-step.dat")) {
        Get-ChildItem -LiteralPath $out -Filter $pat -File -ErrorAction SilentlyContinue | ForEach-Object {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $_.FullName, $_.Name)
        }
    }
    foreach ($s in $keep) {
        if ($partMap.ContainsKey($s)) {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $partMap[$s], [IO.Path]::GetFileName($partMap[$s]))
        }
        if ($bondMap.ContainsKey($s)) {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $bondMap[$s], [IO.Path]::GetFileName($bondMap[$s]))
        }
    }
} finally { $zip.Dispose() }

Get-Content -LiteralPath $txt
$mb = [Math]::Round((Get-Item -LiteralPath $zpath).Length / 1MB, 1)
Write-Host "summary: $summary"
Write-Host "text:    $txt"
Write-Host "groove:  $groove"
Write-Host "zip:     $zpath  ($mb MB)"
Write-Host "original files were not deleted."
