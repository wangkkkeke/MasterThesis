# Extract a small Brazil post-process pack. Does not delete solver files.
# No Python. Run on the machine that has the out folder, after FemDem has exited.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -File collect_brazil_out.ps1 D:\run\out-brazil_i_yf12 D:\run\out-brazil_i_edge
#
# Writes, next to each out folder:
#   <name>_frames.csv   one row per vtk frame: vmax and where bonds broke
#   <name>_peak.csv     peak plate force and the fastest particle
#   <name>_collect.zip  those two csv plus the plate monitor, console, and 4 vtk frames
$ErrorActionPreference = "Stop"

function Parse-Double([string]$Text) {
    return [double]::Parse($Text.Trim(), [Globalization.CultureInfo]::InvariantCulture)
}

function Get-Step([string]$Name) {
    return [int]($Name.Substring(0, $Name.LastIndexOf(".")) -split "-")[-1]
}

function Nearest-Step([int[]]$Steps, [int]$Target) {
    $best = $Steps[0]
    $bd = [Math]::Abs($best - $Target)
    foreach ($s in $Steps) {
        $d = [Math]::Abs($s - $Target)
        if ($d -lt $bd) { $best = $s; $bd = $d }
    }
    return $best
}

function Read-ParticleFrame([string]$Path) {
    $sr = New-Object System.IO.StreamReader($Path)
    try {
        $n = 0
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("POINTS ")) {
                $n = [int]($line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)[1])
                break
            }
        }
        if ($n -le 0) { throw "no POINTS in $Path" }
        $x = New-Object double[] $n
        $y = New-Object double[] $n
        for ($i = 0; $i -lt $n; $i++) {
            $p = $sr.ReadLine().Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
            $x[$i] = Parse-Double $p[0]
            $y[$i] = Parse-Double $p[1]
        }
        $mode = ""
        $vmax = -1.0
        $ix = 0
        $k = 0
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("SCALARS speed")) { $mode = "lookup"; continue }
            if ($mode -eq "lookup") { $mode = "vals"; continue }
            if ($mode -eq "vals") {
                if ($line.StartsWith("SCALARS") -or $line.StartsWith("VECTORS")) { break }
                $s = $line.Trim()
                if ($s.Length -eq 0) { continue }
                $v = Parse-Double $s
                if ($v -gt $vmax) { $vmax = $v; $ix = $k }
                $k++
                if ($k -ge $n) { break }
            }
        }
        if ($k -ne $n) { throw "speed count $k != particles $n in $Path" }
        return @{ N = $n; Vmax = $vmax; X = $x[$ix]; Y = $y[$ix] }
    } finally { $sr.Close() }
}

function Read-BondFrame([string]$Path) {
    $sr = New-Object System.IO.StreamReader($Path)
    try {
        $n = 0
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("POINTS ")) {
                $n = [int]($line.Split(" ", [StringSplitOptions]::RemoveEmptyEntries)[1])
                break
            }
        }
        if ($n -le 0 -or ($n % 2) -ne 0) { throw "bad POINTS $n in $Path" }
        $x = New-Object double[] $n
        $y = New-Object double[] $n
        for ($i = 0; $i -lt $n; $i++) {
            $p = $sr.ReadLine().Split(" ", [StringSplitOptions]::RemoveEmptyEntries)
            $x[$i] = Parse-Double $p[0]
            $y[$i] = Parse-Double $p[1]
        }
        $nb = $n / 2
        $mode = ""
        $broken = 0
        $center = 0
        $platen = 0
        $edge = 0
        $mid = 0
        $k = 0
        while ($null -ne ($line = $sr.ReadLine())) {
            if ($line.StartsWith("SCALARS broken")) { $mode = "lookup"; continue }
            if ($mode -eq "lookup") { $mode = "vals"; continue }
            if ($mode -eq "vals") {
                if ($line.StartsWith("SCALARS") -or $line.StartsWith("VECTORS")) { break }
                $s = $line.Trim()
                if ($s.Length -eq 0) { continue }
                if ((Parse-Double $s) -ne 0) {
                    $broken++
                    $mx = 0.5 * ($x[2 * $k] + $x[2 * $k + 1])
                    $my = 0.5 * ($y[2 * $k] + $y[2 * $k + 1])
                    $ax = [Math]::Abs($mx)
                    $ay = [Math]::Abs($my)
                    if ($ay -gt 0.018) { $platen++ }
                    elseif ($ax -lt 0.003) { $center++ }
                    elseif ($ax -gt 0.007) { $edge++ }
                    else { $mid++ }
                }
                $k++
                if ($k -ge $nb) { break }
            }
        }
        if ($k -ne $nb) { throw "broken count $k != bonds $nb in $Path" }
        return @{ Nb = $nb; Broken = $broken; Center = $center; Platen = $platen; Edge = $edge; Mid = $mid }
    } finally { $sr.Close() }
}

function Read-Plate([string]$Path) {
    $lines = [IO.File]::ReadAllLines($Path)
    if ($lines.Length -lt 2) { throw "empty monitor $Path" }
    $h = @($lines[0].Split(",") | ForEach-Object { $_.Trim() })
    $is = [array]::IndexOf($h, "nhcstep")
    $iUy = [array]::IndexOf($h, "Uy(m)")
    $iFy = [array]::IndexOf($h, "Fy(N)")
    $iVy = -1
    for ($i = 0; $i -lt $h.Length; $i++) {
        if ($h[$i].StartsWith("Vy")) { $iVy = $i; break }
    }
    if ($is -lt 0 -or $iFy -lt 0) { throw "monitor header has no nhcstep/Fy(N): $($lines[0])" }
    $rows = New-Object System.Collections.Generic.List[object]
    for ($r = 1; $r -lt $lines.Length; $r++) {
        $line = $lines[$r].Trim()
        if ($line.Length -eq 0) { continue }
        $c = $line.Split(",")
        $vy = ""
        if ($iVy -ge 0) { $vy = (Parse-Double $c[$iVy].Trim()).ToString([Globalization.CultureInfo]::InvariantCulture) }
        $uy = ""
        if ($iUy -ge 0) { $uy = (Parse-Double $c[$iUy].Trim()).ToString([Globalization.CultureInfo]::InvariantCulture) }
        $rows.Add([pscustomobject]@{
            Step = [int](Parse-Double $c[$is].Trim())
            Uy   = $uy
            Vy   = $vy
            Fy   = Parse-Double $c[$iFy].Trim()
        })
    }
    return $rows
}

function Collect-One([string]$Arg) {
    if (-not (Test-Path -LiteralPath $Arg)) { throw "folder not found: $Arg" }
    $out = (Resolve-Path -LiteralPath $Arg).Path
    $name = Split-Path -Leaf $out
    $parent = Split-Path -Parent $out

    $bonds = @(Get-ChildItem -LiteralPath $out -Filter "*-dem-bonds-*.vtk" -File | Sort-Object { Get-Step $_.Name })
    if ($bonds.Count -eq 0) { throw "no dem-bonds vtk in $out" }
    $partMap = @{}
    Get-ChildItem -LiteralPath $out -Filter "*-dem-particles-*.vtk" -File | ForEach-Object { $partMap[(Get-Step $_.Name)] = $_.FullName }
    $bondMap = @{}
    $steps = New-Object System.Collections.Generic.List[int]
    foreach ($b in $bonds) {
        $s = Get-Step $b.Name
        $bondMap[$s] = $b.FullName
        $steps.Add($s)
    }

    $framePath = Join-Path $parent ($name + "_frames.csv")
    $peakPath = Join-Path $parent ($name + "_peak.csv")
    $zpath = Join-Path $parent ($name + "_collect.zip")
    $rows = New-Object System.Collections.Generic.List[string]
    $rows.Add("step,n_particles,vmax_mps,fast_x_mm,fast_y_mm,n_bonds,n_broken,n_center,n_platen,n_edge,n_mid")

    $vmaxAll = -1.0
    $vmaxStep = 0
    $fastX = 0.0
    $fastY = 0.0
    Write-Host "out: $out"
    Write-Host ("vtk frames {0}" -f $bonds.Count)
    $i = 0
    foreach ($step in $steps) {
        $i++
        if (-not $partMap.ContainsKey($step)) { throw "missing dem-particles vtk at step $step" }
        $pf = Read-ParticleFrame $partMap[$step]
        $bf = Read-BondFrame $bondMap[$step]
        if ($pf.Vmax -gt $vmaxAll) {
            $vmaxAll = $pf.Vmax
            $vmaxStep = $step
            $fastX = $pf.X
            $fastY = $pf.Y
        }
        $rows.Add(("{0},{1},{2},{3},{4},{5},{6},{7},{8},{9},{10}" -f `
            $step, $pf.N, `
            $pf.Vmax.ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            ($pf.X * 1000).ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            ($pf.Y * 1000).ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            $bf.Nb, $bf.Broken, $bf.Center, $bf.Platen, $bf.Edge, $bf.Mid))
        if (($i % 10) -eq 0 -or $i -eq $bonds.Count) {
            Write-Host ("  [{0}/{1}] step {2}  vmax {3:G4} m/s  broken {4}" -f $i, $bonds.Count, $step, $pf.Vmax, $bf.Broken)
        }
    }
    [IO.File]::WriteAllLines($framePath, $rows)

    $mon = Get-ChildItem -LiteralPath $out -Filter "zMonitor-Node-plate_top.csv" -File -ErrorAction SilentlyContinue | Select-Object -First 1
    $peakStep = $steps[0]
    $peakFy = ""
    $peakUy = ""
    $peakVy = ""
    $finalFy = ""
    $ratio = ""
    $rebound = ""
    if ($mon) {
        $plate = Read-Plate $mon.FullName
        $ip = 0
        $best = [Math]::Abs($plate[0].Fy)
        for ($k = 1; $k -lt $plate.Count; $k++) {
            $a = [Math]::Abs($plate[$k].Fy)
            if ($a -gt $best) { $best = $a; $ip = $k }
        }
        $peakStep = $plate[$ip].Step
        $peakFy = $plate[$ip].Fy.ToString("G9", [Globalization.CultureInfo]::InvariantCulture)
        $peakUy = $plate[$ip].Uy
        $peakVy = $plate[$ip].Vy
        $finalFy = $plate[$plate.Count - 1].Fy.ToString("G9", [Globalization.CultureInfo]::InvariantCulture)
        if ($best -gt 0) { $ratio = ($plate[$plate.Count - 1].Fy / $plate[$ip].Fy).ToString("G6", [Globalization.CultureInfo]::InvariantCulture) }
        $minAfter = $best
        $maxAfterMin = $best
        for ($k = $ip + 1; $k -lt $plate.Count; $k++) {
            $a = [Math]::Abs($plate[$k].Fy)
            if ($a -lt $minAfter) { $minAfter = $a; $maxAfterMin = $a }
            elseif ($a -gt $maxAfterMin) { $maxAfterMin = $a }
        }
        $rebound = "0"
        if ($best -gt 1 -and $minAfter -lt (0.6 * $best) -and (($maxAfterMin - $minAfter) -gt (0.1 * $best))) { $rebound = "1" }
    }

    $peakLines = @(
        "case,peak_step,peak_Fy_N,peak_Uy_m,peak_Vy,final_Fy_N,final_over_peak,rebound,vmax_mps,vmax_step,fast_x_mm,fast_y_mm",
        ("{0},{1},{2},{3},{4},{5},{6},{7},{8},{9},{10},{11}" -f `
            $name, $peakStep, $peakFy, $peakUy, $peakVy, $finalFy, $ratio, $rebound, `
            $vmaxAll.ToString("G9", [Globalization.CultureInfo]::InvariantCulture), $vmaxStep, `
            ($fastX * 1000).ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            ($fastY * 1000).ToString("G9", [Globalization.CultureInfo]::InvariantCulture))
    )
    [IO.File]::WriteAllLines($peakPath, $peakLines)
    Write-Host ("peak Fy {0} N at step {1}; vmax {2:G4} m/s at step {3} (x={4:G4} mm y={5:G4} mm); rebound {6}" -f `
        $peakFy, $peakStep, $vmaxAll, $vmaxStep, ($fastX * 1000), ($fastY * 1000), $rebound)

    $keep = New-Object System.Collections.Generic.List[int]
    foreach ($s in @($steps[0], $steps[$steps.Count - 1], (Nearest-Step $steps.ToArray() $peakStep), $vmaxStep)) {
        if (-not $keep.Contains($s)) { $keep.Add($s) }
    }

    if (Test-Path -LiteralPath $zpath) { Remove-Item -LiteralPath $zpath -Force }
    $zip = [System.IO.Compression.ZipFile]::Open($zpath, [System.IO.Compression.ZipArchiveMode]::Create)
    try {
        [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $framePath, (Split-Path -Leaf $framePath))
        [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $peakPath, (Split-Path -Leaf $peakPath))
        foreach ($pat in @("zMonitor-Node-*.csv", "zMonitor-contact-force*", "zConsolePrint-*.dat", "z-BD-*.csv", "z-time-step.dat")) {
            Get-ChildItem -LiteralPath $out -Filter $pat -File -ErrorAction SilentlyContinue | ForEach-Object {
                [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $_.FullName, $_.Name)
            }
        }
        foreach ($step in $keep) {
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $bondMap[$step], [IO.Path]::GetFileName($bondMap[$step]))
            [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $partMap[$step], [IO.Path]::GetFileName($partMap[$step]))
        }
    } finally { $zip.Dispose() }

    $mb = [Math]::Round((Get-Item -LiteralPath $zpath).Length / 1MB, 1)
    Write-Host "zip: $zpath  ($mb MB)"
    Write-Host "original out folder was not deleted."
}

Add-Type -AssemblyName System.IO.Compression
Add-Type -AssemblyName System.IO.Compression.FileSystem

if ($args.Count -lt 1) {
    throw "pass the out folder(s), for example: collect_brazil_out.ps1 D:\run\out-brazil_i_yf12 D:\run\out-brazil_i_edge"
}
foreach ($a in $args) { Collect-One $a }
