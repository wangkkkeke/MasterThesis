# Pack brazil_partition results. Does not read or zip every vtk.
# Early window is step <= 40000 (about 2 mm at vy=-0.025 m/s and dt=2e-6 s).
# At most 12 frames from that window, plus the peak-force frame and the final frame.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -File collect_brazil_partition.ps1 D:\run\out-brazil_partition
#
# Writes next to the out folder:
#   <name>_frames.csv
#   <name>_peak.csv
#   <name>_collect.zip
# The out folder is not deleted. Continuum vtk and .sav are left behind.
$ErrorActionPreference = "Stop"
$MaxStep = 40000
$MaxFrames = 12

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
        $nb = [int]($n / 2)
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

function Add-Unique([System.Collections.Generic.List[int]]$List, [int]$Value) {
    if (-not $List.Contains($Value)) { $List.Add($Value) }
}

function Select-Steps([int[]]$Steps, [int]$PeakStep) {
    $picked = New-Object System.Collections.Generic.List[int]
    $pool = New-Object System.Collections.Generic.List[int]
    foreach ($s in $Steps) {
        if ($s -le $MaxStep) { $pool.Add($s) }
    }
    if ($pool.Count -eq 0) { $pool.Add($Steps[0]) }
    $n = [Math]::Min($MaxFrames, $pool.Count)
    if ($n -le 1) {
        Add-Unique $picked $pool[0]
    } else {
        for ($i = 0; $i -lt $n; $i++) {
            $idx = [int][Math]::Round($i * ($pool.Count - 1) / ($n - 1.0))
            Add-Unique $picked $pool[$idx]
        }
    }
    Add-Unique $picked (Nearest-Step $Steps $PeakStep)
    Add-Unique $picked $Steps[$Steps.Count - 1]
    return @($picked | Sort-Object)
}

function Collect-One([string]$Arg) {
    if (-not (Test-Path -LiteralPath $Arg)) { throw "folder not found: $Arg" }
    $out = (Resolve-Path -LiteralPath $Arg).Path
    $name = Split-Path -Leaf $out
    $parent = Split-Path -Parent $out

    $partMap = @{}
    Get-ChildItem -LiteralPath $out -Filter "*-dem-particles-*.vtk" -File | ForEach-Object {
        $partMap[(Get-Step $_.Name)] = $_.FullName
    }
    $bondMap = @{}
    Get-ChildItem -LiteralPath $out -Filter "*-dem-bonds-*.vtk" -File | ForEach-Object {
        $bondMap[(Get-Step $_.Name)] = $_.FullName
    }
    $steps = New-Object System.Collections.Generic.List[int]
    foreach ($s in ($partMap.Keys | Sort-Object)) {
        if ($bondMap.ContainsKey($s)) { $steps.Add([int]$s) }
    }
    if ($steps.Count -eq 0) { throw "no dem-particles/dem-bonds pair in $out" }

    $mon = Get-ChildItem -LiteralPath $out -Filter "zMonitor-Node-*plate*.csv" -File -ErrorAction SilentlyContinue | Select-Object -First 1
    if (-not $mon) {
        $mon = Get-ChildItem -LiteralPath $out -Filter "zMonitor-Node-*.csv" -File -ErrorAction SilentlyContinue | Select-Object -First 1
    }
    $peakStep = $steps[0]
    $peakFy = ""
    $peakUy = ""
    $peakVy = ""
    $finalFy = ""
    $ratio = ""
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
    }

    $keep = Select-Steps $steps.ToArray() $peakStep
    Write-Host "out: $out"
    Write-Host ("vtk pairs {0}; keeping {1}; step cap {2}; peak step {3}" -f $steps.Count, $keep.Count, $MaxStep, $peakStep)

    $framePath = Join-Path $parent ($name + "_frames.csv")
    $peakPath = Join-Path $parent ($name + "_peak.csv")
    $zpath = Join-Path $parent ($name + "_collect.zip")
    $rows = New-Object System.Collections.Generic.List[string]
    $rows.Add("step,n_particles,vmax_mps,fast_x_mm,fast_y_mm,n_bonds,n_broken,n_center,n_platen,n_edge,n_mid")
    foreach ($step in $keep) {
        $pf = Read-ParticleFrame $partMap[$step]
        $bf = Read-BondFrame $bondMap[$step]
        $rows.Add(("{0},{1},{2},{3},{4},{5},{6},{7},{8},{9},{10}" -f `
            $step, $pf.N, `
            $pf.Vmax.ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            ($pf.X * 1000).ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            ($pf.Y * 1000).ToString("G9", [Globalization.CultureInfo]::InvariantCulture), `
            $bf.Nb, $bf.Broken, $bf.Center, $bf.Platen, $bf.Edge, $bf.Mid))
        Write-Host ("  step {0}  vmax {1:G4} m/s  broken {2}" -f $step, $pf.Vmax, $bf.Broken)
    }
    [IO.File]::WriteAllLines($framePath, $rows)

    $peakLines = @(
        "case,peak_step,peak_Fy_N,peak_Uy_m,peak_Vy,final_Fy_N,final_over_peak,vtk_pairs,vtk_kept,step_cap",
        ("{0},{1},{2},{3},{4},{5},{6},{7},{8},{9}" -f `
            $name, $peakStep, $peakFy, $peakUy, $peakVy, $finalFy, $ratio, $steps.Count, $keep.Count, $MaxStep)
    )
    [IO.File]::WriteAllLines($peakPath, $peakLines)

    if (Test-Path -LiteralPath $zpath) { Remove-Item -LiteralPath $zpath -Force }
    $zip = [System.IO.Compression.ZipFile]::Open($zpath, [System.IO.Compression.ZipArchiveMode]::Create)
    try {
        [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $framePath, (Split-Path -Leaf $framePath))
        [void][System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $peakPath, (Split-Path -Leaf $peakPath))
        foreach ($pat in @("zMonitor-Node-*.csv", "zMonitor-contact-force*.csv", "zConsolePrint-*.dat", "z-BD-*.csv", "z-time-step.dat")) {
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
    throw "pass the out folder, for example: collect_brazil_partition.ps1 D:\run\out-brazil_partition"
}
foreach ($a in $args) { Collect-One $a }
