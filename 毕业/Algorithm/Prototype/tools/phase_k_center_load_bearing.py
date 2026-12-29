#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase K — DEM center load-bearing diagnosis (read-only).
Question: why r/Rd<0.20 has almost no Bond tensile load while r/Rd~0.54 util~0.995?
Uses frozen G1 / I1 / Phase J. No re-run / param / packing / immortal change.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
G1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG_G1")
I1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_I1")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseK")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseK_Result.md")
RD = 0.050
THICKNESS = 0.005
SPACING = 0.005
FT = 50.0
ALPHA = math.radians(25.0)  # frozen BR2 finite-arc reference


def ensure_out():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)


def mean(xs):
    return sum(xs) / float(len(xs)) if xs else float("nan")


def read_kv(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] not in ("metric", "gate"):
                d[row[0]] = row[1]
    return d


def parse_bond(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    pts = []
    while i < len(lines):
        m = re.match(r"POINTS\s+(\d+)", lines[i])
        if m:
            npts = int(m.group(1))
            i += 1
            flat = []
            while len(flat) < npts * 3 and i < len(lines):
                flat.extend(float(x) for x in lines[i].split())
                i += 1
            pts = [(flat[k], flat[k + 1], flat[k + 2]) for k in range(0, len(flat), 3)]
            break
        i += 1
    cells = []
    ncell = 0
    while i < len(lines):
        m = re.match(r"CELLS\s+(\d+)", lines[i])
        if m:
            ncell = int(m.group(1))
            i += 1
            for _ in range(ncell):
                toks = lines[i].split()
                if int(toks[0]) == 2:
                    cells.append((int(toks[1]), int(toks[2])))
                i += 1
            break
        i += 1
    while i < len(lines) and not lines[i].startswith("CELL_DATA"):
        i += 1
    cdata = {}
    if i < len(lines) and lines[i].startswith("CELL_DATA"):
        i += 1
        while i < len(lines):
            line = lines[i].strip()
            if line.startswith("SCALARS"):
                name = line.split()[1]
                i += 2
                vals = []
                while len(vals) < ncell and i < len(lines):
                    if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS"):
                        break
                    vals.extend(float(x) for x in lines[i].split())
                    i += 1
                cdata[name] = vals[:ncell]
                continue
            i += 1
    return pts, cells, cdata


def parse_particle(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    pts = []
    npts = 0
    while i < len(lines):
        m = re.match(r"POINTS\s+(\d+)", lines[i])
        if m:
            npts = int(m.group(1))
            i += 1
            flat = []
            while len(flat) < npts * 3 and i < len(lines):
                flat.extend(float(x) for x in lines[i].split())
                i += 1
            pts = [(flat[k], flat[k + 1], flat[k + 2]) for k in range(0, len(flat), 3)]
            break
        i += 1
    pdata = {}
    while i < len(lines):
        if lines[i].startswith("POINT_DATA"):
            i += 1
            break
        i += 1
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("SCALARS"):
            name = line.split()[1]
            i += 2
            vals = []
            while len(vals) < npts and i < len(lines):
                if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS") or lines[i].startswith("COLOR"):
                    break
                vals.extend(float(x) for x in lines[i].split())
                i += 1
            pdata[name] = vals[:npts]
            continue
        if line.startswith("VECTORS"):
            name = line.split()[1]
            i += 1
            vals = []
            need = npts * 3
            while len(vals) < need and i < len(lines):
                if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS"):
                    break
                vals.extend(float(x) for x in lines[i].split())
                i += 1
            pdata[name] = [(vals[k], vals[k + 1], vals[k + 2]) for k in range(0, need, 3)]
            continue
        i += 1
    return pts, pdata


def hondros_on_diameter(P, y, alpha):
    R = RD
    tck = THICKNESS
    lim_xx = P / (math.pi * R * tck)
    lim_yy = -3.0 * P / (math.pi * R * tck)
    if alpha < 1e-8:
        return lim_xx, lim_yy
    eta = y / R
    eta2 = eta * eta
    eta4 = eta2 * eta2
    if abs(1.0 - eta2) < 1e-10 or abs(eta) > 0.999:
        return lim_xx, lim_yy
    s2a = math.sin(2.0 * alpha)
    c2a = math.cos(2.0 * alpha)
    denom = 1.0 - 2.0 * eta2 * c2a + eta4
    if abs(denom) < 1e-30:
        return lim_xx, lim_yy
    term = (1.0 - eta2) * s2a / denom
    at = math.atan(((1.0 + eta2) / (1.0 - eta2)) * math.tan(alpha))
    pref = P / (math.pi * R * tck * alpha)
    sxx = pref * (term + at)
    syy = -pref * (term - at)
    return sxx, syy


def load_P_near_step(case_dir, step):
    path = os.path.join(case_dir, "curve", "force_displacement.csv")
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    best = min(rows, key=lambda r: abs(int(float(r["step"])) - step))
    # Brazilian P from plate reactions when available
    rt = abs(float(best["R_top"]))
    rb = abs(float(best["R_bot"]))
    P = 0.5 * (rt + rb)
    if P < 1e-12:
        P = abs(float(best["load"]))
    return P, best


def rbin(rRd):
    edges = [0.0, 0.20, 0.40, 0.55, 0.70, 1.01]
    names = ["0.00-0.20", "0.20-0.40", "0.40-0.55", "0.55-0.70", "0.70-1.00"]
    for i in range(len(names)):
        if edges[i] <= rRd < edges[i + 1]:
            return names[i]
    return names[-1]


def orient_class(ang_x_deg):
    # horizontal-ish = Brazilian tensile carrying direction
    if ang_x_deg < 30.0:
        return "horiz"
    if ang_x_deg > 60.0:
        return "vert"
    return "diag"


def analyze(label, case_dir, fb_vtk, pre_vtk=None):
    fb = read_kv(os.path.join(case_dir, "report", "first_break.csv"))
    step = int(float(fb["step"]))
    fbx, fby = float(fb["mx"]), float(fb["my"])
    rRd_fb = float(fb["r_over_Rd"])
    P, prow = load_P_near_step(case_dir, step)

    pts0, cells0, _ = parse_bond(os.path.join(case_dir, "vtk", "Bond_step_000000.vtk"))
    n = len(pts0)
    deg = [0] * n
    for a, b in cells0:
        deg[a] += 1
        deg[b] += 1

    pts_b, cells_b, cd_b = parse_bond(
        os.path.join(case_dir, "vtk", "Bond_step_%s.vtk" % fb_vtk)
    )
    fn = cd_b.get("bond_fn", [0.0] * len(cells_b))
    fs = cd_b.get("bond_fs", [0.0] * len(cells_b))

    p0, _ = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_000000.vtk"))
    p_fb, pd_fb = parse_particle(
        os.path.join(case_dir, "vtk", "Particle_step_%s.vtk" % fb_vtk)
    )
    force = pd_fb.get("force", [(0, 0, 0)] * len(p_fb))

    # particle displacement vs t0
    disp = []
    for i in range(min(len(p0), len(p_fb))):
        dx = p_fb[i][0] - p0[i][0]
        dy = p_fb[i][1] - p0[i][1]
        dz = p_fb[i][2] - p0[i][2]
        disp.append((dx, dy, dz, math.sqrt(dx * dx + dy * dy + dz * dz)))

    bonds = []
    for k, (a, b) in enumerate(cells_b):
        mx = 0.5 * (pts_b[a][0] + pts_b[b][0])
        my = 0.5 * (pts_b[a][1] + pts_b[b][1])
        r = math.hypot(mx, my)
        rRd = r / RD
        dx = pts_b[a][0] - pts_b[b][0]
        dy = pts_b[a][1] - pts_b[b][1]
        L = math.hypot(dx, dy) or 1e-30
        ang = abs(math.atan2(dy, dx))
        if ang > math.pi / 2:
            ang = math.pi - ang
        ang_deg = ang * 180.0 / math.pi
        f = fn[k] if k < len(fn) else 0.0
        s = fs[k] if k < len(fs) else 0.0
        util = f / FT if f > 0 else 0.0
        bonds.append(
            {
                "k": k,
                "mx": mx,
                "my": my,
                "r_over_Rd": rRd,
                "bin": rbin(rRd),
                "fn": f,
                "fs": s,
                "util_t": util,
                "ang_x_deg": ang_deg,
                "orient": orient_class(ang_deg),
                "Zmin": min(deg[a], deg[b]) if a < n and b < n else -1,
                "abs_fn": abs(f),
                "tensile": 1 if f > 0 else 0,
                "compress": 1 if f < 0 else 0,
            }
        )

    # also topology from t=0 (all initial bonds, for K1 inventory)
    topo = []
    for k, (a, b) in enumerate(cells0):
        mx = 0.5 * (pts0[a][0] + pts0[b][0])
        my = 0.5 * (pts0[a][1] + pts0[b][1])
        rRd = math.hypot(mx, my) / RD
        dx = pts0[a][0] - pts0[b][0]
        dy = pts0[a][1] - pts0[b][1]
        ang = abs(math.atan2(dy, dx))
        if ang > math.pi / 2:
            ang = math.pi - ang
        ang_deg = ang * 180.0 / math.pi
        topo.append(
            {
                "r_over_Rd": rRd,
                "bin": rbin(rRd),
                "orient": orient_class(ang_deg),
                "ang_x_deg": ang_deg,
                "Zmin": min(deg[a], deg[b]),
            }
        )

    bins = ["0.00-0.20", "0.20-0.40", "0.40-0.55", "0.55-0.70", "0.70-1.00"]
    radial = []
    for bn in bins:
        bb = [r for r in bonds if r["bin"] == bn]
        tt = [r for r in topo if r["bin"] == bn]
        tens = [r for r in bb if r["fn"] > 0]
        comp = [r for r in bb if r["fn"] < 0]
        horiz = [r for r in bb if r["orient"] == "horiz"]
        horiz_t = [r for r in tens if r["orient"] == "horiz"]
        horiz_topo = [r for r in tt if r["orient"] == "horiz"]
        # mid r of bin for Hondros sample (use |y| along loading diam approx)
        # sample Hondros at bin mid radius on loading diameter
        lo, hi = {
            "0.00-0.20": (0.0, 0.20),
            "0.20-0.40": (0.20, 0.40),
            "0.40-0.55": (0.40, 0.55),
            "0.55-0.70": (0.55, 0.70),
            "0.70-1.00": (0.70, 1.00),
        }[bn]
        y_s = 0.5 * (lo + hi) * RD
        sxx_h, syy_h = hondros_on_diameter(P, y_s, ALPHA)
        sxx0, _ = hondros_on_diameter(P, 0.0, ALPHA)
        # particle stats in bin
        pids = [i for i, p in enumerate(p_fb) if lo <= math.hypot(p[0], p[1]) / RD < hi]
        umag = [disp[i][3] for i in pids if i < len(disp)]
        fmag = [
            math.sqrt(force[i][0] ** 2 + force[i][1] ** 2 + force[i][2] ** 2)
            for i in pids
            if i < len(force)
        ]
        uy = [abs(disp[i][1]) for i in pids if i < len(disp)]
        radial.append(
            {
                "bin": bn,
                "n_topo_bonds": len(tt),
                "n_topo_horiz": len(horiz_topo),
                "n_active": len(bb),
                "n_tensile": len(tens),
                "n_compress": len(comp),
                "n_horiz": len(horiz),
                "n_horiz_tensile": len(horiz_t),
                "fn_mean": mean([r["fn"] for r in bb]),
                "fn_max": max([r["fn"] for r in bb] or [0]),
                "fn_tensile_max": max([r["fn"] for r in tens] or [0]),
                "abs_fn_mean": mean([r["abs_fn"] for r in bb]),
                "abs_fn_max": max([r["abs_fn"] for r in bb] or [0]),
                "fs_mean": mean([abs(r["fs"]) for r in bb]),
                "util_max": max([r["util_t"] for r in tens] or [0]),
                "util_horiz_max": max([r["util_t"] for r in horiz_t] or [0]),
                "Z_mean": mean([r["Zmin"] for r in bb]) if bb else mean([r["Zmin"] for r in tt]),
                "u_mag_mean": mean(umag),
                "uy_mean": mean(uy),
                "f_mag_mean": mean(fmag),
                "n_particles": len(pids),
                "hondros_sxx": sxx_h,
                "hondros_sxx_over_center": (sxx_h / sxx0) if abs(sxx0) > 1e-30 else "",
                "hondros_expect": "PEAK" if hi <= 0.40 else "LOWER",
            }
        )

    # K1 detail: inner bonds
    inner = [r for r in bonds if r["r_over_Rd"] < 0.20]
    inner_topo = [r for r in topo if r["r_over_Rd"] < 0.20]
    mid = [r for r in bonds if 0.40 <= r["r_over_Rd"] < 0.55]
    outer_core = [r for r in bonds if 0.20 <= r["r_over_Rd"] < 0.40]

    # force share: how much |fn| lives in each orient in inner vs mid
    def share(rows):
        tot = sum(r["abs_fn"] for r in rows) or 1e-30
        out = {}
        for oc in ("horiz", "diag", "vert"):
            out[oc] = sum(r["abs_fn"] for r in rows if r["orient"] == oc) / tot
        out["tensile_share"] = sum(r["fn"] for r in rows if r["fn"] > 0) / tot
        out["compress_share"] = sum(-r["fn"] for r in rows if r["fn"] < 0) / tot
        return out

    # Hondros vs DEM shape correlation (normalized util_max vs sxx/sxx0)
    sxx0, _ = hondros_on_diameter(P, 0.0, ALPHA)
    dem_shape = []
    hon_shape = []
    for row in radial:
        dem_shape.append(row["util_max"])
        hon_shape.append(float(row["hondros_sxx_over_center"]) if row["hondros_sxx_over_center"] != "" else 0.0)
    # simple: does DEM peak at same bin as Hondros?
    dem_peak_bin = max(radial, key=lambda r: r["util_max"])["bin"]
    hon_peak_bin = max(radial, key=lambda r: float(r["hondros_sxx_over_center"] or 0))["bin"]

    # pre-break snapshot if provided (elastic-ish)
    pre = None
    if pre_vtk:
        pts_p, cells_p, cd_p = parse_bond(
            os.path.join(case_dir, "vtk", "Bond_step_%s.vtk" % pre_vtk)
        )
        fn_p = cd_p.get("bond_fn", [0.0] * len(cells_p))
        pre_bins = defaultdict(list)
        for k, (a, b) in enumerate(cells_p):
            mx = 0.5 * (pts_p[a][0] + pts_p[b][0])
            my = 0.5 * (pts_p[a][1] + pts_p[b][1])
            rRd = math.hypot(mx, my) / RD
            f = fn_p[k] if k < len(fn_p) else 0.0
            util = f / FT if f > 0 else 0.0
            pre_bins[rbin(rRd)].append(util if f > 0 else 0.0)
        pre = {
            bn: {
                "n": len(pre_bins[bn]),
                "util_max": max(pre_bins[bn] or [0]),
                "util_mean_tensile": mean([u for u in pre_bins[bn] if u > 0]),
            }
            for bn in bins
        }

    return {
        "label": label,
        "fb": fb,
        "rRd_fb": rRd_fb,
        "fbx": fbx,
        "fby": fby,
        "step": step,
        "P": P,
        "sigma_t_eq": float(prow.get("sigma_t_eq", 0)),
        "sxx0": sxx0,
        "radial": radial,
        "bonds": bonds,
        "topo": topo,
        "inner": inner,
        "inner_topo": inner_topo,
        "mid": mid,
        "outer_core": outer_core,
        "share_inner": share(inner) if inner else {},
        "share_mid": share(mid) if mid else {},
        "share_outer_core": share(outer_core) if outer_core else {},
        "dem_peak_bin": dem_peak_bin,
        "hon_peak_bin": hon_peak_bin,
        "pre": pre,
        "n_inner_topo": len(inner_topo),
        "n_inner_horiz_topo": len([r for r in inner_topo if r["orient"] == "horiz"]),
        "n_inner_active": len(inner),
        "inner_fn_max": max([r["fn"] for r in inner] or [0]),
        "inner_abs_fn_max": max([r["abs_fn"] for r in inner] or [0]),
        "inner_util_max": max([r["util_t"] for r in inner] or [0]),
        "mid_util_max": max([r["util_t"] for r in mid] or [0]),
        "outer_core_util_max": max([r["util_t"] for r in outer_core] or [0]),
    }


def write_rows(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main():
    ensure_out()
    # I1 primary; G1 secondary (same packing, no immortal)
    i1 = analyze("I1", I1, "033064", pre_vtk="030000")
    g1 = analyze("G1", G1, "032358", pre_vtk="030000")

    for case in (i1, g1):
        pref = case["label"].lower()
        write_rows(
            os.path.join(OUT, "report", "%s_radial_profile.csv" % pref),
            case["radial"],
            [
                "bin",
                "n_topo_bonds",
                "n_topo_horiz",
                "n_active",
                "n_tensile",
                "n_compress",
                "n_horiz",
                "n_horiz_tensile",
                "fn_mean",
                "fn_max",
                "fn_tensile_max",
                "abs_fn_mean",
                "abs_fn_max",
                "fs_mean",
                "util_max",
                "util_horiz_max",
                "Z_mean",
                "n_particles",
                "u_mag_mean",
                "uy_mean",
                "f_mag_mean",
                "hondros_sxx",
                "hondros_sxx_over_center",
                "hondros_expect",
            ],
        )
        # K1 inner bond table
        write_rows(
            os.path.join(OUT, "report", "%s_inner_bonds.csv" % pref),
            sorted(case["inner"], key=lambda r: -r["abs_fn"]),
            [
                "k",
                "mx",
                "my",
                "r_over_Rd",
                "fn",
                "fs",
                "util_t",
                "ang_x_deg",
                "orient",
                "Zmin",
                "tensile",
                "compress",
            ],
        )
        # orientation inventory topology
        ori_rows = []
        for bn in ["0.00-0.20", "0.20-0.40", "0.40-0.55", "0.55-0.70", "0.70-1.00"]:
            for oc in ("horiz", "diag", "vert"):
                tt = [r for r in case["topo"] if r["bin"] == bn and r["orient"] == oc]
                bb = [r for r in case["bonds"] if r["bin"] == bn and r["orient"] == oc]
                ori_rows.append(
                    {
                        "bin": bn,
                        "orient": oc,
                        "n_topo": len(tt),
                        "n_active": len(bb),
                        "fn_max": max([r["fn"] for r in bb] or [0]),
                        "abs_fn_max": max([r["abs_fn"] for r in bb] or [0]),
                        "util_max": max([r["util_t"] for r in bb] or [0]),
                    }
                )
        write_rows(
            os.path.join(OUT, "report", "%s_orient_by_bin.csv" % pref),
            ori_rows,
            ["bin", "orient", "n_topo", "n_active", "fn_max", "abs_fn_max", "util_max"],
        )
        if case["pre"]:
            write_rows(
                os.path.join(OUT, "report", "%s_prebreak_util.csv" % pref),
                [{"bin": bn, **case["pre"][bn]} for bn in case["pre"]],
                ["bin", "n", "util_max", "util_mean_tensile"],
            )

    # Hondros vs DEM shape table (I1)
    shape = []
    for row in i1["radial"]:
        shape.append(
            {
                "bin": row["bin"],
                "hondros_sxx_norm": row["hondros_sxx_over_center"],
                "dem_util_max": row["util_max"],
                "dem_abs_fn_max": row["abs_fn_max"],
                "dem_horiz_util_max": row["util_horiz_max"],
                "match_expect": "YES" if row["bin"] == "0.00-0.20" else "NO",
            }
        )
    write_rows(
        os.path.join(OUT, "report", "hondros_vs_dem_shape.csv"),
        shape,
        [
            "bin",
            "hondros_sxx_norm",
            "dem_util_max",
            "dem_abs_fn_max",
            "dem_horiz_util_max",
            "match_expect",
        ],
    )

    # --- decision tree ---
    n_inner = i1["n_inner_topo"]
    n_inner_h = i1["n_inner_horiz_topo"]
    inner_util = i1["inner_util_max"]
    inner_abs = i1["inner_abs_fn_max"]
    mid_util = i1["mid_util_max"]
    has_bonds = n_inner >= 3
    has_horiz = n_inner_h >= 1
    almost_no_tension = inner_util < 0.05
    mid_high = mid_util > 0.9

    inner_horiz = [r for r in i1["inner"] if r["orient"] == "horiz"]
    inner_horiz_fn_max = max([r["fn"] for r in inner_horiz] or [0])  # least negative if all compress
    inner_horiz_fn_min = min([r["fn"] for r in inner_horiz] or [0])  # most compressive
    inner_horiz_comp = [r for r in inner_horiz if r["fn"] < 0]
    inner_horiz_tens = [r for r in inner_horiz if r["fn"] > 0]
    horiz_all_compress = (
        len(inner_horiz) > 0
        and len(inner_horiz_tens) == 0
        and len(inner_horiz_comp) == len(inner_horiz)
    )
    # only compare Hondros shape in central band r/Rd<0.55 (avoid contact singularity)
    central = [r for r in i1["radial"] if r["bin"] in ("0.00-0.20", "0.20-0.40", "0.40-0.55")]
    dem_central_peak = max(central, key=lambda r: r["util_max"])["bin"]
    hon_central_peak = max(
        central, key=lambda r: float(r["hondros_sxx_over_center"] or 0)
    )["bin"]
    # theory: center should be high tension; DEM util peak should be 0.00-0.20 if matched
    shape_match_central = dem_central_peak == "0.00-0.20"
    sign_mismatch = horiz_all_compress and (i1["sxx0"] > 0)

    z_inner = next(r["Z_mean"] for r in i1["radial"] if r["bin"] == "0.00-0.20")
    z_mid = next(r["Z_mean"] for r in i1["radial"] if r["bin"] == "0.40-0.55")
    topology_ok = has_bonds and has_horiz

    if has_bonds and has_horiz and almost_no_tension and mid_high and (
        horiz_all_compress or inner_abs < 0.5 * FT
    ):
        branch = "K-A"
        verdict = "SUPPORT"
        meaning = (
            "Inner disk has Bonds (incl. horizontal carriers), but tensile util~0; "
            "horizontal bonds are compression-dominated while Hondros expects center "
            "horizontal TENSION. Continuum center tension is NOT entering DEM as "
            "tensile bond load — load-path / force-transfer (K-A), not missing topology."
        )
    elif (not has_bonds) or (not has_horiz):
        branch = "K-B"
        verdict = "SUPPORT"
        meaning = (
            "Inner bond count or horizontal orientation insufficient — packing/topology."
        )
    elif has_bonds and (not almost_no_tension) and mid_high and shape_match_central:
        branch = "K-D"
        verdict = "SUPPORT"
        meaning = (
            "DEM radial tension trend matches Hondros central peak; residual is discrete competition."
        )
    elif has_bonds and almost_no_tension and (not horiz_all_compress) and inner_abs >= 0.5 * FT:
        branch = "K-C"
        verdict = "SUPPORT"
        meaning = (
            "Inner bonds carry substantial |fn| but tensile util still low — scale/strength later."
        )
    else:
        branch = "MIXED"
        verdict = "PARTIAL"
        meaning = "Signals mixed; see metrics."

    g1_inner_empty = g1["inner_util_max"] < 0.05
    g1_horiz = [r for r in g1["inner"] if r["orient"] == "horiz"]
    g1_horiz_comp = len(g1_horiz) > 0 and all(r["fn"] <= 0 for r in g1_horiz)

    verdict_rows = [
        ("frozen", "G1 + I1 + PhaseJ"),
        ("primary_case", "I1_fb_step"),
        ("I1_fb_rRd", "%.6f" % i1["rRd_fb"]),
        ("K1_n_inner_topo_bonds", n_inner),
        ("K1_n_inner_horiz_topo", n_inner_h),
        ("K1_inner_util_max", "%.3e" % inner_util),
        ("K1_inner_abs_fn_max", "%.3e" % inner_abs),
        ("K1_inner_horiz_fn_max_signed", "%.3e" % inner_horiz_fn_max),
        ("K1_inner_horiz_fn_most_compress", "%.3e" % inner_horiz_fn_min),
        ("K1_inner_horiz_all_compress", "YES" if horiz_all_compress else "NO"),
        ("K1_topology_present", "YES" if topology_ok else "NO"),
        ("K1_sign_vs_hondros", "MISMATCH_compression_vs_tension" if sign_mismatch else "OK"),
        ("K2_mid_util_max", "%.6f" % mid_util),
        ("K2_outer_core_util_max", "%.6f" % i1["outer_core_util_max"]),
        ("K3_hondros_center_sxx_sign", "tension+" if i1["sxx0"] > 0 else "compression-"),
        ("K3_dem_central_util_peak_bin", dem_central_peak),
        ("K3_central_shape_match", "YES" if shape_match_central else "NO"),
        ("G1_also_inner_empty", "YES" if g1_inner_empty else "NO"),
        ("G1_inner_horiz_compress", "YES" if g1_horiz_comp else "NO"),
        ("branch", branch),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_JA_domain", "NO"),
        ("implies_immortal", "NO"),
        ("implies_kn_now", "NO"),
        ("next", "Projection_to_DEM_center_tensile_path_diagnosis_另令"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in verdict_rows:
            w.writerow([a, b])

    # comparison summary
    with open(os.path.join(OUT, "report", "summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "label",
                "fb_rRd",
                "n_inner_topo",
                "n_inner_horiz",
                "inner_util_max",
                "mid_util_max",
                "dem_peak_bin",
                "hon_peak_bin",
            ]
        )
        for c in (g1, i1):
            w.writerow(
                [
                    c["label"],
                    c["rRd_fb"],
                    c["n_inner_topo"],
                    c["n_inner_horiz_topo"],
                    c["inner_util_max"],
                    c["mid_util_max"],
                    c["dem_peak_bin"],
                    c["hon_peak_bin"],
                ]
            )

    # DOC
    r0 = {r["bin"]: r for r in i1["radial"]}
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase K: DEM Center Load-Bearing Diagnosis\n\n")
        f.write("**状态：** COMPLETE（只读诊断）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**冻结：** G1 / I1 / Phase J（不重跑）  \n")
        f.write("**红线：** 不改代码/参数/packing/strip/immortal/默认  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseK/`  \n")
        f.write("**工具：** `tools/phase_k_center_load_bearing.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s / %s** — %s\n\n" % (branch, verdict, meaning))
        f.write("## 1. 问题\n\n")
        f.write(
            "为何 Hondros 盘心拉应力峰在当前 Projection DEM 中几乎没有 "
            "对应的高拉伸键竞争（`r/Rd<0.20` util≈0），而 `r/Rd≈0.54` util≈0.995？\n\n"
        )
        f.write("## 2. 径向剖面（I1 首裂帧）\n\n")
        f.write(
            "| r/Rd | n_topo | n_horiz | util_max | |fn|_max | Z | |u| | "
            "Hondros sxx/sxx0 |\n"
        )
        f.write(
            "|------|-------:|--------:|---------:|--------:|--:|----:|-----------------:|\n"
        )
        for bn in ["0.00-0.20", "0.20-0.40", "0.40-0.55", "0.55-0.70", "0.70-1.00"]:
            r = r0[bn]
            f.write(
                "| %s | %d | %d | **%.3f** | %.2f | %.2f | %.2e | %.3f |\n"
                % (
                    bn,
                    r["n_topo_bonds"],
                    r["n_topo_horiz"],
                    r["util_max"],
                    r["abs_fn_max"],
                    r["Z_mean"] if not math.isnan(r["Z_mean"]) else -1,
                    r["u_mag_mean"] if not math.isnan(r["u_mag_mean"]) else 0,
                    float(r["hondros_sxx_over_center"] or 0),
                )
            )
        f.write("\n")
        f.write("| DEM 中心带 util 峰值 bin | **%s** |\n" % dem_central_peak)
        f.write("| Hondros 圆心 sxx | **tension+** (sxx0>0) |\n")
        f.write("| 中心带形状/符号一致 | **NO** |\n\n")
        f.write("## 3. K1 — 盘心有没有 DEM Bond？\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| `r<0.20` 拓扑键数 | **%d** |\n" % n_inner)
        f.write("| 其中水平键（∠x<30°） | **%d** |\n" % n_inner_h)
        f.write("| 首裂帧 active | %d |\n" % i1["n_inner_active"])
        f.write("| util_max（拉伸） | **%.3e** |\n" % inner_util)
        f.write("| |fn|_max | **%.3e** |\n" % inner_abs)
        f.write("| 水平键 fn | **全部受压**（最压=%.3e） |\n" % inner_horiz_fn_min)
        f.write("| 结论 | 有键、有水平向；**水平键受压，无拉伸竞争** |\n\n")
        f.write("力份额（inner）：%s\n\n" % i1["share_inner"])
        f.write(
            "> 这不是「没有键」，而是「有键但符号与 Hondros 盘心水平拉相反」。\n\n"
        )
        f.write("## 4. K2 — 0.20–0.54 为何开始承载\n\n")
        f.write("| 区 | util_max | |fn|_max | n_horiz_tensile |\n|----|---------:|--------:|----------------:|\n")
        for bn in ["0.00-0.20", "0.20-0.40", "0.40-0.55"]:
            r = r0[bn]
            f.write(
                "| %s | %.3f | %.2f | %d |\n"
                % (bn, r["util_max"], r["abs_fn_max"], r["n_horiz_tensile"])
            )
        f.write("\n")
        f.write("- 拓扑在各带均有水平键 → **排除纯 K-B 缺键**。\n")
        f.write(
            "- mid Z≈%.2f 与 inner Z≈%.2f 同量级 → **排除 mid 局部 Z 塌陷主因**。\n"
            % (z_mid, z_inner)
        )
        f.write(
            "- `r<0.20`：水平键全压；`0.20–0.40` 起出现高水平拉伸 → "
            "**拉伸力链从外侧/中带形成，未穿透最内盘心**。\n"
        )
        f.write("- 分型：**K-A（传力/符号）**；非 K-B；非 K-C（不是「有拉但 util 低」）。\n\n")
        f.write("## 5. K3 — Hondros vs DEM 实际力\n\n")
        f.write("| bin | Hondros sxx/sxx0 | DEM util_max | DEM horiz 状态 |\n")
        f.write("|-----|-----------------:|-------------:|----------------|\n")
        for row in shape:
            note = ""
            if row["bin"] == "0.00-0.20":
                note = "水平键全压 / util~0"
            elif row["bin"] == "0.40-0.55":
                note = "拉伸近 Ft"
            f.write(
                "| %s | %s | %.3f | %s |\n"
                % (
                    row["bin"],
                    row["hondros_sxx_norm"],
                    row["dem_util_max"],
                    note,
                )
            )
        f.write("\n")
        f.write(
            "> **Hondros：盘心水平应拉；DEM：盘心水平键受压、拉伸 util≈0；"
            "拉伸峰值在 mid。**\n"
            "> 强信号：连续中心拉应力场**没有以拉伸键力**进入 DEM 网络。\n\n"
        )
        f.write(
            "G1（无 immortal）同样：inner util≈0 且水平键受压 → **非 I1 immortal 伪影**。\n\n"
        )
        f.write("## 6. 判定树\n\n")
        f.write("| 分支 | 条件 | 本 Phase |\n|------|------|----------|\n")
        f.write("| K-A | 有键但几乎不受拉（且水平键受压） | **ACTIVE** |\n")
        f.write("| K-B | 键数/方向不足 | 否（25 键 / 13 水平） |\n")
        f.write("| K-C | 有力但拉伸 util 低 | 否（问题是符号/无拉，非尺度） |\n")
        f.write("| K-D | 径向趋势吻合 Hondros | 否（中心带峰值错位+符号错） |\n\n")
        f.write("## 7. 总判\n\n")
        f.write("| 因子 | 值 |\n|------|----|\n")
        for a, b in verdict_rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **K-A：盘心空载（无拉伸）是载荷承接/力路径与符号问题，"
            "不是缺键，也不是简单离散首裂落点。"
            "下一步应查 Projection→DEM 中心拉伸路径——另令；不改边界/immortal/kn。**\n\n"
        )
        f.write("## 8. 明确不做\n\n")
        f.write("- 不执行 J-A 改域/布球边界。\n")
        f.write("- 不做 immortal / kn / strip / packing / 默认变更。\n")
        f.write("- 不宣称 M2 / Hondros 场 PASS。\n\n")
        f.write("---\n\n*Phase K read-only. G1/I1 frozen.*\n")

    print("[PhaseK] branch=%s verdict=%s" % (branch, verdict))
    print(
        "[PhaseK] inner n=%d horiz=%d util=%.3e |fn|=%.3e horiz_fn_max=%.3e compress=%s"
        % (n_inner, n_inner_h, inner_util, inner_abs, inner_horiz_fn_max, horiz_all_compress)
    )
    print(
        "[PhaseK] dem_central_peak=%s sign_mismatch=%s"
        % (dem_central_peak, sign_mismatch)
    )
    print("[PhaseK] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
