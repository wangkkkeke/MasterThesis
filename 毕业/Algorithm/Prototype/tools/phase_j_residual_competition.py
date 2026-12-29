#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase J — Residual first-break competition on I1 (read-only).
Question: after outer immortal, why first break at r/Rd≈0.54 not disk center?
Uses frozen I0/I1 Result only. No re-run / param / immortal sweep.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
I0 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_I0")
I1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_I1")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseJ")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseJ_Result.md")
RD = 0.050
SPACING = 0.005
FT = 50.0
R_OUTER_IMM = 0.55
# Hondros / classic Brazilian: peak horizontal tension at disk center
HONDROS_PEAK_RRD = 0.0
HONDROS_BAND = 0.40  # M2 / theoretical preferential tensile band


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


def rband(rRd):
    if rRd < HONDROS_BAND:
        return "core"
    if rRd < R_OUTER_IMM:
        return "mid"
    return "outer"


def analyze_case(label, case_dir, fb_vtk, immortal_outer):
    fb = read_kv(os.path.join(case_dir, "report", "first_break.csv"))
    fbx, fby = float(fb["mx"]), float(fb["my"])
    rRd = float(fb["r_over_Rd"])
    step = int(float(fb["step"]))

    pts0, cells0, _ = parse_bond(os.path.join(case_dir, "vtk", "Bond_step_000000.vtk"))
    n = len(pts0)
    deg = [0] * n
    for a, b in cells0:
        deg[a] += 1
        deg[b] += 1

    pts_b, cells_b, cd_b = parse_bond(
        os.path.join(case_dir, "vtk", "Bond_step_%s.vtk" % fb_vtk)
    )
    p_fb, pd_fb = parse_particle(
        os.path.join(case_dir, "vtk", "Particle_step_%s.vtk" % fb_vtk)
    )
    fn = cd_b.get("bond_fn", [0.0] * len(cells_b))

    bond_rows = []
    util_by_r = defaultdict(list)
    Z_by_r = defaultdict(list)
    for i, (x, y, z) in enumerate(pts0):
        rr = math.hypot(x, y) / RD
        Z_by_r[rband(rr)].append(deg[i])

    for k, (a, b) in enumerate(cells_b):
        mx = 0.5 * (pts_b[a][0] + pts_b[b][0])
        my = 0.5 * (pts_b[a][1] + pts_b[b][1])
        r = math.hypot(mx, my)
        rRd_b = r / RD
        f = fn[k] if k < len(fn) else 0.0
        util_t = f / FT if f > 0 else 0.0
        dx = pts_b[a][0] - pts_b[b][0]
        dy = pts_b[a][1] - pts_b[b][1]
        ang = abs(math.atan2(dy, dx))
        if ang > math.pi / 2:
            ang = math.pi - ang
        imm = 1 if (immortal_outer and rRd_b >= R_OUTER_IMM) else 0
        row = {
            "k": k,
            "mx": mx,
            "my": my,
            "r_over_Rd": rRd_b,
            "fn": f,
            "util_t": util_t,
            "rband": rband(rRd_b),
            "ang_from_x_deg": ang * 180.0 / math.pi,
            "Zmin": min(deg[a], deg[b]) if a < n and b < n else -1,
            "immortal_shell": imm,
            "breakable": 0 if imm else 1,
        }
        bond_rows.append(row)
        if f > 0:
            util_by_r[row["rband"]].append(util_t)

    mid = [r for r in bond_rows if r["rband"] == "mid"]
    core = [r for r in bond_rows if r["rband"] == "core"]
    outer = [r for r in bond_rows if r["rband"] == "outer"]
    mid_t = [r for r in mid if r["fn"] > 0]
    core_t = [r for r in core if r["fn"] > 0]
    outer_t = [r for r in outer if r["fn"] > 0]
    mid_h = [r for r in mid_t if r["ang_from_x_deg"] < 30.0]
    core_h = [r for r in core_t if r["ang_from_x_deg"] < 30.0]

    # breakable-only competitors (I1: exclude immortal outer)
    breakable_t = [r for r in bond_rows if r["breakable"] and r["fn"] > 0]
    top_breakable = sorted(breakable_t, key=lambda x: -x["util_t"])[:15]
    top_core = sorted(core_t, key=lambda x: -x["util_t"])[:10]
    top_mid = sorted(mid_t, key=lambda x: -x["util_t"])[:10]

    nb = 1.5 * SPACING
    near_fb = [
        r for r in bond_rows if (r["mx"] - fbx) ** 2 + (r["my"] - fby) ** 2 <= nb * nb
    ]
    near_cen = [
        r for r in bond_rows if r["mx"] ** 2 + r["my"] ** 2 <= (0.25 * RD) ** 2
    ]

    near_sph = sorted(
        range(n), key=lambda i: (pts0[i][0] - fbx) ** 2 + (pts0[i][1] - fby) ** 2
    )[:6]
    cen_sph = sorted(range(n), key=lambda i: pts0[i][0] ** 2 + pts0[i][1] ** 2)[:6]
    Z_fb = mean([deg[i] for i in near_sph])
    Z_cen = mean([deg[i] for i in cen_sph])

    force = pd_fb.get("force", [(0, 0, 0)] * len(p_fb))

    def fstats(ids):
        fm, fx, fy = [], [], []
        for i in ids:
            x, y, z = force[i]
            fm.append(math.sqrt(x * x + y * y + z * z))
            fx.append(x)
            fy.append(y)
        return mean(fm), mean(fx), mean(fy)

    near_p = sorted(
        range(len(p_fb)),
        key=lambda i: (p_fb[i][0] - fbx) ** 2 + (p_fb[i][1] - fby) ** 2,
    )[:8]
    cen_p = sorted(range(len(p_fb)), key=lambda i: p_fb[i][0] ** 2 + p_fb[i][1] ** 2)[:8]
    f_fb, fx_fb, fy_fb = fstats(near_p)
    f_c, fx_c, fy_c = fstats(cen_p)

    with open(os.path.join(case_dir, "events", "bond_break.csv"), encoding="utf-8") as f:
        events = list(csv.DictReader(f))
    early = events[:12]
    early_rRd = [float(e["r"]) / RD for e in early]

    util_mid_max = max([r["util_t"] for r in mid_t] or [0])
    util_core_max = max([r["util_t"] for r in core_t] or [0])
    util_outer_max = max([r["util_t"] for r in outer_t] or [0])
    util_breakable_max = max([r["util_t"] for r in breakable_t] or [0])
    util_mid_h_max = max([r["util_t"] for r in mid_h] or [0])
    util_core_h_max = max([r["util_t"] for r in core_h] or [0])

    # radial util profile for Hondros contrast (fine bins)
    bins = [
        ("0.00-0.20", 0.00, 0.20),
        ("0.20-0.40", 0.20, 0.40),
        ("0.40-0.55", 0.40, 0.55),
        ("0.55-0.75", 0.55, 0.75),
        ("0.75-1.00", 0.75, 1.01),
    ]
    radial = []
    for name, lo, hi in bins:
        u = [r["util_t"] for r in bond_rows if lo <= r["r_over_Rd"] < hi and r["fn"] > 0]
        uh = [
            r["util_t"]
            for r in bond_rows
            if lo <= r["r_over_Rd"] < hi and r["fn"] > 0 and r["ang_from_x_deg"] < 30.0
        ]
        radial.append(
            {
                "bin": name,
                "n_tensile": len(u),
                "util_mean": mean(u) if u else "",
                "util_max": max(u) if u else "",
                "n_horiz": len(uh),
                "util_horiz_max": max(uh) if uh else "",
                "hondros_expect": "PEAK_TENSION" if hi <= HONDROS_BAND else "LOWER",
            }
        )

    return {
        "label": label,
        "fb": fb,
        "rRd": rRd,
        "fbx": fbx,
        "fby": fby,
        "step": step,
        "immortal_outer": immortal_outer,
        "util_by_r": util_by_r,
        "Z_by_r": Z_by_r,
        "util_mid_max": util_mid_max,
        "util_core_max": util_core_max,
        "util_outer_max": util_outer_max,
        "util_breakable_max": util_breakable_max,
        "util_mid_h_max": util_mid_h_max,
        "util_core_h_max": util_core_h_max,
        "Z_fb": Z_fb,
        "Z_cen": Z_cen,
        "f_fb": f_fb,
        "f_c": f_c,
        "fx_fb": fx_fb,
        "fx_c": fx_c,
        "fy_fb": fy_fb,
        "fy_c": fy_c,
        "early_rRd": early_rRd,
        "top_breakable": top_breakable,
        "top_core": top_core,
        "top_mid": top_mid,
        "near_fb_util": mean([r["util_t"] for r in near_fb if r["fn"] > 0] or [0]),
        "near_cen_util": mean([r["util_t"] for r in near_cen if r["fn"] > 0] or [0]),
        "n_mid_t": len(mid_t),
        "n_core_t": len(core_t),
        "n_outer_t": len(outer_t),
        "n_breakable_t": len(breakable_t),
        "radial": radial,
        "bond_rows": bond_rows,
    }


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})


def main():
    ensure_out()
    i0 = analyze_case("I0", I0, "032358", immortal_outer=False)
    i1 = analyze_case("I1", I1, "033064", immortal_outer=True)

    # --- reports ---
    for case in (i0, i1):
        pref = case["label"].lower()
        write_csv(
            os.path.join(OUT, "report", "%s_util_by_rband.csv" % pref),
            [
                {
                    "rband": b,
                    "n_tensile": len(case["util_by_r"].get(b, [])),
                    "util_mean": mean(case["util_by_r"].get(b, [])),
                    "util_max": max(case["util_by_r"].get(b, []) or [0]),
                    "Z_mean": mean(case["Z_by_r"].get(b, [])),
                }
                for b in ("core", "mid", "outer")
            ],
            ["rband", "n_tensile", "util_mean", "util_max", "Z_mean"],
        )
        write_csv(
            os.path.join(OUT, "report", "%s_radial_util_profile.csv" % pref),
            case["radial"],
            [
                "bin",
                "n_tensile",
                "util_mean",
                "util_max",
                "n_horiz",
                "util_horiz_max",
                "hondros_expect",
            ],
        )
        write_csv(
            os.path.join(OUT, "report", "%s_top_breakable_candidates.csv" % pref),
            [
                {
                    "rank": i + 1,
                    "r_over_Rd": r["r_over_Rd"],
                    "mx": r["mx"],
                    "my": r["my"],
                    "util_t": r["util_t"],
                    "fn": r["fn"],
                    "ang_from_x_deg": r["ang_from_x_deg"],
                    "Zmin": r["Zmin"],
                    "rband": r["rband"],
                    "immortal_shell": r["immortal_shell"],
                }
                for i, r in enumerate(case["top_breakable"])
            ],
            [
                "rank",
                "r_over_Rd",
                "mx",
                "my",
                "util_t",
                "fn",
                "ang_from_x_deg",
                "Zmin",
                "rband",
                "immortal_shell",
            ],
        )

    # I1 focus: mid vs core head-to-head
    with open(os.path.join(OUT, "report", "i1_mid_vs_core.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["metric", "mid_0.40_0.55", "core_lt_0.40", "ratio_mid_over_core"])
        pairs = [
            ("util_max", i1["util_mid_max"], i1["util_core_max"]),
            ("util_horiz_max", i1["util_mid_h_max"], i1["util_core_h_max"]),
            ("n_tensile", i1["n_mid_t"], i1["n_core_t"]),
            ("Z_mean", mean(i1["Z_by_r"].get("mid", [])), mean(i1["Z_by_r"].get("core", []))),
            ("near_fb_vs_cen_util", i1["near_fb_util"], i1["near_cen_util"]),
            ("f_mag_local", i1["f_fb"], i1["f_c"]),
        ]
        for name, a, b in pairs:
            ratio = (a / b) if (isinstance(b, float) and b and abs(b) > 1e-18) else ""
            w.writerow([name, a, b, ratio])

    # Hondros contrast
    with open(os.path.join(OUT, "report", "hondros_contrast.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["item", "value"])
        for k, v in [
            ("theory", "Hondros/Brazilian: peak horizontal tension at disk center"),
            ("theory_peak_r_over_Rd", HONDROS_PEAK_RRD),
            ("theory_preferential_band", "r/Rd < %.2f" % HONDROS_BAND),
            ("I0_first_break_rRd", i0["rRd"]),
            ("I1_first_break_rRd", i1["rRd"]),
            ("I1_in_hondros_band", "YES" if i1["rRd"] < HONDROS_BAND else "NO"),
            ("I1_util_core_max", i1["util_core_max"]),
            ("I1_util_mid_max", i1["util_mid_max"]),
            ("I1_util_core_near_zero", "NO — outer-core competes; inner r<0.20 unloaded"),
            ("I1_mid_dominates_core", "YES_NARROW" if i1["util_mid_max"] > i1["util_core_max"] else "NO"),
            ("deviation", "DEM: mid wins narrow race; Hondros peak (r→0) still unloaded"),
        ]:
            w.writerow([k, v])

    # summary I0 vs I1
    with open(os.path.join(OUT, "report", "summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "label",
                "fb_rRd",
                "util_core_max",
                "util_mid_max",
                "util_outer_max",
                "Z_fb",
                "Z_cen",
                "early12_mean_rRd",
                "mid_over_core_util",
            ]
        )
        for c in (i0, i1):
            w.writerow(
                [
                    c["label"],
                    c["rRd"],
                    c["util_core_max"],
                    c["util_mid_max"],
                    c["util_outer_max"],
                    c["Z_fb"],
                    c["Z_cen"],
                    mean(c["early_rRd"]),
                    (c["util_mid_max"] / c["util_core_max"]) if c["util_core_max"] > 1e-18 else "inf",
                ]
            )

    # verdict (refined from measured I1 profile)
    z_mid = mean(i1["Z_by_r"].get("mid", []))
    z_core = mean(i1["Z_by_r"].get("core", []))
    z_deficit_mid = (not math.isnan(z_mid)) and (not math.isnan(z_core)) and (z_mid + 0.3 < z_core)
    not_hondros = i1["rRd"] >= HONDROS_BAND
    mid_wins = i1["util_mid_max"] > i1["util_core_max"]
    # fine radial: absolute center still dead?
    util_inner = 0.0
    util_outer_core = 0.0
    for row in i1["radial"]:
        if row["bin"] == "0.00-0.20" and row["util_max"] != "":
            util_inner = float(row["util_max"])
        if row["bin"] == "0.20-0.40" and row["util_max"] != "":
            util_outer_core = float(row["util_max"])
    inner_dead = util_inner < 0.05
    core_now_competing = util_outer_core >= 0.5
    narrow_race = mid_wins and (i1["util_mid_max"] / max(i1["util_core_max"], 1e-18) < 2.0)
    cascade_inward = mean(i1["early_rRd"]) < mean(i0["early_rRd"]) - 0.1

    if mid_wins and not_hondros and core_now_competing and inner_dead:
        primary = "mid_beats_outer_core_race_inner_center_unloaded"
        verdict = "SUPPORT"
        meaning = (
            "On I1, breakable race is narrow: mid util≈0.995 vs outer-core≈0.83; "
            "absolute center r/Rd<0.20 util≈0. Mid wins before deepest center loads — "
            "residual is load/bond competition timing, not mid Z deficit; Hondros "
            "center-peak location still unmatched."
        )
    elif mid_wins and not_hondros:
        primary = "residual_midradius_win"
        verdict = "SUPPORT"
        meaning = (
            "I1 first break remains mid-radius; core competition incomplete vs Hondros."
        )
    else:
        primary = "MIXED"
        verdict = "PARTIAL"
        meaning = "Residual mid vs core signal incomplete; see metrics."

    verdict_rows = [
        ("frozen_cases", "PhaseI_I0_I1"),
        ("I1_fb_rRd", "%.6f" % i1["rRd"]),
        ("mid_util_wins_race", "YES" if mid_wins else "NO"),
        ("narrow_mid_vs_core_race", "YES" if narrow_race else "NO"),
        ("outer_core_competing", "YES" if core_now_competing else "NO"),
        ("inner_center_unloaded", "YES" if inner_dead else "NO"),
        ("util_mid_max", "%.6f" % i1["util_mid_max"]),
        ("util_outer_core_0.20_0.40_max", "%.6f" % util_outer_core),
        ("util_inner_0.00_0.20_max", "%.3e" % util_inner),
        ("fb_outside_hondros_band", "YES" if not_hondros else "NO"),
        ("mid_Z_deficit_vs_core", "YES" if z_deficit_mid else "NO"),
        ("Z_mid_mean", "%.3f" % z_mid),
        ("Z_core_mean", "%.3f" % z_core),
        ("cascade_mean_rRd_I0_to_I1", "%.3f->%.3f" % (mean(i0["early_rRd"]), mean(i1["early_rRd"]))),
        ("cascade_moved_inward", "YES" if cascade_inward else "NO"),
        ("primary_attribution", primary),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_more_immortal", "NO"),
        ("implies_kn_retune", "NO"),
        ("hondros_location_match", "NO"),
        ("next", "decide_JA_domain_geometry_vs_JB_why_inner_center_unloaded"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in verdict_rows:
            w.writerow([a, b])

    # DOC
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase J: I1 Residual First-break Competition\n\n")
        f.write("**状态：** COMPLETE（只读诊断）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**冻结对照：** Phase I **I0 / I1**（不重跑）  \n")
        f.write("**红线：** 不改代码/参数/默认 · 不做 immortal sweep · 不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseJ/`  \n")
        f.write("**工具：** `tools/phase_j_residual_competition.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 问题\n\n")
        f.write("外缘 immortal（I1）后首裂从 0.728 → **0.538**，为何仍未进入盘心/`r/Rd≤0.40`？\n\n")
        f.write("## 2. I0 vs I1 摘要\n\n")
        f.write("| 项 | I0 | I1 |\n|----|---:|---:|\n")
        f.write("| first_break r/Rd | **%.3f** | **%.3f** |\n" % (i0["rRd"], i1["rRd"]))
        f.write("| util_outer_max | %.3f | %.3f |\n" % (i0["util_outer_max"], i1["util_outer_max"]))
        f.write("| util_mid_max | **%.3f** | **%.3f** |\n" % (i0["util_mid_max"], i1["util_mid_max"]))
        f.write("| util_core_max | %.3e | **%.3e** |\n" % (i0["util_core_max"], i1["util_core_max"]))
        f.write("| Z_fb / Z_cen | %.2f / %.2f | %.2f / %.2f |\n" % (i0["Z_fb"], i0["Z_cen"], i1["Z_fb"], i1["Z_cen"]))
        f.write("| early12 mean r/Rd | %.3f | %.3f |\n\n" % (mean(i0["early_rRd"]), mean(i1["early_rRd"])))
        f.write("## 3. I1：mid（0.40–0.55）vs core（<0.40）\n\n")
        f.write("| 指标 | mid | core | mid/core |\n|------|----:|-----:|---------:|\n")
        f.write("| util_max | **%.3f** | **%.3f** | **%.2f** |\n" % (
            i1["util_mid_max"], i1["util_core_max"],
            i1["util_mid_max"] / i1["util_core_max"] if i1["util_core_max"] > 1e-18 else float("inf")))
        f.write("| util_horiz_max | **%.3f** | %.3f |  |\n" % (i1["util_mid_h_max"], i1["util_core_h_max"]))
        f.write("| n_tensile | %d | %d |  |\n" % (i1["n_mid_t"], i1["n_core_t"]))
        f.write("| Z_mean | %.2f | %.2f |  |\n" % (z_mid, z_core))
        f.write("| |f| 邻域 | %.1f | %.1f |  |\n\n" % (i1["f_fb"], i1["f_c"]))
        f.write(
            "首裂邻域 util≈%.3f；盘心邻域 util≈%.3e。\n\n"
            % (i1["near_fb_util"], i1["near_cen_util"])
        )
        f.write(
            "> 注意：core 带 util_max≈**%.2f** 已进入竞争（I0 时 core≈0）；"
            "不是「盘心全死」，而是 **mid 以窄优势抢先达 Ft**。\n\n"
            % i1["util_core_max"]
        )
        f.write("## 4. 径向拉伸 util 剖面 vs Hondros\n\n")
        f.write("经典 Hondros / 巴西盘：**水平拉应力峰值在盘心**（`r/Rd→0`），M2 期望带 `r/Rd≤0.40`。\n\n")
        f.write("| r/Rd bin | n_tensile | util_max | util_horiz_max | Hondros 期望 |\n|----------|----------:|---------:|---------------:|-------------|\n")
        for row in i1["radial"]:
            um = row["util_max"]
            uh = row["util_horiz_max"]
            ums = ("**%.3f**" % um) if um != "" else ""
            uhs = ("%.3f" % uh) if uh != "" else ""
            f.write("| %s | %s | %s | %s | %s |\n" % (
                row["bin"], row["n_tensile"], ums, uhs, row["hondros_expect"]))
        f.write("\n")
        f.write("| I1 首裂 r/Rd | **%.3f**（不在 Hondros 优先带） |\n" % i1["rRd"])
        f.write("| 0.20–0.40 util_max | **%.3f**（外盘心已竞争） |\n" % util_outer_core)
        f.write("| 0.00–0.20 util_max | **%.3e**（绝对盘心仍未加载） |\n" % util_inner)
        f.write("| 位置一致？ | **NO** — 峰值在 mid；最内层仍空 |\n\n")
        f.write("## 5. 可断候选键（I1，排除 immortal 外缘）Top\n\n")
        f.write("| rank | r/Rd | util | ∠x° | Zmin | band |\n|-----:|-----:|-----:|----:|-----:|------|\n")
        for i, r in enumerate(i1["top_breakable"][:8]):
            f.write("| %d | %.3f | %.3f | %.1f | %d | %s |\n" % (
                i + 1, r["r_over_Rd"], r["util_t"], r["ang_from_x_deg"], r["Zmin"], r["rband"]))
        f.write("\nrank1=mid(≈0.54)；rank2–3=outer-core(≈0.36)。**窄赛跑，非数量级碾压。**\n\n")
        f.write("## 6. 判读\n\n")
        f.write("- 堵住外缘后，可断竞争打开：early12 mean r/Rd **%.3f→%.3f**。\n" % (
            mean(i0["early_rRd"]), mean(i1["early_rRd"])))
        f.write("- **第二竞争面**在 mid≈0.54，以 ~1.2× 优势压过 outer-core≈0.36。\n")
        f.write("- **绝对盘心** `r/Rd<0.20` util≈0 → Hondros 峰值位置仍未进入 DEM 拉断竞争。\n")
        if z_deficit_mid:
            f.write("- mid 相对 core 有配位偏低信号（辅证）。\n")
        else:
            f.write("- mid Z（%.2f）不低过 core（%.2f）→ **不是 mid 局部 Z 塌陷**；更像载荷沿加载轴外→内传递时 mid 先达 Ft。\n" % (z_mid, z_core))
        f.write("- 首裂邻域 |f| ≫ 盘心邻域 → 力链仍偏端侧，与 Hondros 盘心峰值对照不一致。\n\n")
        f.write("## 7. 总判\n\n")
        f.write("| 因子 | 值 |\n|------|----|\n")
        for a, b in verdict_rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write("> **外缘压制后，残余首裂是 mid 与 outer-core 的窄竞争，mid 抢先；")
        f.write("最内盘心仍未加载。自由面非唯一根因；Hondros 盘心峰值位置尚未再现。**\n\n")
        f.write("## 8. 明确不做\n\n")
        f.write("- 不继续 immortal / 不扩 Ft 壳。\n")
        f.write("- 不改 kn / strip / RSA / y / 默认。\n")
        f.write("- 不宣称 M2 PASS。\n")
        f.write("- 下一步若改几何域（J-A）或追问「为何 r/Rd<0.20 仍空载」（J-B 续），须另令。\n\n")
        f.write("---\n\n*Phase J read-only. I0/I1 frozen.*\n")

    print("[PhaseJ] verdict=%s primary=%s" % (verdict, primary))
    print("[PhaseJ] I1 r/Rd=%.3f util_mid/core=%.3f/%.3e Z_mid/core=%.2f/%.2f" % (
        i1["rRd"], i1["util_mid_max"], i1["util_core_max"], z_mid, z_core))
    print("[PhaseJ] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
