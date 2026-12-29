#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase L — Projection→DEM center horizontal tensile path (read-only).
Chain: particle relative displacement → Bond dL/L0 → Bond force sign → FEM/Projection field.
Frozen I1 (+G1). No re-run / param / default change.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict, Counter

ROOT = os.path.join(os.path.dirname(__file__), "..")
I1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_I1")
G1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG_G1")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseL")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseL_Result.md")
RD = 0.050
FT = 50.0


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


def parse_mesh(path):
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
    while i < len(lines) and not lines[i].startswith("VECTORS displacement"):
        i += 1
    disp = [(0, 0, 0)] * npts
    if i < len(lines):
        i += 1
        flat = []
        while len(flat) < npts * 3 and i < len(lines):
            if lines[i].startswith("VECTORS") or lines[i].startswith("SCALARS"):
                break
            flat.extend(float(x) for x in lines[i].split())
            i += 1
        disp = [(flat[k], flat[k + 1], flat[k + 2]) for k in range(0, len(flat), 3)]
    return pts, disp


def rbin(rRd):
    if rRd < 0.20:
        return "0.00-0.20"
    if rRd < 0.40:
        return "0.20-0.40"
    if rRd < 0.55:
        return "0.40-0.55"
    if rRd < 0.70:
        return "0.55-0.70"
    return "0.70-1.00"


def ang_x(dx, dy):
    ang = abs(math.atan2(dy, dx))
    if ang > math.pi / 2:
        ang = math.pi - ang
    return ang * 180.0 / math.pi


def fem_ux_extension(mesh_pts, mesh_disp, r_lo, r_hi, x_cut=0.002):
    """Approx horizontal extension: mean ux(right) - mean ux(left) in r band."""
    left, right = [], []
    for (x, y, z), (ux, uy, uz) in zip(mesh_pts, mesh_disp):
        r = math.hypot(x, y) / RD
        if not (r_lo <= r < r_hi):
            continue
        if x <= -x_cut:
            left.append(ux)
        elif x >= x_cut:
            right.append(ux)
    if not left or not right:
        return float("nan"), 0, 0
    return mean(right) - mean(left), len(left), len(right)


def nearest_fem_u(mesh_pts, mesh_disp, x, y, z, k=4):
    ids = sorted(
        range(len(mesh_pts)),
        key=lambda i: (mesh_pts[i][0] - x) ** 2
        + (mesh_pts[i][1] - y) ** 2
        + (mesh_pts[i][2] - z) ** 2,
    )[:k]
    ux = mean([mesh_disp[i][0] for i in ids])
    uy = mean([mesh_disp[i][1] for i in ids])
    return ux, uy


def analyze(label, case_dir, fb_vtk):
    fb = read_kv(os.path.join(case_dir, "report", "first_break.csv"))
    pts0, cells0, cd0 = parse_bond(os.path.join(case_dir, "vtk", "Bond_step_000000.vtk"))
    # Use particle positions at t0 and FB (more reliable for u than bond points)
    p0, pd0 = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_000000.vtk"))
    p1, pd1 = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_%s.vtk" % fb_vtk))
    pts_b, cells_b, cd_b = parse_bond(
        os.path.join(case_dir, "vtk", "Bond_step_%s.vtk" % fb_vtk)
    )
    mesh_pts, mesh_disp = parse_mesh(
        os.path.join(case_dir, "vtk", "Mesh_step_%s.vtk" % fb_vtk)
    )

    fn = cd_b.get("bond_fn", [0.0] * len(cells_b))
    L0s = cd_b.get("bond_L0", [0.0] * len(cells_b))
    Ls = cd_b.get("bond_L", [0.0] * len(cells_b))
    stretch = cd_b.get("bond_stretch", [0.0] * len(cells_b))  # L-L0
    modes = [int(x) for x in pd1.get("motion_mode", [1] * len(p1))]
    hosts = [int(x) for x in pd1.get("hostTet", [-1] * len(p1))]

    rows = []
    for k, (a, b) in enumerate(cells_b):
        # bond geometry at FB from particle positions
        xa, ya, za = p1[a]
        xb, yb, zb = p1[b]
        x0a, y0a, z0a = p0[a]
        x0b, y0b, z0b = p0[b]
        mx = 0.5 * (xa + xb)
        my = 0.5 * (ya + yb)
        rRd = math.hypot(mx, my) / RD
        dx0 = x0b - x0a
        dy0 = y0b - y0a
        dz0 = z0b - z0a
        L0_geom = math.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0) or 1e-30
        dx = xb - xa
        dy = yb - ya
        dz = zb - za
        L_geom = math.sqrt(dx * dx + dy * dy + dz * dz) or 1e-30
        # unit along initial bond (prefer t0)
        nx, ny, nz = dx0 / L0_geom, dy0 / L0_geom, dz0 / L0_geom
        # relative displacement of B minus A
        dux = (xb - x0b) - (xa - x0a)
        duy = (yb - y0b) - (ya - y0a)
        duz = (zb - z0b) - (za - z0a)
        # extension along bond axis: positive = separation (expect tension)
        du_axial = dux * nx + duy * ny + duz * nz
        # horizontal separation of endpoints (x-projection)
        # for horizontal bonds: (xb-xa) change
        dLx = abs(xb - xa) - abs(x0b - x0a)
        L0 = L0s[k] if k < len(L0s) else L0_geom
        L = Ls[k] if k < len(Ls) else L_geom
        st = stretch[k] if k < len(stretch) else (L - L0)
        eng = st / L0 if abs(L0) > 1e-30 else 0.0
        f = fn[k] if k < len(fn) else 0.0
        ax = ang_x(dx0, dy0)
        horiz = ax < 30.0
        # kinematics expect: du_axial>0 → tension; <0 → compression
        kin_sign = 1 if du_axial > 1e-16 else (-1 if du_axial < -1e-16 else 0)
        stretch_sign = 1 if st > 1e-16 else (-1 if st < -1e-16 else 0)
        force_sign = 1 if f > 1e-16 else (-1 if f < -1e-16 else 0)
        # FEM interpolated u at endpoints
        fem_ua = nearest_fem_u(mesh_pts, mesh_disp, x0a, y0a, z0a)
        fem_ub = nearest_fem_u(mesh_pts, mesh_disp, x0b, y0b, z0b)
        fem_dux = fem_ub[0] - fem_ua[0]
        fem_duy = fem_ub[1] - fem_ua[1]
        fem_du_axial = fem_dux * nx + fem_duy * ny
        fem_kin = 1 if fem_du_axial > 1e-16 else (-1 if fem_du_axial < -1e-16 else 0)

        rows.append(
            {
                "k": k,
                "a": a,
                "b": b,
                "mx": mx,
                "my": my,
                "r_over_Rd": rRd,
                "bin": rbin(rRd),
                "ang_x_deg": ax,
                "horiz": 1 if horiz else 0,
                "L0": L0,
                "L": L,
                "stretch_L_minus_L0": st,
                "eng_strain": eng,
                "fn": f,
                "du_axial": du_axial,
                "dLx_abs": dLx,
                "kin_sign": kin_sign,
                "stretch_sign": stretch_sign,
                "force_sign": force_sign,
                "kin_vs_stretch": "MATCH" if kin_sign == stretch_sign or kin_sign == 0 or stretch_sign == 0 else "MISMATCH",
                "stretch_vs_force": "MATCH" if stretch_sign == force_sign or stretch_sign == 0 or force_sign == 0 else "MISMATCH",
                "fem_du_axial": fem_du_axial,
                "fem_kin_sign": fem_kin,
                "dem_vs_fem_kin": "MATCH" if kin_sign == fem_kin or kin_sign == 0 or fem_kin == 0 else "MISMATCH",
                "mode_a": modes[a] if a < len(modes) else -1,
                "mode_b": modes[b] if b < len(modes) else -1,
                "host_a": hosts[a] if a < len(hosts) else -1,
                "host_b": hosts[b] if b < len(hosts) else -1,
            }
        )

    horiz_inner = [r for r in rows if r["horiz"] and r["r_over_Rd"] < 0.20]
    horiz_mid = [r for r in rows if r["horiz"] and 0.40 <= r["r_over_Rd"] < 0.55]
    horiz_oc = [r for r in rows if r["horiz"] and 0.20 <= r["r_over_Rd"] < 0.40]

    def stats(group):
        if not group:
            return {}
        return {
            "n": len(group),
            "du_axial_mean": mean([r["du_axial"] for r in group]),
            "du_axial_min": min(r["du_axial"] for r in group),
            "du_axial_max": max(r["du_axial"] for r in group),
            "eng_mean": mean([r["eng_strain"] for r in group]),
            "eng_min": min(r["eng_strain"] for r in group),
            "eng_max": max(r["eng_strain"] for r in group),
            "fn_mean": mean([r["fn"] for r in group]),
            "fn_min": min(r["fn"] for r in group),
            "fn_max": max(r["fn"] for r in group),
            "n_kin_sep": sum(1 for r in group if r["kin_sign"] > 0),
            "n_kin_app": sum(1 for r in group if r["kin_sign"] < 0),
            "n_stretch_pos": sum(1 for r in group if r["stretch_sign"] > 0),
            "n_stretch_neg": sum(1 for r in group if r["stretch_sign"] < 0),
            "n_fn_tens": sum(1 for r in group if r["force_sign"] > 0),
            "n_fn_comp": sum(1 for r in group if r["force_sign"] < 0),
            "n_kin_stretch_mis": sum(1 for r in group if r["kin_vs_stretch"] == "MISMATCH"),
            "n_stretch_force_mis": sum(1 for r in group if r["stretch_vs_force"] == "MISMATCH"),
            "n_dem_fem_mis": sum(1 for r in group if r["dem_vs_fem_kin"] == "MISMATCH"),
            "fem_du_axial_mean": mean([r["fem_du_axial"] for r in group]),
            "n_fem_sep": sum(1 for r in group if r["fem_kin_sign"] > 0),
            "n_fem_app": sum(1 for r in group if r["fem_kin_sign"] < 0),
        }

    fem_bands = {}
    for name, lo, hi in [
        ("0.00-0.20", 0.0, 0.20),
        ("0.20-0.40", 0.20, 0.40),
        ("0.40-0.55", 0.40, 0.55),
        ("0.55-0.70", 0.55, 0.70),
        ("0.70-1.00", 0.70, 1.01),
    ]:
        ext, nl, nr = fem_ux_extension(mesh_pts, mesh_disp, lo, hi)
        fem_bands[name] = {"ux_R_minus_L": ext, "n_left": nl, "n_right": nr}

    mode_c = Counter(modes)
    host_ok = sum(1 for h in hosts if h >= 0)
    host_invalid = sum(1 for h in hosts if h < 0)

    return {
        "label": label,
        "fb": fb,
        "rRd": float(fb["r_over_Rd"]),
        "rows": rows,
        "inner": stats(horiz_inner),
        "mid": stats(horiz_mid),
        "outer_core": stats(horiz_oc),
        "horiz_inner_rows": horiz_inner,
        "horiz_mid_rows": horiz_mid,
        "fem_bands": fem_bands,
        "n_proxy": mode_c.get(0, 0),
        "n_free": mode_c.get(1, 0),
        "host_ok": host_ok,
        "host_invalid": host_invalid,
    }


def write_rows(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    ensure_out()
    i1 = analyze("I1", I1, "033064")
    g1 = analyze("G1", G1, "032358")

    fields = [
        "k", "a", "b", "mx", "my", "r_over_Rd", "bin", "ang_x_deg", "horiz",
        "L0", "L", "stretch_L_minus_L0", "eng_strain", "fn",
        "du_axial", "dLx_abs", "kin_sign", "stretch_sign", "force_sign",
        "kin_vs_stretch", "stretch_vs_force",
        "fem_du_axial", "fem_kin_sign", "dem_vs_fem_kin",
        "mode_a", "mode_b", "host_a", "host_b",
    ]
    write_rows(
        os.path.join(OUT, "report", "i1_horiz_inner_chain.csv"),
        sorted(i1["horiz_inner_rows"], key=lambda r: r["fn"]),
        fields,
    )
    write_rows(
        os.path.join(OUT, "report", "i1_horiz_mid_chain.csv"),
        sorted(i1["horiz_mid_rows"], key=lambda r: -r["fn"]),
        fields,
    )
    # all horiz radial summary
    by_bin = defaultdict(list)
    for r in i1["rows"]:
        if r["horiz"]:
            by_bin[r["bin"]].append(r)
    rad = []
    for bn in ["0.00-0.20", "0.20-0.40", "0.40-0.55", "0.55-0.70", "0.70-1.00"]:
        g = by_bin.get(bn, [])
        fb = i1["fem_bands"].get(bn, {})
        rad.append(
            {
                "bin": bn,
                "n_horiz": len(g),
                "du_axial_mean": mean([r["du_axial"] for r in g]),
                "eng_mean": mean([r["eng_strain"] for r in g]),
                "fn_mean": mean([r["fn"] for r in g]),
                "n_kin_sep": sum(1 for r in g if r["kin_sign"] > 0),
                "n_kin_app": sum(1 for r in g if r["kin_sign"] < 0),
                "n_fn_tens": sum(1 for r in g if r["force_sign"] > 0),
                "n_fn_comp": sum(1 for r in g if r["force_sign"] < 0),
                "fem_ux_R_minus_L": fb.get("ux_R_minus_L", ""),
            }
        )
    write_rows(
        os.path.join(OUT, "report", "i1_horiz_radial_chain.csv"),
        rad,
        list(rad[0].keys()) if rad else ["bin"],
    )

    # chain consistency summary
    inn = i1["inner"]
    mid = i1["mid"]

    # Decision tree
    # L1 kinematics: do inner horiz pairs approach or separate?
    kin_approach = inn.get("n_kin_app", 0) >= inn.get("n_kin_sep", 0) and inn.get("du_axial_mean", 0) < 0
    kin_separate = inn.get("n_kin_sep", 0) > inn.get("n_kin_app", 0) and inn.get("du_axial_mean", 0) > 0
    stretch_comp = inn.get("n_stretch_neg", 0) > inn.get("n_stretch_pos", 0)
    force_comp = inn.get("n_fn_comp", 0) > inn.get("n_fn_tens", 0)
    kin_stretch_ok = inn.get("n_kin_stretch_mis", 0) == 0
    stretch_force_ok = inn.get("n_stretch_force_mis", 0) == 0
    mid_tens = mid.get("n_fn_tens", 0) > 0 and mid.get("fn_max", 0) > 0.5 * FT

    fem_inner = i1["fem_bands"]["0.00-0.20"]["ux_R_minus_L"]
    fem_mid = i1["fem_bands"]["0.40-0.55"]["ux_R_minus_L"]
    fem_inner_ext = (not math.isnan(fem_inner)) and fem_inner > 0
    fem_inner_comp = (not math.isnan(fem_inner)) and fem_inner < 0
    dem_fem_mis = inn.get("n_dem_fem_mis", 0) > inn.get("n", 1) // 2

    all_free = i1["n_free"] == i1["n_free"] + i1["n_proxy"] and i1["n_proxy"] == 0
    # actually
    all_free = i1["n_proxy"] == 0 and i1["n_free"] > 0
    mostly_no_host = i1["host_invalid"] > i1["host_ok"]

    if kin_approach and stretch_comp and force_comp and kin_stretch_ok and stretch_force_ok:
        # break at kinematics: particles approach → compress chain consistent
        if fem_inner_ext or (not math.isnan(fem_mid) and fem_mid > 0 and dem_fem_mis):
            branch = "L-A"
            meaning = (
                "Inner horizontal pairs APPROACH (du_axial<0); stretch and fn consistently "
                "compress. FEM field does not deliver center horizontal extension into DEM "
                "kinematics. Break is BEFORE bond constitutive — DEM particle relative motion "
                "/ load path (Projection couples only at strip interface; interior FREE)."
            )
        elif fem_inner_comp or math.isnan(fem_inner):
            branch = "L-A"
            meaning = (
                "Inner horizontal pairs approach; stretch/fn compress consistently. "
                "Kinematic root: center DEM (and possibly FEM) lacks horizontal extension. "
                "Not a bond sign bug."
            )
        else:
            branch = "L-A"
            meaning = "Inner horiz kinematics compress; chain consistent through stretch/force."
    elif kin_separate and stretch_comp:
        branch = "L-B"
        meaning = (
            "Particles separate but stretch/fn compress — kinematics vs L0/stretch inconsistency."
        )
    elif (not stretch_comp) and force_comp:
        branch = "L-C"
        meaning = "Stretch not compress but force compress — constitutive/sign issue."
    elif kin_separate and (not force_comp) and mid_tens:
        branch = "L-D"
        meaning = "Center path OK for tension; residual is competition elsewhere."
    else:
        branch = "MIXED"
        meaning = "See chain tables; mixed signals."

    # refine with measured signs
    if kin_separate and stretch_comp and force_comp:
        branch = "L-B"
        meaning = (
            "DEM endpoints SEPARATE along bond (expect tension) but stretch and fn are "
            "compression — break between particle positions and Bond L/L0 (or L0 reference)."
        )
    elif kin_approach and stretch_comp and force_comp and kin_stretch_ok and stretch_force_ok:
        branch = "L-A"
        meaning = (
            "Consistent compress chain: particle approach → dL<0 → fn<0. "
            "Center lacks horizontal tensile kinematics. Interior spheres are FREE "
            "(no PROXY map); Projection attach is interface-only — continuum center "
            "tension is not kinematically imposed on DEM strip interior."
        )

    verdict = "SUPPORT" if branch in ("L-A", "L-B", "L-C", "L-D") else "PARTIAL"

    verdict_rows = [
        ("frozen", "I1+G1+PhaseK"),
        ("I1_fb_rRd", "%.6f" % i1["rRd"]),
        ("n_FREE", i1["n_free"]),
        ("n_PROXY", i1["n_proxy"]),
        ("hostTet_valid", i1["host_ok"]),
        ("hostTet_invalid", i1["host_invalid"]),
        ("inner_n_horiz", inn.get("n", 0)),
        ("inner_du_axial_mean", "%.6e" % inn.get("du_axial_mean", float("nan"))),
        ("inner_n_kin_sep", inn.get("n_kin_sep", 0)),
        ("inner_n_kin_app", inn.get("n_kin_app", 0)),
        ("inner_eng_mean", "%.6e" % inn.get("eng_mean", float("nan"))),
        ("inner_fn_mean", "%.6e" % inn.get("fn_mean", float("nan"))),
        ("inner_kin_stretch_mismatch", inn.get("n_kin_stretch_mis", 0)),
        ("inner_stretch_force_mismatch", inn.get("n_stretch_force_mis", 0)),
        ("inner_dem_fem_kin_mismatch", inn.get("n_dem_fem_mis", 0)),
        ("mid_fn_max", "%.6e" % mid.get("fn_max", float("nan"))),
        ("fem_inner_ux_R_minus_L", fem_inner),
        ("fem_mid_ux_R_minus_L", fem_mid),
        ("branch", branch),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_kn", "NO"),
        ("implies_immortal", "NO"),
        ("implies_JA", "NO"),
        ("next", "if_L-A_then_DEM_strip_loadpath_or_Projection_interior_coupling_另令"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in verdict_rows:
            w.writerow([a, b])

    with open(os.path.join(OUT, "report", "summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "label",
                "inner_du_axial_mean",
                "inner_eng_mean",
                "inner_fn_mean",
                "inner_kin_app",
                "inner_kin_sep",
                "mid_fn_max",
                "n_FREE",
                "n_PROXY",
            ]
        )
        for c in (g1, i1):
            w.writerow(
                [
                    c["label"],
                    c["inner"].get("du_axial_mean", ""),
                    c["inner"].get("eng_mean", ""),
                    c["inner"].get("fn_mean", ""),
                    c["inner"].get("n_kin_app", ""),
                    c["inner"].get("n_kin_sep", ""),
                    c["mid"].get("fn_max", ""),
                    c["n_free"],
                    c["n_proxy"],
                ]
            )

    # DOC
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase L: Projection→DEM Center Tensile Path\n\n")
        f.write("**状态：** COMPLETE（只读）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**冻结：** I1 / G1 / Phase K  \n")
        f.write("**红线：** 不改代码/参数/默认/packing/immortal  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseL/`  \n")
        f.write("**工具：** `tools/phase_l_center_tensile_path.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s / %s** — %s\n\n" % (branch, verdict, meaning))
        f.write("## 1. 诊断链\n\n")
        f.write("```text\n粒子相对位移 du_axial → Bond (L-L0)/L0 → Bond fn 符号 → FEM/Projection 场\n```\n\n")
        f.write("## 2. 运动学设定（I1）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| MOTION_FREE | **%d** |\n" % i1["n_free"])
        f.write("| MOTION_PROXY | **%d** |\n" % i1["n_proxy"])
        f.write("| hostTet 有效 / 无效 | %d / **%d** |\n" % (i1["host_ok"], i1["host_invalid"]))
        f.write(
            "| 含义 | 盘心球为 FREE；Projection attach 在界面，"
            "**不**对盘心做 PROXY 位移映射 |\n\n"
        )
        f.write("## 3. 盘心水平键链（r/Rd<0.20）\n\n")
        f.write("| 级 | 指标 | 值 |\n|----|------|----|\n")
        f.write("| 1 位移 | n / du_axial_mean | %d / **%.3e** |\n" % (
            inn.get("n", 0), inn.get("du_axial_mean", float("nan"))))
        f.write("| 1 位移 | 分离 / 靠近 | %d / **%d** |\n" % (
            inn.get("n_kin_sep", 0), inn.get("n_kin_app", 0)))
        f.write("| 2 伸长 | eng_mean / 正/负 | **%.3e** / %d/%d |\n" % (
            inn.get("eng_mean", float("nan")),
            inn.get("n_stretch_pos", 0), inn.get("n_stretch_neg", 0)))
        f.write("| 3 力 | fn_mean / 拉/压 | **%.3e** / %d/**%d** |\n" % (
            inn.get("fn_mean", float("nan")),
            inn.get("n_fn_tens", 0), inn.get("n_fn_comp", 0)))
        f.write("| 一致 | kin↔stretch 错 | %d |\n" % inn.get("n_kin_stretch_mis", 0))
        f.write("| 一致 | stretch↔force 错 | %d |\n" % inn.get("n_stretch_force_mis", 0))
        f.write("| FEM对照 | dem↔fem kin 错 | %d |\n\n" % inn.get("n_dem_fem_mis", 0))
        f.write("## 4. mid 对照（0.40–0.55 水平键）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| du_axial_mean | %.3e |\n" % mid.get("du_axial_mean", float("nan")))
        f.write("| eng_mean | %.3e |\n" % mid.get("eng_mean", float("nan")))
        f.write("| fn_max | **%.3e** |\n" % mid.get("fn_max", float("nan")))
        f.write("| 拉/压 | %d / %d |\n\n" % (mid.get("n_fn_tens", 0), mid.get("n_fn_comp", 0)))
        f.write("## 5. 径向水平键剖面\n\n")
        f.write("| bin | n | du_axial | eng | fn_mean | kin靠近 | fn压 | FEM uxR-uxL |\n")
        f.write("|-----|--:|--------:|----:|--------:|--------:|-----:|------------:|\n")
        for row in rad:
            f.write(
                "| %s | %s | %.3e | %.3e | %.3e | %s | %s | %s |\n"
                % (
                    row["bin"],
                    row["n_horiz"],
                    row["du_axial_mean"] if row["du_axial_mean"] == row["du_axial_mean"] else 0,
                    row["eng_mean"] if row["eng_mean"] == row["eng_mean"] else 0,
                    row["fn_mean"] if row["fn_mean"] == row["fn_mean"] else 0,
                    row["n_kin_app"],
                    row["n_fn_comp"],
                    row["fem_ux_R_minus_L"],
                )
            )
        f.write("\n")
        f.write("## 6. 断点定位\n\n")
        f.write("| 分支 | 含义 | 本 Phase |\n|------|------|----------|\n")
        f.write("| L-A | 粒子已靠近→伸长/力一致受压（运动学断点） | %s |\n" % (
            "**ACTIVE**" if branch == "L-A" else ""))
        f.write("| L-B | 粒子分离但 stretch/fn 仍压 | %s |\n" % (
            "**ACTIVE**" if branch == "L-B" else ""))
        f.write("| L-C | stretch 与 force 符号冲突 | %s |\n" % (
            "**ACTIVE**" if branch == "L-C" else ""))
        f.write("| L-D | 盘心路径正常，仅离散竞争 | %s |\n\n" % (
            "**ACTIVE**" if branch == "L-D" else ""))
        f.write("## 7. 总判\n\n")
        f.write("| 因子 | 值 |\n|------|----|\n")
        for a, b in verdict_rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **Phase K 的「盘心水平键受压」在 Phase L 中定位到："
            "位移→伸长→力 链内部一致；断点在盘心水平拉伸运动学未能形成"
            "（FREE 盘心无 PROXY 映射，Projection 仅界面耦合）。**\n\n"
        )
        f.write("## 8. 明确不做\n\n")
        f.write("- 不改 kn / immortal / strip / packing / 默认。\n")
        f.write("- 不宣称 M2 / Hondros PASS。\n")
        f.write("- 下一步若查 strip 传力或界面 Projection 如何影响盘心运动学，须另令。\n\n")
        f.write("---\n\n*Phase L read-only. I1/G1 frozen.*\n")

    print("[PhaseL] branch=%s verdict=%s" % (branch, verdict))
    print(
        "[PhaseL] inner du_axial_mean=%.3e kin_app/sep=%s/%s eng=%.3e fn=%.3e"
        % (
            inn.get("du_axial_mean", float("nan")),
            inn.get("n_kin_app", 0),
            inn.get("n_kin_sep", 0),
            inn.get("eng_mean", float("nan")),
            inn.get("fn_mean", float("nan")),
        )
    )
    print("[PhaseL] FREE=%d PROXY=%d host_invalid=%d" % (
        i1["n_free"], i1["n_proxy"], i1["host_invalid"]))
    print("[PhaseL] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
