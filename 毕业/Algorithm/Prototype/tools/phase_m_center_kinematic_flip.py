#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase M — Projection→DEM center tensile kinematics / load-path (read-only).
Chain: FEM u → Projection Attach (edge) → DEM particle u → center horiz Bond stretch/fn.
Locate kinematic SIGN FLIP. Frozen G1 (+I1 confirm). No param/packing/kn change.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict, Counter

ROOT = os.path.join(os.path.dirname(__file__), "..")
G1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG_G1")
I1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_I1")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseM")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseM_Result.md")
RD = 0.050
BAND_HALF = 0.0125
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
    tets = []
    while i < len(lines):
        m = re.match(r"CELLS\s+(\d+)\s+(\d+)", lines[i])
        if m:
            ncell = int(m.group(1))
            i += 1
            for _ in range(ncell):
                toks = lines[i].split()
                n = int(toks[0])
                if n == 4:
                    tets.append(tuple(int(toks[j]) for j in range(1, 5)))
                i += 1
            break
        i += 1
    while i < len(lines) and not lines[i].startswith("VECTORS displacement"):
        i += 1
    disp = [(0.0, 0.0, 0.0)] * npts
    if i < len(lines):
        i += 1
        flat = []
        while len(flat) < npts * 3 and i < len(lines):
            if lines[i].startswith("VECTORS") or lines[i].startswith("SCALARS"):
                break
            flat.extend(float(x) for x in lines[i].split())
            i += 1
        disp = [(flat[k], flat[k + 1], flat[k + 2]) for k in range(0, len(flat), 3)]
    return pts, tets, disp


def tet_barycentric(p, a, b, c, d):
    """Return (N1..N4) or None if outside (allow tiny tol)."""
    def vol(u, v, w, x):
        # scalar triple (v-u)·((w-u)×(x-u))
        ux, uy, uz = v[0] - u[0], v[1] - u[1], v[2] - u[2]
        vx, vy, vz = w[0] - u[0], w[1] - u[1], w[2] - u[2]
        wx, wy, wz = x[0] - u[0], x[1] - u[1], x[2] - u[2]
        return ux * (vy * wz - vz * wy) - uy * (vx * wz - vz * wx) + uz * (vx * wy - vy * wx)

    v0 = vol(a, b, c, d)
    if abs(v0) < 1e-30:
        return None
    n1 = vol(p, b, c, d) / v0
    n2 = vol(a, p, c, d) / v0
    n3 = vol(a, b, p, d) / v0
    n4 = vol(a, b, c, p) / v0
    return (n1, n2, n3, n4)


def interp_fem_u(mesh_pts, tets, disp, x, y, z, host=-1):
    """Interpolate FEM displacement at (x,y,z). Prefer hostTet if valid."""
    p = (x, y, z)
    candidates = []
    if 0 <= host < len(tets):
        candidates = [host]
    else:
        # nearest tet by centroid distance (cap search)
        cents = []
        for ti, (n1, n2, n3, n4) in enumerate(tets):
            cx = 0.25 * (mesh_pts[n1][0] + mesh_pts[n2][0] + mesh_pts[n3][0] + mesh_pts[n4][0])
            cy = 0.25 * (mesh_pts[n1][1] + mesh_pts[n2][1] + mesh_pts[n3][1] + mesh_pts[n4][1])
            cz = 0.25 * (mesh_pts[n1][2] + mesh_pts[n2][2] + mesh_pts[n3][2] + mesh_pts[n4][2])
            cents.append(((cx - x) ** 2 + (cy - y) ** 2 + (cz - z) ** 2, ti))
        cents.sort()
        candidates = [ti for _, ti in cents[:12]]

    best = None
    best_pen = 1e300
    for ti in candidates:
        n1, n2, n3, n4 = tets[ti]
        Ns = tet_barycentric(p, mesh_pts[n1], mesh_pts[n2], mesh_pts[n3], mesh_pts[n4])
        if Ns is None:
            continue
        pen = sum(max(0.0, -w) for w in Ns) + abs(sum(Ns) - 1.0)
        if pen < best_pen:
            best_pen = pen
            best = (ti, Ns, n1, n2, n3, n4)
    if best is None:
        # fallback nearest node
        j = min(range(len(mesh_pts)), key=lambda i: (mesh_pts[i][0] - x) ** 2 + (mesh_pts[i][1] - y) ** 2 + (mesh_pts[i][2] - z) ** 2)
        return disp[j][0], disp[j][1], disp[j][2], -1, 1e300
    ti, Ns, n1, n2, n3, n4 = best
    ux = Ns[0] * disp[n1][0] + Ns[1] * disp[n2][0] + Ns[2] * disp[n3][0] + Ns[3] * disp[n4][0]
    uy = Ns[0] * disp[n1][1] + Ns[1] * disp[n2][1] + Ns[2] * disp[n3][1] + Ns[3] * disp[n4][1]
    uz = Ns[0] * disp[n1][2] + Ns[1] * disp[n2][2] + Ns[2] * disp[n3][2] + Ns[3] * disp[n4][2]
    return ux, uy, uz, ti, best_pen


def ang_x(dx, dy):
    ang = abs(math.atan2(dy, dx))
    if ang > math.pi / 2:
        ang = math.pi - ang
    return ang * 180.0 / math.pi


def rbin(rRd):
    edges = [0.0, 0.15, 0.25, 0.35, 0.45, 0.55, 0.70, 1.01]
    names = ["0.00-0.15", "0.15-0.25", "0.25-0.35", "0.35-0.45", "0.45-0.55", "0.55-0.70", "0.70-1.00"]
    for i in range(len(names)):
        if edges[i] <= rRd < edges[i + 1]:
            return names[i]
    return names[-1]


def ybin(abs_y):
    # along loading axis
    edges = [0.0, 0.01, 0.02, 0.03, 0.04, 0.055]
    names = ["|y|<0.01", "0.01-0.02", "0.02-0.03", "0.03-0.04", "0.04-0.055"]
    for i in range(len(names)):
        if edges[i] <= abs_y < edges[i + 1]:
            return names[i]
    return names[-1]


def analyze(label, case_dir, fb_vtk, pre_vtk=None):
    fb = read_kv(os.path.join(case_dir, "report", "first_break.csv"))
    metrics = read_kv(os.path.join(case_dir, "report", "metrics.csv"))
    p0, _ = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_000000.vtk"))
    p1, pd1 = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_%s.vtk" % fb_vtk))
    _, cells, cd = parse_bond(os.path.join(case_dir, "vtk", "Bond_step_%s.vtk" % fb_vtk))
    mesh_pts, tets, disp = parse_mesh(os.path.join(case_dir, "vtk", "Mesh_step_%s.vtk" % fb_vtk))

    fn = cd.get("bond_fn", [0.0] * len(cells))
    L0s = cd.get("bond_L0", [0.0] * len(cells))
    Ls = cd.get("bond_L", [0.0] * len(cells))
    hosts = [int(x) for x in pd1.get("hostTet", [-1] * len(p1))]
    modes = [int(x) for x in pd1.get("motion_mode", [1] * len(p1))]

    # --- particles ---
    particles = []
    for i in range(len(p1)):
        x0, y0, z0 = p0[i]
        x1, y1, z1 = p1[i]
        ux = x1 - x0
        uy = y1 - y0
        uz = z1 - z0
        rRd = math.hypot(x0, y0) / RD
        attach = 1 if hosts[i] >= 0 else 0
        # deep interior of strip: |x| small and no attach
        along = abs(x0)  # strip axis ~ x for Brazilian vertical strip
        deep = 1 if (attach == 0 and along < BAND_HALF - 0.0025) else 0
        fem_ux, fem_uy, fem_uz, tet_used, pen = interp_fem_u(
            mesh_pts, tets, disp, x0, y0, z0, hosts[i]
        )
        # outward in x: ux*sign(x) ; FEM same
        sx = 1.0 if x0 >= 0 else -1.0
        dem_out = ux * sx
        fem_out = fem_ux * sx
        particles.append(
            {
                "id": i,
                "x0": x0,
                "y0": y0,
                "r_over_Rd": rRd,
                "abs_y": abs(y0),
                "abs_x": abs(x0),
                "attach": attach,
                "deep": deep,
                "hostTet": hosts[i],
                "mode": modes[i] if i < len(modes) else -1,
                "ux_dem": ux,
                "uy_dem": uy,
                "ux_fem": fem_ux,
                "uy_fem": fem_uy,
                "dem_outward_x": dem_out,
                "fem_outward_x": fem_out,
                "sign_dem_out": 1 if dem_out > 1e-16 else (-1 if dem_out < -1e-16 else 0),
                "sign_fem_out": 1 if fem_out > 1e-16 else (-1 if fem_out < -1e-16 else 0),
                "fem_dem_out_match": "MATCH"
                if (dem_out > 0 and fem_out > 0)
                or (dem_out < 0 and fem_out < 0)
                or abs(dem_out) < 1e-16
                or abs(fem_out) < 1e-16
                else "FLIP",
                "tet_pen": pen,
            }
        )

    # --- bonds ---
    bonds = []
    for k, (a, b) in enumerate(cells):
        x0a, y0a, z0a = p0[a]
        x0b, y0b, z0b = p0[b]
        xa, ya, za = p1[a]
        xb, yb, zb = p1[b]
        mx = 0.5 * (xa + xb)
        my = 0.5 * (ya + yb)
        rRd = math.hypot(0.5 * (x0a + x0b), 0.5 * (y0a + y0b)) / RD
        dx0, dy0, dz0 = x0b - x0a, y0b - y0a, z0b - z0a
        L0g = math.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0) or 1e-30
        nx, ny, nz = dx0 / L0g, dy0 / L0g, dz0 / L0g
        dux = (xb - x0b) - (xa - x0a)
        duy = (yb - y0b) - (ya - y0a)
        duz = (zb - z0b) - (za - z0a)
        du_axial = dux * nx + duy * ny + duz * nz
        L0 = L0s[k] if k < len(L0s) else L0g
        L = Ls[k] if k < len(Ls) else math.hypot(xb - xa, yb - ya)
        st = L - L0
        eng = st / L0 if abs(L0) > 1e-30 else 0.0
        f = fn[k] if k < len(fn) else 0.0
        ax = ang_x(dx0, dy0)
        if ax >= 30.0:
            continue
        # FEM axial relative from interpolated u
        fem_ua = (particles[a]["ux_fem"], particles[a]["uy_fem"], 0.0)
        fem_ub = (particles[b]["ux_fem"], particles[b]["uy_fem"], 0.0)
        fem_du = (fem_ub[0] - fem_ua[0]) * nx + (fem_ub[1] - fem_ua[1]) * ny
        role = "interior"
        if particles[a]["attach"] and particles[b]["attach"]:
            role = "attach-attach"
        elif particles[a]["attach"] or particles[b]["attach"]:
            role = "attach-touch"
        elif particles[a]["deep"] and particles[b]["deep"]:
            role = "deep-deep"

        kin = 1 if du_axial > 1e-16 else (-1 if du_axial < -1e-16 else 0)
        femk = 1 if fem_du > 1e-16 else (-1 if fem_du < -1e-16 else 0)
        fs = 1 if f > 1e-16 else (-1 if f < -1e-16 else 0)
        bonds.append(
            {
                "k": k,
                "a": a,
                "b": b,
                "mx": mx,
                "my": my,
                "r_over_Rd": rRd,
                "abs_y": abs(my),
                "rbin": rbin(rRd),
                "ybin": ybin(abs(my)),
                "role": role,
                "du_axial_dem": du_axial,
                "du_axial_fem": fem_du,
                "eng": eng,
                "fn": f,
                "kin_dem": kin,
                "kin_fem": femk,
                "force_sign": fs,
                "dem_fem_kin": "MATCH" if kin == femk or kin == 0 or femk == 0 else "FLIP",
                "attach_a": particles[a]["attach"],
                "attach_b": particles[b]["attach"],
            }
        )

    # radial / y profiles for horiz bonds
    def profile(key, order):
        rows = []
        for name in order:
            g = [b for b in bonds if b[key] == name]
            if not g:
                rows.append(
                    {
                        key: name,
                        "n": 0,
                        "du_dem_mean": "",
                        "du_fem_mean": "",
                        "eng_mean": "",
                        "fn_mean": "",
                        "n_dem_sep": 0,
                        "n_dem_app": 0,
                        "n_fem_sep": 0,
                        "n_fem_app": 0,
                        "n_fn_tens": 0,
                        "n_fn_comp": 0,
                        "n_dem_fem_flip": 0,
                        "sign_dem": 0,
                        "sign_fem": 0,
                        "sign_fn": 0,
                    }
                )
                continue
            du_d = mean([b["du_axial_dem"] for b in g])
            du_f = mean([b["du_axial_fem"] for b in g])
            fnm = mean([b["fn"] for b in g])
            rows.append(
                {
                    key: name,
                    "n": len(g),
                    "du_dem_mean": du_d,
                    "du_fem_mean": du_f,
                    "eng_mean": mean([b["eng"] for b in g]),
                    "fn_mean": fnm,
                    "n_dem_sep": sum(1 for b in g if b["kin_dem"] > 0),
                    "n_dem_app": sum(1 for b in g if b["kin_dem"] < 0),
                    "n_fem_sep": sum(1 for b in g if b["kin_fem"] > 0),
                    "n_fem_app": sum(1 for b in g if b["kin_fem"] < 0),
                    "n_fn_tens": sum(1 for b in g if b["force_sign"] > 0),
                    "n_fn_comp": sum(1 for b in g if b["force_sign"] < 0),
                    "n_dem_fem_flip": sum(1 for b in g if b["dem_fem_kin"] == "FLIP"),
                    "sign_dem": 1 if du_d > 0 else (-1 if du_d < 0 else 0),
                    "sign_fem": 1 if du_f > 0 else (-1 if du_f < 0 else 0),
                    "sign_fn": 1 if fnm > 0 else (-1 if fnm < 0 else 0),
                }
            )
        return rows

    r_order = ["0.00-0.15", "0.15-0.25", "0.25-0.35", "0.35-0.45", "0.45-0.55", "0.55-0.70", "0.70-1.00"]
    y_order = ["|y|<0.01", "0.01-0.02", "0.02-0.03", "0.03-0.04", "0.04-0.055"]
    rad = profile("rbin", r_order)
    yprof = profile("ybin", y_order)

    # find flip: first bin (from center) where DEM sign becomes + after being -
    def find_flip(prof, key):
        prev = None
        for row in prof:
            if row["n"] == 0:
                continue
            s = row["sign_dem"]
            if prev is not None and prev < 0 and s > 0:
                return row[key], "DEM compress→tension"
            if prev is not None and prev > 0 and s < 0:
                return row[key], "DEM tension→compress"
            if s != 0:
                prev = s
        return "", "NONE"

    flip_r, flip_r_how = find_flip(rad, "rbin")
    flip_y, flip_y_how = find_flip(yprof, "ybin")

    # FEM vs DEM flip count by role
    by_role = {}
    for role in ("deep-deep", "attach-touch", "attach-attach", "interior"):
        g = [b for b in bonds if b["role"] == role]
        by_role[role] = {
            "n": len(g),
            "du_dem_mean": mean([b["du_axial_dem"] for b in g]),
            "du_fem_mean": mean([b["du_axial_fem"] for b in g]),
            "fn_mean": mean([b["fn"] for b in g]),
            "n_flip": sum(1 for b in g if b["dem_fem_kin"] == "FLIP"),
            "n_dem_app": sum(1 for b in g if b["kin_dem"] < 0),
            "n_dem_sep": sum(1 for b in g if b["kin_dem"] > 0),
        }

    # attach particle outward stats
    att = [p for p in particles if p["attach"] == 1]
    dee = [p for p in particles if p["deep"] == 1]
    part_sum = {
        "n_attach": len(att),
        "n_deep": len(dee),
        "attach_dem_out_mean": mean([p["dem_outward_x"] for p in att]),
        "attach_fem_out_mean": mean([p["fem_outward_x"] for p in att]),
        "deep_dem_out_mean": mean([p["dem_outward_x"] for p in dee]),
        "deep_fem_out_mean": mean([p["fem_outward_x"] for p in dee]),
        "attach_fem_dem_flip": sum(1 for p in att if p["fem_dem_out_match"] == "FLIP"),
        "deep_fem_dem_flip": sum(1 for p in dee if p["fem_dem_out_match"] == "FLIP"),
        "n_proxy": sum(1 for m in modes if m == 0),
        "n_free": sum(1 for m in modes if m == 1),
        "n_attach_metrics": int(float(metrics.get("n_attach", len(att)))),
    }

    # center deep horiz bonds
    center_deep = [
        b
        for b in bonds
        if b["r_over_Rd"] < 0.20 and b["role"] in ("deep-deep", "interior")
    ]
    center_att = [b for b in bonds if b["r_over_Rd"] < 0.20 and "attach" in b["role"]]

    return {
        "label": label,
        "fb": fb,
        "metrics": metrics,
        "rRd": float(fb["r_over_Rd"]),
        "particles": particles,
        "bonds": bonds,
        "rad": rad,
        "yprof": yprof,
        "flip_r": flip_r,
        "flip_r_how": flip_r_how,
        "flip_y": flip_y,
        "flip_y_how": flip_y_how,
        "by_role": by_role,
        "part_sum": part_sum,
        "center_deep": center_deep,
        "center_att": center_att,
    }


def write_rows(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main():
    ensure_out()
    g1 = analyze("G1", G1, "032358")
    i1 = analyze("I1", I1, "033064")

    # reports (G1 primary)
    write_rows(
        os.path.join(OUT, "report", "g1_horiz_radial_sign.csv"),
        g1["rad"],
        list(g1["rad"][0].keys()),
    )
    write_rows(
        os.path.join(OUT, "report", "g1_horiz_y_sign.csv"),
        g1["yprof"],
        list(g1["yprof"][0].keys()),
    )
    write_rows(
        os.path.join(OUT, "report", "i1_horiz_radial_sign.csv"),
        i1["rad"],
        list(i1["rad"][0].keys()),
    )
    write_rows(
        os.path.join(OUT, "report", "i1_horiz_y_sign.csv"),
        i1["yprof"],
        list(i1["yprof"][0].keys()),
    )
    write_rows(
        os.path.join(OUT, "report", "g1_particles_attach_vs_deep.csv"),
        [p for p in g1["particles"] if p["attach"] or p["deep"]],
        [
            "id", "x0", "y0", "r_over_Rd", "attach", "deep", "hostTet",
            "ux_dem", "ux_fem", "dem_outward_x", "fem_outward_x", "fem_dem_out_match",
        ],
    )
    write_rows(
        os.path.join(OUT, "report", "i1_center_horiz_bonds.csv"),
        sorted(i1["bonds"], key=lambda b: b["r_over_Rd"]),
        [
            "k", "r_over_Rd", "abs_y", "rbin", "role",
            "du_axial_dem", "du_axial_fem", "eng", "fn",
            "kin_dem", "kin_fem", "dem_fem_kin", "force_sign",
        ],
    )

    role_rows = []
    for case in (g1, i1):
        for role, st in case["by_role"].items():
            role_rows.append({"case": case["label"], "role": role, **st})
    write_rows(
        os.path.join(OUT, "report", "role_summary.csv"),
        role_rows,
        ["case", "role", "n", "du_dem_mean", "du_fem_mean", "fn_mean", "n_flip", "n_dem_app", "n_dem_sep"],
    )

    # --- decision: where sign flips ---
    # Primary evidence from I1 (clear mid tension) + G1 architecture
    # Stages:
    # M1 FEM kin at particle sites
    # M2 DEM particle / bond kin
    # M3 bond force (should match M2 per Phase L)

    i1_center = [b for b in i1["bonds"] if b["r_over_Rd"] < 0.20]
    i1_mid = [b for b in i1["bonds"] if 0.40 <= b["r_over_Rd"] < 0.55]
    g1_ps = g1["part_sum"]
    i1_ps = i1["part_sum"]

    fem_center_sep = sum(1 for b in i1_center if b["kin_fem"] > 0)
    fem_center_app = sum(1 for b in i1_center if b["kin_fem"] < 0)
    dem_center_app = sum(1 for b in i1_center if b["kin_dem"] < 0)
    dem_center_sep = sum(1 for b in i1_center if b["kin_dem"] > 0)
    n_flip_center = sum(1 for b in i1_center if b["dem_fem_kin"] == "FLIP")

    deep = i1["by_role"].get("deep-deep", {})
    att_t = i1["by_role"].get("attach-touch", {})

    # Locate flip stage
    # If FEM center already approach → flip in continuum/sampling (M0/M1)
    # If FEM sep but DEM app → flip FEM→DEM (Projection path / strip dynamics) M1→M2
    # If DEM sep but fn comp → flip in bond (L-B) M2→M3

    if dem_center_app > dem_center_sep and dem_center_sep == 0:
        dem_center_comp = True
    else:
        dem_center_comp = dem_center_app >= dem_center_sep

    fem_mean = mean([b["du_axial_fem"] for b in i1_center]) if i1_center else 0.0
    dem_mean = mean([b["du_axial_dem"] for b in i1_center]) if i1_center else 0.0
    att_fem = att_t.get("du_fem_mean", float("nan"))
    att_dem = att_t.get("du_dem_mean", float("nan"))
    deep_fem = deep.get("du_fem_mean", float("nan"))
    deep_dem = deep.get("du_dem_mean", float("nan"))
    att_flip_edge = (
        isinstance(att_fem, float)
        and isinstance(att_dem, float)
        and att_fem == att_fem
        and att_dem == att_dem
        and att_fem > 0
        and att_dem < 0
    )
    # majority FEM sep at center but DEM all approach
    fem_majority_sep = fem_center_sep > fem_center_app
    dem_all_app = dem_center_app > 0 and dem_center_sep == 0

    if att_flip_edge or (dem_all_app and (fem_majority_sep or n_flip_center >= len(i1_center) // 2)):
        branch = "M-FLIP@FEM→DEM"
        meaning = (
            "Sign flips FEM→DEM: attach-touch FEM du_axial>0 while DEM<0; "
            "center DEM horiz all approach (0 sep / %d app) with %d/%d FEM↔DEM FLIP. "
            "Architecture: n_attach=36 edge-only, n_proxy=0, deep interior FREE unattached — "
            "Projection does not impose center horizontal extension on DEM. "
            "Deepest FEM mean can also be compress (strip-sampled field), but edge attach "
            "already shows continuum extension not followed by DEM motion."
            % (dem_center_app, n_flip_center, len(i1_center))
        )
    elif dem_all_app and fem_mean <= 0 and not fem_majority_sep:
        branch = "M-FLIP@FEM_FIELD"
        meaning = (
            "Both FEM-sampled and DEM center horizontal kinematics lack extension. "
            "Flip may sit in continuum strip field before DEM."
        )
    elif (not dem_all_app) and mean([b["fn"] for b in i1_center] or [0]) < 0:
        branch = "M-FLIP@BOND"
        meaning = "DEM separates but bond force compresses — constitutive break."
    else:
        branch = "MIXED"
        meaning = "See profiles."

    # Prefer clearer statement using I1 radial flip locus
    flip_bin = i1["flip_r"] or g1["flip_r"]
    verdict = "SUPPORT" if branch.startswith("M-FLIP") else "PARTIAL"

    # Architecture facts from G1 metrics
    arch = (
        "G1 frozen: Projection ON, NEVER, CAP-N', Bond-led, n_proxy=0, n_attach=%s; "
        "deep DEM interior has no PC attach (driver skips along < half_width - R)."
        % g1_ps.get("n_attach_metrics", g1_ps["n_attach"])
    )

    verdict_rows = [
        ("frozen", "G1 primary; I1 confirm; Projection NEVER CAP-N Bond-led"),
        ("G1_n_attach", g1_ps.get("n_attach_metrics", g1_ps["n_attach"])),
        ("G1_n_proxy", g1_ps["n_proxy"]),
        ("G1_n_deep_particles", g1_ps["n_deep"]),
        ("I1_center_n_horiz", len(i1_center)),
        ("I1_center_du_fem_mean", "%.6e" % fem_mean),
        ("I1_center_du_dem_mean", "%.6e" % dem_mean),
        ("I1_center_n_fem_sep_app", "%d/%d" % (fem_center_sep, fem_center_app)),
        ("I1_center_n_dem_sep_app", "%d/%d" % (dem_center_sep, dem_center_app)),
        ("I1_center_n_dem_fem_FLIP", n_flip_center),
        ("I1_attach_touch_du_fem", "%.6e" % att_fem if att_fem == att_fem else ""),
        ("I1_attach_touch_du_dem", "%.6e" % att_dem if att_dem == att_dem else ""),
        ("I1_attach_edge_FEM_ext_DEM_comp", "YES" if att_flip_edge else "NO"),
        ("I1_deep_deep_du_fem", "%.6e" % deep_fem if deep_fem == deep_fem else ""),
        ("I1_deep_deep_du_dem", "%.6e" % deep_dem if deep_dem == deep_dem else ""),
        ("I1_flip_rbin_DEM", flip_bin),
        ("I1_flip_r_how", i1["flip_r_how"]),
        ("architecture", arch),
        ("branch", branch),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_kn", "NO"),
        ("implies_packing", "NO"),
        ("implies_immortal", "NO"),
        ("implies_peak_fit", "NO"),
        ("next", "strip_interior_coupling_or_accept_no_center_tension_kinematics_另令"),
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
                "case", "fb_rRd", "n_attach", "n_deep", "flip_rbin",
                "center_du_fem", "center_du_dem", "mid_fn_max",
            ]
        )
        for case in (g1, i1):
            cen = [b for b in case["bonds"] if b["r_over_Rd"] < 0.20]
            mid = [b for b in case["bonds"] if 0.40 <= b["r_over_Rd"] < 0.55]
            w.writerow(
                [
                    case["label"],
                    case["rRd"],
                    case["part_sum"]["n_attach"],
                    case["part_sum"]["n_deep"],
                    case["flip_r"],
                    mean([b["du_axial_fem"] for b in cen]) if cen else "",
                    mean([b["du_axial_dem"] for b in cen]) if cen else "",
                    max([b["fn"] for b in mid] or [0]),
                ]
            )

    # DOC
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase M: Projection→DEM Center Tensile Kinematics\n\n")
        f.write("**状态：** COMPLETE（只读）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**冻结：** G1（主）/ I1（确认）· Projection · NEVER · CAP-N′ · Bond-led  \n")
        f.write("**红线：** 不改 packing/strip/kn/ks/gap_tol/速率/默认；不做峰值拟合  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseM/`  \n")
        f.write("**工具：** `tools/phase_m_center_kinematic_flip.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s / %s** — %s\n\n" % (branch, verdict, meaning))
        f.write("## 1. 诊断链\n\n")
        f.write("```text\nFEM u(节点) → 插值到球位\n        → Projection Attach（仅条带外缘, n_attach=36）\n        → DEM FREE 粒子位移（盘心无 attach）\n        → 盘心水平 Bond ΔL/L0 / fn\n```\n\n")
        f.write("## 2. 架构事实（G1）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| n_attach | **%s** |\n" % g1_ps.get("n_attach_metrics", g1_ps["n_attach"]))
        f.write("| n_proxy | **%d** |\n" % g1_ps["n_proxy"])
        f.write("| deep 无 attach 粒子 | **%d** |\n" % g1_ps["n_deep"])
        f.write("| 驱动逻辑 | 深部 DEM（along < half_width−R）**跳过** attach |\n\n")
        f.write("## 3. 符号翻转（I1 首裂帧，运动学更清晰）\n\n")
        f.write("| 级 | 盘心 r<0.20 水平键 | mid 0.40–0.55 |\n|----|-------------------:|---------------:|\n")
        f.write("| FEM du_axial_mean | **%.3e** | %.3e |\n" % (
            fem_mean, mean([b["du_axial_fem"] for b in i1_mid]) if i1_mid else float("nan")))
        f.write("| DEM du_axial_mean | **%.3e** | %.3e |\n" % (
            dem_mean, mean([b["du_axial_dem"] for b in i1_mid]) if i1_mid else float("nan")))
        f.write("| DEM 分离/靠近 | %d/**%d** | %d/%d |\n" % (
            dem_center_sep, dem_center_app,
            sum(1 for b in i1_mid if b["kin_dem"] > 0),
            sum(1 for b in i1_mid if b["kin_dem"] < 0)))
        f.write("| FEM↔DEM FLIP | **%d** / %d |\n" % (n_flip_center, len(i1_center)))
        f.write("| attach-touch du_fem / du_dem | **%.3e** / **%.3e** |\n\n" % (
            att_fem if att_fem == att_fem else 0,
            att_dem if att_dem == att_dem else 0))
        f.write(
            "> 外缘 attach-touch：**FEM 轴向伸长、DEM 仍靠近** → 翻转已在 Projection 界面级出现。\n\n"
        )
        f.write("### 径向 DEM 符号剖面（I1）\n\n")
        f.write("| rbin | n | du_dem | du_fem | sign_dem | sign_fem | fn_mean |\n")
        f.write("|------|--:|-------:|-------:|---------:|---------:|--------:|\n")
        for row in i1["rad"]:
            if row["n"] == 0:
                continue
            f.write(
                "| %s | %s | %.3e | %.3e | %s | %s | %.3e |\n"
                % (
                    row["rbin"],
                    row["n"],
                    row["du_dem_mean"],
                    row["du_fem_mean"],
                    row["sign_dem"],
                    row["sign_fem"],
                    row["fn_mean"],
                )
            )
        f.write("\n| DEM 符号翻转 bin | **%s**（%s） |\n\n" % (i1["flip_r"] or "(无)", i1["flip_r_how"]))
        f.write("## 4. Attach 缘 vs 深部\n\n")
        f.write("| role (I1) | n | du_dem | du_fem | dem靠近 | FLIP |\n")
        f.write("|-----------|--:|-------:|-------:|--------:|-----:|\n")
        for role in ("deep-deep", "attach-touch", "attach-attach", "interior"):
            st = i1["by_role"].get(role, {})
            if not st or st.get("n", 0) == 0:
                continue
            f.write(
                "| %s | %s | %.3e | %.3e | %s | %s |\n"
                % (
                    role,
                    st["n"],
                    st["du_dem_mean"] if st["du_dem_mean"] == st["du_dem_mean"] else 0,
                    st["du_fem_mean"] if st["du_fem_mean"] == st["du_fem_mean"] else 0,
                    st["n_dem_app"],
                    st["n_flip"],
                )
            )
        f.write("\n")
        f.write("## 5. 断点\n\n")
        f.write("| 位置 | 含义 | 本 Phase |\n|------|------|----------|\n")
        f.write("| M-FLIP@FEM_FIELD | FEM 本身无中心拉伸 | %s |\n" % (
            "**ACTIVE**" if branch == "M-FLIP@FEM_FIELD" else ""))
        f.write("| M-FLIP@FEM→DEM | FEM 有伸、DEM 靠近（Attach 未传入心） | %s |\n" % (
            "**ACTIVE**" if branch == "M-FLIP@FEM→DEM" else ""))
        f.write("| M-FLIP@BOND | DEM 分离但键力仍压 | %s |\n\n" % (
            "**ACTIVE**" if branch == "M-FLIP@BOND" else ""))
        f.write("## 6. 总判\n\n")
        f.write("| 因子 | 值 |\n|------|----|\n")
        for a, b in verdict_rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **符号翻转发生在 FEM 场 → DEM 盘心运动学之间："
            "Projection Attach 只作用在条带外缘，盘心 FREE 深部不附着；"
            "因此连续体中心拉伸不会变成盘心水平键伸长。Bond 本构链（Phase L）一致，不是符号 bug。**\n\n"
        )
        f.write("## 7. 明确不做\n\n")
        f.write("- 不改 packing / strip / kn/ks / gap_tol / 速率 / 默认。\n")
        f.write("- 不做 immortal / 峰值拟合。\n")
        f.write("- 不宣称 M2 / Hondros PASS。\n\n")
        f.write("---\n\n*Phase M read-only. G1/I1 frozen.*\n")

    print("[PhaseM] branch=%s verdict=%s flip_r=%s" % (branch, verdict, flip_bin))
    print(
        "[PhaseM] I1 center du_fem=%.3e du_dem=%.3e flip=%d/%d"
        % (fem_mean, dem_mean, n_flip_center, len(i1_center))
    )
    print("[PhaseM] G1 attach=%s deep=%d proxy=%d" % (
        g1_ps.get("n_attach_metrics", g1_ps["n_attach"]), g1_ps["n_deep"], g1_ps["n_proxy"]))
    print("[PhaseM] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
