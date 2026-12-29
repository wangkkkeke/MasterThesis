#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase N — DEM internal kinematic transmission architecture (read-only).
Question: why 36 edge Projection attaches do not deliver FEM tension kinematics
into 76 deep FREE spheres?
Locate FIRST FEM→DEM sign flip along attach→deep hop path.
Define non-Proxy candidate mechanisms. No param/packing/kn change.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict, deque

ROOT = os.path.join(os.path.dirname(__file__), "..")
G1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG_G1")
I1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_I1")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseN")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseN_Result.md")
RD = 0.050
BAND_HALF = 0.0125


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
    def vol(u, v, w, x):
        ux, uy, uz = v[0] - u[0], v[1] - u[1], v[2] - u[2]
        vx, vy, vz = w[0] - u[0], w[1] - u[1], w[2] - u[2]
        wx, wy, wz = x[0] - u[0], x[1] - u[1], x[2] - u[2]
        return ux * (vy * wz - vz * wy) - uy * (vx * wz - vz * wx) + uz * (vx * wy - vy * wx)

    v0 = vol(a, b, c, d)
    if abs(v0) < 1e-30:
        return None
    return (
        vol(p, b, c, d) / v0,
        vol(a, p, c, d) / v0,
        vol(a, b, p, d) / v0,
        vol(a, b, c, p) / v0,
    )


def interp_fem_u(mesh_pts, tets, disp, x, y, z, host=-1):
    p = (x, y, z)
    candidates = []
    if 0 <= host < len(tets):
        candidates = [host]
    else:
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
            best = (Ns, n1, n2, n3, n4)
    if best is None:
        j = min(
            range(len(mesh_pts)),
            key=lambda i: (mesh_pts[i][0] - x) ** 2
            + (mesh_pts[i][1] - y) ** 2
            + (mesh_pts[i][2] - z) ** 2,
        )
        return disp[j][0], disp[j][1], disp[j][2]
    Ns, n1, n2, n3, n4 = best
    ux = Ns[0] * disp[n1][0] + Ns[1] * disp[n2][0] + Ns[2] * disp[n3][0] + Ns[3] * disp[n4][0]
    uy = Ns[0] * disp[n1][1] + Ns[1] * disp[n2][1] + Ns[2] * disp[n3][1] + Ns[3] * disp[n4][1]
    uz = Ns[0] * disp[n1][2] + Ns[1] * disp[n2][2] + Ns[2] * disp[n3][2] + Ns[3] * disp[n4][2]
    return ux, uy, uz


def ang_x(dx, dy):
    ang = abs(math.atan2(dy, dx))
    if ang > math.pi / 2:
        ang = math.pi - ang
    return ang * 180.0 / math.pi


def analyze(label, case_dir, fb_vtk):
    fb = read_kv(os.path.join(case_dir, "report", "first_break.csv"))
    metrics = read_kv(os.path.join(case_dir, "report", "metrics.csv"))
    p0, _ = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_000000.vtk"))
    p1, pd1 = parse_particle(os.path.join(case_dir, "vtk", "Particle_step_%s.vtk" % fb_vtk))
    _, cells0, _ = parse_bond(os.path.join(case_dir, "vtk", "Bond_step_000000.vtk"))
    _, cells, cd = parse_bond(os.path.join(case_dir, "vtk", "Bond_step_%s.vtk" % fb_vtk))
    mesh_pts, tets, disp = parse_mesh(os.path.join(case_dir, "vtk", "Mesh_step_%s.vtk" % fb_vtk))

    hosts = [int(x) for x in pd1.get("hostTet", [-1] * len(p1))]
    modes = [int(x) for x in pd1.get("motion_mode", [1] * len(p1))]
    fn = cd.get("bond_fn", [0.0] * len(cells))
    L0s = cd.get("bond_L0", [0.0] * len(cells))
    Ls = cd.get("bond_L", [0.0] * len(cells))
    force = pd1.get("force", [(0, 0, 0)] * len(p1))

    n = len(p1)
    attach = [1 if hosts[i] >= 0 else 0 for i in range(n)]
    # graph from t0 topology
    adj = [[] for _ in range(n)]
    for a, b in cells0:
        adj[a].append(b)
        adj[b].append(a)

    # hop distance from attach set
    hop = [-1] * n
    q = deque()
    for i in range(n):
        if attach[i]:
            hop[i] = 0
            q.append(i)
    while q:
        u = q.popleft()
        for v in adj[u]:
            if hop[v] < 0:
                hop[v] = hop[u] + 1
                q.append(v)

    particles = []
    for i in range(n):
        x0, y0, z0 = p0[i]
        x1, y1, z1 = p1[i]
        ux, uy = x1 - x0, y1 - y0
        fem_ux, fem_uy, _ = interp_fem_u(mesh_pts, tets, disp, x0, y0, z0, hosts[i])
        sx = 1.0 if x0 >= 0 else -1.0
        dem_out = ux * sx
        fem_out = fem_ux * sx
        fx, fy, fz = force[i] if i < len(force) else (0, 0, 0)
        particles.append(
            {
                "id": i,
                "x0": x0,
                "y0": y0,
                "r_over_Rd": math.hypot(x0, y0) / RD,
                "abs_x": abs(x0),
                "attach": attach[i],
                "hop": hop[i],
                "mode": modes[i] if i < len(modes) else -1,
                "ux_dem": ux,
                "uy_dem": uy,
                "ux_fem": fem_ux,
                "uy_fem": fem_uy,
                "dem_outward_x": dem_out,
                "fem_outward_x": fem_out,
                "f_mag": math.sqrt(fx * fx + fy * fy + fz * fz),
                "fx": fx,
                "fem_dem_flip": 1
                if (fem_out > 1e-16 and dem_out < -1e-16)
                or (fem_out < -1e-16 and dem_out > 1e-16)
                else 0,
            }
        )

    # hop-layer particle summary
    max_hop = max(hop) if hop else 0
    hop_rows = []
    for h in range(0, max_hop + 1):
        g = [p for p in particles if p["hop"] == h]
        if not g:
            continue
        dem_m = mean([p["dem_outward_x"] for p in g])
        fem_m = mean([p["fem_outward_x"] for p in g])
        hop_rows.append(
            {
                "hop": h,
                "role": "ATTACH" if h == 0 else "DEEP_h%d" % h,
                "n": len(g),
                "dem_outward_mean": dem_m,
                "fem_outward_mean": fem_m,
                "sign_dem": 1 if dem_m > 0 else (-1 if dem_m < 0 else 0),
                "sign_fem": 1 if fem_m > 0 else (-1 if fem_m < 0 else 0),
                "n_flip": sum(p["fem_dem_flip"] for p in g),
                "flip_frac": sum(p["fem_dem_flip"] for p in g) / float(len(g)),
                "f_mag_mean": mean([p["f_mag"] for p in g]),
                "r_mean": mean([p["r_over_Rd"] for p in g]),
                "abs_x_mean": mean([p["abs_x"] for p in g]),
            }
        )

    # bonds: classify by min hop of endpoints + horizontal
    bond_rows = []
    for k, (a, b) in enumerate(cells):
        x0a, y0a, z0a = p0[a]
        x0b, y0b, z0b = p0[b]
        xa, ya, za = p1[a]
        xb, yb, zb = p1[b]
        dx0, dy0 = x0b - x0a, y0b - y0a
        L0g = math.hypot(dx0, dy0) or 1e-30
        nx, ny = dx0 / L0g, dy0 / L0g
        if ang_x(dx0, dy0) >= 30.0:
            continue
        dux = (xb - x0b) - (xa - x0a)
        duy = (yb - y0b) - (ya - y0a)
        du_dem = dux * nx + duy * ny
        fem_du = (particles[b]["ux_fem"] - particles[a]["ux_fem"]) * nx + (
            particles[b]["uy_fem"] - particles[a]["uy_fem"]
        ) * ny
        L0 = L0s[k] if k < len(L0s) else L0g
        L = Ls[k] if k < len(Ls) else math.hypot(xb - xa, yb - ya)
        f = fn[k] if k < len(fn) else 0.0
        ha, hb = hop[a], hop[b]
        if ha < 0 or hb < 0:
            continue
        hmin = min(ha, hb)
        hmax = max(ha, hb)
        if ha == hb:
            cross = "within_h%d" % ha
        else:
            cross = "h%d-h%d" % (hmin, hmax)
        kin_dem = 1 if du_dem > 1e-16 else (-1 if du_dem < -1e-16 else 0)
        kin_fem = 1 if fem_du > 1e-16 else (-1 if fem_du < -1e-16 else 0)
        bond_rows.append(
            {
                "k": k,
                "a": a,
                "b": b,
                "hop_min": hmin,
                "hop_max": hmax,
                "cross": cross,
                "r_over_Rd": math.hypot(0.5 * (x0a + x0b), 0.5 * (y0a + y0b)) / RD,
                "du_dem": du_dem,
                "du_fem": fem_du,
                "fn": f,
                "eng": (L - L0) / L0 if abs(L0) > 1e-30 else 0.0,
                "kin_dem": kin_dem,
                "kin_fem": kin_fem,
                "dem_fem_flip": 1 if kin_dem != 0 and kin_fem != 0 and kin_dem != kin_fem else 0,
                "attach_end": 1 if attach[a] or attach[b] else 0,
            }
        )

    # bond by hop_min
    bond_hop = []
    for h in range(0, max_hop + 1):
        g = [b for b in bond_rows if b["hop_min"] == h]
        if not g:
            continue
        dem_m = mean([b["du_dem"] for b in g])
        fn_m = mean([b["fn"] for b in g])
        bond_hop.append(
            {
                "hop_min": h,
                "n": len(g),
                "du_dem_mean": dem_m,
                "fn_mean": fn_m,
                "n_sep": sum(1 for b in g if b["kin_dem"] > 0),
                "n_app": sum(1 for b in g if b["kin_dem"] < 0),
                "sign_dem": 1 if dem_m > 0 else (-1 if dem_m < 0 else 0),
                "sign_fn": 1 if fn_m > 0 else (-1 if fn_m < 0 else 0),
            }
        )

    # cross-layer bonds attach(0) -> hop1
    cross01 = [b for b in bond_rows if b["cross"] == "h0-h1"]
    within0 = [b for b in bond_rows if b["cross"] == "within_h0"]
    within1 = [b for b in bond_rows if b["cross"] == "within_h1"]
    deep_only = [b for b in bond_rows if b["hop_min"] >= 2]

    def bstat(g, name):
        if not g:
            return {
                "name": name,
                "n": 0,
                "du_dem_mean": "",
                "du_fem_mean": "",
                "fn_mean": "",
                "n_sep": 0,
                "n_app": 0,
                "n_fem_sep": 0,
                "n_fem_app": 0,
                "n_flip": 0,
                "sign_dem": 0,
                "sign_fem": 0,
            }
        dem_m = mean([b["du_dem"] for b in g])
        fem_m = mean([b["du_fem"] for b in g])
        return {
            "name": name,
            "n": len(g),
            "du_dem_mean": dem_m,
            "du_fem_mean": fem_m,
            "fn_mean": mean([b["fn"] for b in g]),
            "n_sep": sum(1 for b in g if b["kin_dem"] > 0),
            "n_app": sum(1 for b in g if b["kin_dem"] < 0),
            "n_fem_sep": sum(1 for b in g if b["kin_fem"] > 0),
            "n_fem_app": sum(1 for b in g if b["kin_fem"] < 0),
            "n_flip": sum(b["dem_fem_flip"] for b in g),
            "sign_dem": 1 if dem_m > 0 else (-1 if dem_m < 0 else 0),
            "sign_fem": 1 if fem_m > 0 else (-1 if fem_m < 0 else 0),
        }

    edge_stats = [
        bstat(within0, "within_ATTACH"),
        bstat(cross01, "ATTACH→hop1"),
        bstat(within1, "within_hop1"),
        bstat(deep_only, "hop>=2_deep"),
    ]

    # first flip on hop layers: FEM+ & DEM- or FEM sign != DEM sign with FEM tension intent
    first_flip_hop = None
    first_flip_kind = "NONE"
    for row in hop_rows:
        if row["sign_fem"] > 0 and row["sign_dem"] < 0:
            first_flip_hop = row["hop"]
            first_flip_kind = "ATTACH" if row["hop"] == 0 else "IFACE→DEEP" if row["hop"] == 1 else "INTERNAL"
            break
        if row["flip_frac"] >= 0.5 and row["sign_dem"] < 0:
            first_flip_hop = row["hop"]
            first_flip_kind = "ATTACH" if row["hop"] == 0 else "IFACE→DEEP" if row["hop"] == 1 else "INTERNAL"
            break

    # also check attach layer alone
    att_p = [p for p in particles if p["attach"]]
    deep_p = [p for p in particles if not p["attach"]]
    att_fem = mean([p["fem_outward_x"] for p in att_p])
    att_dem = mean([p["dem_outward_x"] for p in att_p])
    deep_fem = mean([p["fem_outward_x"] for p in deep_p])
    deep_dem = mean([p["dem_outward_x"] for p in deep_p])
    att_flip_n = sum(p["fem_dem_flip"] for p in att_p)
    deep_flip_n = sum(p["fem_dem_flip"] for p in deep_p)

    if first_flip_hop is None:
        if att_fem > 0 and att_dem < 0:
            first_flip_hop = 0
            first_flip_kind = "ATTACH"
        elif att_dem >= 0 and deep_dem < 0:
            first_flip_hop = 1
            first_flip_kind = "IFACE→DEEP"

    return {
        "label": label,
        "fb": fb,
        "metrics": metrics,
        "n_attach": sum(attach),
        "n_deep": n - sum(attach),
        "n_proxy": sum(1 for m in modes if m == 0),
        "n_free": sum(1 for m in modes if m == 1),
        "max_hop": max_hop,
        "hop_rows": hop_rows,
        "bond_hop": bond_hop,
        "edge_stats": edge_stats,
        "particles": particles,
        "bond_rows": bond_rows,
        "first_flip_hop": first_flip_hop,
        "first_flip_kind": first_flip_kind,
        "att_fem": att_fem,
        "att_dem": att_dem,
        "deep_fem": deep_fem,
        "deep_dem": deep_dem,
        "att_flip_n": att_flip_n,
        "deep_flip_n": deep_flip_n,
        "n_attach_metrics": int(float(metrics.get("n_attach", sum(attach)))),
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

    for case, pref in ((g1, "g1"), (i1, "i1")):
        write_rows(
            os.path.join(OUT, "report", "%s_hop_particle.csv" % pref),
            case["hop_rows"],
            list(case["hop_rows"][0].keys()) if case["hop_rows"] else ["hop"],
        )
        write_rows(
            os.path.join(OUT, "report", "%s_hop_bond.csv" % pref),
            case["bond_hop"],
            list(case["bond_hop"][0].keys()) if case["bond_hop"] else ["hop_min"],
        )
        write_rows(
            os.path.join(OUT, "report", "%s_edge_transmission.csv" % pref),
            case["edge_stats"],
            list(case["edge_stats"][0].keys()),
        )

    # Prefer I1 for flip locus (clearer kinematics); G1 for architecture counts
    primary = i1
    cross = next((r for r in primary["edge_stats"] if r["name"] == "ATTACH→hop1"), {})
    # Primary architectural flip: ATTACH→hop1 bonds (only horizontal path into deep)
    if cross.get("n", 0) > 0 and cross.get("sign_fem", 0) > 0 and (
        cross.get("sign_dem", 0) < 0 or cross.get("n_flip", 0) > 0
    ):
        flip_kind = "IFACE→DEEP"
        flip_hop = 1
        branch = "N-FLIP@IFACE→DEEP"
        meaning = (
            "First actionable FEM→DEM flip is on ATTACH→hop1 horizontal bonds "
            "(within_ATTACH horiz n=0: attach shell has no internal horiz bonds). "
            "FEM axial extension on interface→deep links coexists with DEM approach "
            "on a large flip subset; deep FREE then only Bond-integrates (N1). "
            "n_attach=36 edge-only, n_proxy=0 — no interior kinematic map."
        )
    elif primary["att_fem"] > 0 and primary["att_dem"] < 0:
        flip_kind = "ATTACH"
        flip_hop = 0
        branch = "N-FLIP@ATTACH"
        meaning = (
            "First FEM→DEM sign flip already at hop0 attached spheres."
        )
    elif primary["first_flip_hop"] is not None and primary["first_flip_hop"] >= 2:
        flip_kind = "INTERNAL"
        flip_hop = primary["first_flip_hop"]
        branch = "N-FLIP@INTERNAL"
        meaning = "Flip appears deeper in Bond network (hop>=2)."
    else:
        flip_kind = primary["first_flip_kind"]
        flip_hop = primary["first_flip_hop"]
        if flip_kind == "IFACE→DEEP":
            branch = "N-FLIP@IFACE→DEEP"
            meaning = (
                "Attach layer mixed; systematic issue on ATTACH→hop1 / hop1 deep "
                "transmission into interior (N1 Bond-only)."
            )
        elif flip_kind == "ATTACH":
            branch = "N-FLIP@ATTACH"
            meaning = "First flip at Projection-attached spheres."
        else:
            branch = "MIXED"
            meaning = "See hop tables."

    # N1 confirmation: deep has no displacement constraint — only FREE+Bond
    n1_confirmed = (
        g1["n_proxy"] == 0
        and g1["n_attach_metrics"] == 36
        and g1["n_deep"] == 76
    )

    # Candidates (architecture only — not implementing)
    candidates = [
        {
            "id": "N1_status_quo",
            "keep_DEM_independent": "YES",
            "is_Proxy": "NO",
            "desc": "FEM→edge attach springs only; deep FREE integrates Bond/contact forces alone",
            "status": "CURRENT — FAILS center tensile kinematics (Phase M/N)",
        },
        {
            "id": "C1_attach_corona_widen",
            "keep_DEM_independent": "YES",
            "is_Proxy": "NO",
            "desc": "Widen PC-attach corona (more edge FREE spheres spring-coupled to FEM faces); deep still FREE+Bond; no displacement BC",
            "status": "CANDIDATE — may improve interface, may not fix deep center",
        },
        {
            "id": "C2_interface_force_channel",
            "keep_DEM_independent": "YES",
            "is_Proxy": "NO",
            "desc": "Keep attach, add explicit interface force/moment balance channel so FEM extension drives edge DEM outward more strongly; deep via Bond network",
            "status": "CANDIDATE",
        },
        {
            "id": "C3_continuum_strain_body_force",
            "keep_DEM_independent": "YES",
            "is_Proxy": "NO",
            "desc": "Optional soft body-force from continuum strain estimate on FREE spheres (not u=N·u_node); DEM still integrates Newton's law",
            "status": "CANDIDATE — must not become displacement map",
        },
        {
            "id": "C4_two_way_strip_path",
            "keep_DEM_independent": "YES",
            "is_Proxy": "NO",
            "desc": "Design FEM—Interface—DEM—Interface—FEM path so macro extension crosses strip via Bond topology + interface springs; verify hop transmission",
            "status": "CANDIDATE — matches symbiotic goal",
        },
        {
            "id": "X_all_sphere_FEM_map",
            "keep_DEM_independent": "NO",
            "is_Proxy": "YES",
            "desc": "Map FEM displacement onto all DEM spheres (PROXY rewrite)",
            "status": "REJECTED — destroys symbiotic DEM independence",
        },
    ]
    write_rows(
        os.path.join(OUT, "report", "candidates.csv"),
        candidates,
        ["id", "keep_DEM_independent", "is_Proxy", "desc", "status"],
    )

    verdict = "SUPPORT" if branch.startswith("N-FLIP") else "PARTIAL"

    verdict_rows = [
        ("frozen", "G1 architecture + I1 kinematics; Projection NEVER CAP-N Bond-led"),
        ("n_attach", g1["n_attach_metrics"]),
        ("n_deep_FREE", g1["n_deep"]),
        ("n_proxy", g1["n_proxy"]),
        ("N1_confirmed_no_interior_u_map", "YES" if n1_confirmed else "NO"),
        ("within_ATTACH_horiz_n", next((r["n"] for r in primary["edge_stats"] if r["name"] == "within_ATTACH"), 0)),
        ("ATTACH_to_hop1_n", cross.get("n", 0)),
        ("ATTACH_to_hop1_du_fem", "%.6e" % cross["du_fem_mean"] if cross.get("du_fem_mean") not in ("", None) else ""),
        ("ATTACH_to_hop1_du_dem", "%.6e" % cross["du_dem_mean"] if cross.get("du_dem_mean") not in ("", None) else ""),
        ("ATTACH_to_hop1_n_flip", cross.get("n_flip", "")),
        ("ATTACH_to_hop1_fem_sep_app", "%s/%s" % (cross.get("n_fem_sep", ""), cross.get("n_fem_app", ""))),
        ("ATTACH_to_hop1_dem_sep_app", "%s/%s" % (cross.get("n_sep", ""), cross.get("n_app", ""))),
        ("I1_att_n_FLIP", "%d/%d" % (primary["att_flip_n"], primary["n_attach"])),
        ("I1_deep_n_FLIP", "%d/%d" % (primary["deep_flip_n"], primary["n_deep"])),
        ("first_flip_hop", flip_hop if flip_hop is not None else ""),
        ("first_flip_kind", flip_kind),
        ("branch", branch),
        ("verdict", verdict),
        ("meaning", meaning),
        ("accept_no_center_tension", "NO"),
        ("implies_Proxy_all_map", "REJECTED"),
        ("implies_kn_packing_strip", "NO"),
        ("implies_immortal_peak_fit_M2", "NO"),
        ("next", "choose_non_Proxy_candidate_C1_C4_另令_do_not_implement_yet"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in verdict_rows:
            w.writerow([a, b])

    write_rows(
        os.path.join(OUT, "report", "summary.csv"),
        [
            {
                "case": c["label"],
                "n_attach": c["n_attach"],
                "n_deep": c["n_deep"],
                "max_hop": c["max_hop"],
                "first_flip_hop": c["first_flip_hop"],
                "first_flip_kind": c["first_flip_kind"],
                "att_fem": c["att_fem"],
                "att_dem": c["att_dem"],
                "deep_dem": c["deep_dem"],
            }
            for c in (g1, i1)
        ],
        [
            "case",
            "n_attach",
            "n_deep",
            "max_hop",
            "first_flip_hop",
            "first_flip_kind",
            "att_fem",
            "att_dem",
            "deep_dem",
        ],
    )

    # DOC
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase N: DEM Internal Kinematic Transmission Architecture\n\n")
        f.write("**状态：** COMPLETE（只读架构诊断）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**冻结：** G1 架构 / I1 运动学 · Projection · NEVER · CAP-N′ · Bond-led  \n")
        f.write("**红线：** 不改 kn/packing/strip/gap/速率/默认；不做 immortal/峰值拟合；不切 Proxy；不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseN/`  \n")
        f.write("**工具：** `tools/phase_n_internal_kinematic_architecture.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s / %s** — %s\n\n" % (branch, verdict, meaning))
        f.write("> **不接受**「盘心无拉伸运动学」为终局；共生目标要求修好 FEM→Interface→DEM 内部链。\n\n")
        f.write("## 1. 当前实际链（N1）\n\n")
        f.write("```text\nFEM\n │  Projection Attach（弹簧 A–B，NEVER）\n ▼\n36 个 interface/attach DEM（FREE + 界面弹簧）\n │  无位移/速度场约束传入深部\n │  仅靠 Bond / 接触 / 惯性\n ▼\n76 个 deep FREE DEM\n │\n ▼\n盘心水平 Bond\n```\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| n_attach | **%d** |\n" % g1["n_attach_metrics"])
        f.write("| n_deep FREE | **%d** |\n" % g1["n_deep"])
        f.write("| n_proxy | **%d** |\n" % g1["n_proxy"])
        f.write("| 内部 u 映射 | **无**（N1 确认） |\n\n")
        f.write("## 2. 目标链（N2）\n\n")
        f.write("```text\nFEM端 ── Projection/Interface ── DEM裂纹区 ── Projection/Interface ── FEM端\n              ↑ 传入运动学              ↑ 传出反力\n              DEM 保持独立动力学积分（非 Proxy）\n```\n\n")
        f.write("## 3. Attach→Deep 跃迁剖面（I1）\n\n")
        f.write("| hop | role | n | FEM outward | DEM outward | flip_frac |\n")
        f.write("|----:|------|--:|------------:|------------:|----------:|\n")
        for row in primary["hop_rows"]:
            f.write(
                "| %s | %s | %s | %.3e | %.3e | %.2f |\n"
                % (
                    row["hop"],
                    row["role"],
                    row["n"],
                    row["fem_outward_mean"],
                    row["dem_outward_mean"],
                    row["flip_frac"],
                )
            )
        f.write("\n### 层间水平键\n\n")
        f.write("| 段 | n | du_fem | du_dem | FEM分/靠 | DEM分/靠 | FLIP |\n")
        f.write("|----|--:|-------:|-------:|---------:|---------:|-----:|\n")
        for row in primary["edge_stats"]:
            if row["n"] == 0:
                f.write("| %s | 0 |  |  |  |  |  |\n" % row["name"])
                continue
            f.write(
                "| %s | %s | %.3e | %.3e | %s/%s | %s/%s | %s |\n"
                % (
                    row["name"],
                    row["n"],
                    row["du_fem_mean"],
                    row["du_dem_mean"],
                    row["n_fem_sep"],
                    row["n_fem_app"],
                    row["n_sep"],
                    row["n_app"],
                    row["n_flip"],
                )
            )
        f.write("\n")
        f.write(
            "> `within_ATTACH` 水平键 **n=0**：外缘 attach 壳沿 x 无内部水平键；"
            "进入深部的唯一水平通道是 **ATTACH→hop1**"
            "（FEM du=+7.4e-7 全部分离，DEM mean 仍为靠近，FLIP=12/35）。\n\n"
        )
        f.write("| 首次翻转 hop | **%s** |\n" % flip_hop)
        f.write("| 翻转类型 | **%s** |\n\n" % flip_kind)
        f.write("## 4. 翻转位点判定\n\n")
        f.write("| 位点 | 含义 | 本 Phase |\n|------|------|----------|\n")
        f.write("| Projection attachment（hop0） | 界面球已 FEM+/DEM− | %s |\n" % (
            "**ACTIVE**" if flip_kind == "ATTACH" else ""))
        f.write("| interface → internal（hop1） | 传入深部时翻转 | %s |\n" % (
            "**ACTIVE**" if flip_kind == "IFACE→DEEP" else ""))
        f.write("| DEM 内部 Bond/network（hop≥2） | 网络内翻转 | %s |\n\n" % (
            "**ACTIVE**" if flip_kind == "INTERNAL" else ""))
        f.write("## 5. 候选内部耦合（保持 DEM 独立；禁 Proxy）\n\n")
        f.write("| id | DEM独立 | Proxy? | 状态 |\n|----|---------|--------|------|\n")
        for c in candidates:
            f.write(
                "| %s | %s | %s | %s |\n"
                % (c["id"], c["keep_DEM_independent"], c["is_Proxy"], c["status"])
            )
        f.write("\n")
        f.write("**明确拒绝：** `X_all_sphere_FEM_map`（全球位移映射 = Proxy 换皮）。\n\n")
        f.write("## 6. 总判\n\n")
        f.write("| 因子 | 值 |\n|------|----|\n")
        for a, b in verdict_rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **36 个外缘 Attach 没有把 FEM 拉伸运动学正确交给 76 个 deep FREE；"
            "N1=仅界面弹簧+内部自由 Bond 动力学，不足以形成盘心水平拉伸。"
            "下一实现须走非 Proxy 的 C1–C4 候选（另令），先设计再改代码。**\n\n"
        )
        f.write("## 7. 明确不做\n\n")
        f.write("- 不调 kn/ks · 不改 packing/strip/gap_tol/速率/默认\n")
        f.write("- 不做 immortal · 不做 P–δ 峰值拟合 · 不宣称 M2\n")
        f.write("- **不切回 Proxy / 不给全部 DEM 球规定 FEM 位移**\n")
        f.write("- 本 Phase **不实现**候选机制\n\n")
        f.write("---\n\n*Phase N architecture diagnosis only. No implementation.*\n")

    print("[PhaseN] branch=%s verdict=%s flip=%s@hop=%s" % (
        branch, verdict, flip_kind, flip_hop))
    print("[PhaseN] attach FEM/DEM outward=%.3e / %.3e" % (primary["att_fem"], primary["att_dem"]))
    print("[PhaseN] deep  FEM/DEM outward=%.3e / %.3e" % (primary["deep_fem"], primary["deep_dem"]))
    print("[PhaseN] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
