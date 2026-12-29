# -*- coding: utf-8 -*-
"""Prepare XIN=13.5 mm widened-DEM Brazil candidate inp (no FemDem run).

Keeps original central particles in exact order; adds wing particles only.
Does not overwrite original 15 MPa inp/out.
"""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import (  # noqa: E402
    cell_pairs,
    generate_strip,
    measure_overlap,
)

ORIG_INP = ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa.inp"
OUT_DIR = ROOT / "scans" / "xin135_prep"
GEO_DIR = OUT_DIR / "geo"
FIG_DIR = OUT_DIR / "figures"
NOTES = OUT_DIR / "audit"
PACK_DIR = OUT_DIR / "pack"

RD = 0.0255
T = 0.026
XIN_OLD = 0.00975
XIN_NEW = 0.0135
Y_PLATE = 0.02475
Y_PLATE_NEW = RD
DY_PLATE = Y_PLATE_NEW - Y_PLATE
PW = 0.012  # platen half-width
PHI = 0.62
SEED_WING = 20261029
LC = 0.0025


def ensure_dirs():
    for d in (OUT_DIR, GEO_DIR, FIG_DIR, NOTES, PACK_DIR):
        d.mkdir(parents=True, exist_ok=True)


def write_geo(path: Path, xin: float):
    ytop = math.sqrt(RD * RD - xin * xin)
    xc = math.sqrt(RD * RD - Y_PLATE * Y_PLATE)
    plate_h = 0.010
    txt = f"""// Brazil vstrip widened DEM: xin={xin*1e3:.2f} mm (candidate)
// Platen half-width {PW*1e3:.1f} mm; plate face then shifted to ±Rd in assembly
SetFactory("Built-in");

Rd = {RD};
t = {T};
lc = {LC};
xin = {xin};
ytop = Sqrt(Rd * Rd - xin * xin);
pw = {PW};
plate_h = {plate_h};
ypl = {Y_PLATE};
xc = Sqrt(Rd * Rd - ypl * ypl);

Point(1) = {{0, 0, 0, lc}};
Point(2) = {{Rd, 0, 0, lc}};
Point(4) = {{-Rd, 0, 0, lc}};
Point(6) = {{xin, ytop, 0, lc}};
Point(7) = {{xin, -ytop, 0, lc}};
Point(8) = {{-xin, ytop, 0, lc}};
Point(9) = {{-xin, -ytop, 0, lc}};
Point(20) = {{xc, ypl, 0, lc}};
Point(21) = {{-xc, ypl, 0, lc}};
Point(22) = {{xc, -ypl, 0, lc}};
Point(23) = {{-xc, -ypl, 0, lc}};

Line(1) = {{6, 7}};
Circle(2) = {{7, 1, 22}};
Line(3) = {{22, 23}};
Circle(4) = {{23, 1, 9}};
Line(5) = {{9, 8}};
Circle(6) = {{8, 1, 21}};
Line(7) = {{21, 20}};
Circle(8) = {{20, 1, 6}};
Line Loop(1) = {{1, 2, 3, 4, 5, 6, 7, 8}};

Circle(13) = {{6, 1, 2}};
Circle(14) = {{2, 1, 7}};
Line Loop(2) = {{13, 14, -1}};

Circle(11) = {{9, 1, 4}};
Circle(12) = {{4, 1, 8}};
Line Loop(3) = {{-5, 11, 12}};

Plane Surface(1) = {{1}};
Plane Surface(2) = {{2}};
Plane Surface(3) = {{3}};

outD[] = Extrude {{0, 0, t}} {{ Surface{{1}}; }};
outR[] = Extrude {{0, 0, t}} {{ Surface{{2}}; }};
outL[] = Extrude {{0, 0, t}} {{ Surface{{3}}; }};

Point(1000) = {{-pw, ypl, 0, lc}};
Point(1001) = {{ pw, ypl, 0, lc}};
Point(1002) = {{ pw, ypl + plate_h, 0, lc}};
Point(1003) = {{-pw, ypl + plate_h, 0, lc}};
Line(1000) = {{1000, 1001}};
Line(1001) = {{1001, 1002}};
Line(1002) = {{1002, 1003}};
Line(1003) = {{1003, 1000}};
Line Loop(1000) = {{1000, 1001, 1002, 1003}};
Plane Surface(1000) = {{1000}};
outU[] = Extrude {{0, 0, t}} {{ Surface{{1000}}; }};

Point(1100) = {{-pw, -(ypl + plate_h), 0, lc}};
Point(1101) = {{ pw, -(ypl + plate_h), 0, lc}};
Point(1102) = {{ pw, -ypl, 0, lc}};
Point(1103) = {{-pw, -ypl, 0, lc}};
Line(1100) = {{1100, 1101}};
Line(1101) = {{1101, 1102}};
Line(1102) = {{1102, 1103}};
Line(1103) = {{1103, 1100}};
Line Loop(1100) = {{1100, 1101, 1102, 1103}};
Plane Surface(1100) = {{1100}};
outB[] = Extrude {{0, 0, t}} {{ Surface{{1100}}; }};

Physical Volume("dem_strip", 1) = {{outD[1]}};
Physical Volume("fem_right", 2) = {{outR[1]}};
Physical Volume("fem_left", 3) = {{outL[1]}};
Physical Volume("plate_bot", 4) = {{outB[1]}};
Physical Volume("plate_top", 5) = {{outU[1]}};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
"""
    path.write_text(txt, encoding="utf-8")
    return dict(xin=xin, ytop=ytop, xc=xc)


def run_gmsh(geo: Path, msh: Path):
    import gmsh as gmsh_api

    gmsh_api.initialize()
    try:
        gmsh_api.option.setNumber("General.Terminal", 1)
        gmsh_api.open(str(geo))
        gmsh_api.model.mesh.generate(3)
        gmsh_api.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh_api.write(str(msh))
    finally:
        gmsh_api.finalize()


def msh_to_inp(msh: Path, mesh_inp: Path):
    py = sys.executable
    script = ROOT / "tools" / "msh2_to_femdem_inp.py"
    subprocess.run([py, str(script), str(msh), "-o", str(mesh_inp)], check=True)


def drop_block(lines, prefix):
    idxs = [k for k, L in enumerate(lines) if L.startswith(prefix)]
    for i in reversed(idxs):
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]


def read_nset(lines, name):
    ids = set()
    key = f"NSET={name}"
    for k, L in enumerate(lines):
        if L.startswith("*NSET") and key in L.replace(" ", ""):
            j = k + 1
            while j < len(lines) and not lines[j].startswith("*"):
                for t in lines[j].replace(",", " ").split():
                    if t.strip():
                        ids.add(int(t))
                j += 1
            break
    return ids


def shift_plate_nodes(lines, dy):
    top = read_nset(lines, "plate_top")
    bot = read_nset(lines, "plate_bot")
    out = list(lines)
    i = 0
    while i < len(out):
        if out[i].startswith("*NODE"):
            i += 1
            while i < len(out) and not out[i].startswith("*"):
                parts = [p.strip() for p in out[i].split(",")]
                if len(parts) >= 4 and parts[0]:
                    nid = int(float(parts[0]))
                    y = float(parts[2])
                    if nid in top:
                        parts[2] = f"{y + dy:.12g}"
                        out[i] = ", ".join(parts)
                    elif nid in bot:
                        parts[2] = f"{y - dy:.12g}"
                        out[i] = ", ".join(parts)
                i += 1
            continue
        i += 1
    return out


def parse_particles_from_inp(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, L in enumerate(lines) if L.startswith("*ParticleElement"))
    rows = []
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",")]
        if len(a) >= 4:
            rows.append([float(a[0]), float(a[1]), float(a[2]), float(a[3])] + a[4:])
        j += 1
    P = np.asarray([[r[0], r[1], r[2]] for r in rows], float)
    R = np.asarray([r[3] for r in rows], float)
    return P, R, rows, lines


def extract_keyword_tail(orig_lines):
    """From *GravitAcc (or *Material=) through End, but without ParticleElement block."""
    # Prefer from *GravitAcc if present (after particles); else from first *Material=
    try:
        i0 = next(k for k, L in enumerate(orig_lines) if L.startswith("*GravitAcc"))
    except StopIteration:
        i0 = next(k for k, L in enumerate(orig_lines) if L.startswith("*Material="))
    # If starting at GravitAcc, still need materials which are BEFORE particles.
    # So take materials from *Material=fem_left through *MaterialParticle inclusive,
    # then GravitAcc..End, and we insert ParticleElement between.
    i_mat = next(k for k, L in enumerate(orig_lines) if L.startswith("*Material=fem_left"))
    i_pe = next(k for k, L in enumerate(orig_lines) if L.startswith("*ParticleElement"))
    # material block ends at line before *ParticleElement (include MaterialParticle)
    mat_block = orig_lines[i_mat:i_pe]
    # skip any trailing blank in mat
    while mat_block and mat_block[-1].strip() == "":
        mat_block.pop()
    # after particles: GravitAcc to end
    i_g = next(k for k, L in enumerate(orig_lines) if L.startswith("*GravitAcc"))
    tail = orig_lines[i_g:]
    return mat_block, tail


def disk_strip_volume(x_lock, rad_lim, zlo, zhi, n=2_000_000, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.uniform(-x_lock, x_lock, n)
    y = rng.uniform(-rad_lim, rad_lim, n)
    frac = float(np.mean((x * x + y * y) <= rad_lim * rad_lim))
    return frac * (2.0 * x_lock) * (2.0 * rad_lim) * (zhi - zlo)


def gen_wing_particles(r, x_lock_old, x_lock_new, rad_lim, zlo, zhi, P_old):
    """Generate pack in full new strip, keep only centers with |x|>x_lock_old and no overlap with old."""
    v_new = disk_strip_volume(x_lock_new, rad_lim, zlo, zhi)
    v_old = disk_strip_volume(x_lock_old, rad_lim, zlo, zhi)
    vs = (4.0 / 3.0) * math.pi * r**3
    n_full = int(round(PHI * v_new / vs))
    n_wing_target = max(64, int(round(PHI * (v_new - v_old) / vs * 1.15)))
    print(f"  full N~{n_full}, wing target~{n_wing_target}, generating new-domain pack...", flush=True)
    xyz = PACK_DIR / "pack_xin135_full.xyz"
    js = PACK_DIR / "pack_xin135_full.json"
    if xyz.is_file() and js.is_file():
        pos = np.loadtxt(xyz)
        meta = json.loads(js.read_text(encoding="utf-8"))
        r_ach = float(meta["r_achieved_m"])
        print(f"  [cache] full pack N={len(pos)} r_ach={r_ach}")
    else:
        pos, info = generate_strip(
            n_full,
            r,
            x_lock_new,
            rad_lim,
            rad_lim,
            zlo,
            zhi,
            seed=SEED_WING,
            stages=120,
            r0frac=0.38,
            iters=25,
            verbose=True,
            disk_strip_rim=True,
        )
        r_ach = float(info[0])
        meta = dict(
            N=len(pos),
            r_target_m=r,
            r_achieved_m=r_ach,
            x_lock_new=x_lock_new,
            phi_domain=float(len(pos) * vs / v_new),
        )
        np.savetxt(xyz, pos, fmt="%.9e")
        js.write_text(json.dumps(meta, indent=1), encoding="utf-8")

    r_use = float(r)  # same radius as preserved old particles

    # wing candidates: |x| > x_lock_old (outside old center-lock)
    wing = pos[np.abs(pos[:, 0]) > x_lock_old + 1e-9].copy()
    print(f"  wing candidates before overlap filter: {len(wing)}")

    # reject overlap with old: d < 2*r_use * 1.001
    thr = 2.0 * r_use * 1.001
    keep = []
    # cell list on old
    cell = thr
    buckets = {}
    for i, p in enumerate(P_old):
        key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
        buckets.setdefault(key, []).append(i)
    for p in wing:
        ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
        hit = False
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in buckets.get((ix + dx, iy + dy, iz + dz), []):
                        if np.linalg.norm(p - P_old[j]) < thr:
                            hit = True
                            break
                    if hit:
                        break
                if hit:
                    break
            if hit:
                break
        if not hit:
            # also inside new domain
            if abs(p[0]) <= x_lock_new + 1e-12 and (p[0] ** 2 + p[1] ** 2) <= rad_lim**2 + 1e-12:
                if zlo - 1e-12 <= p[2] <= zhi + 1e-12:
                    keep.append(p)
    W = np.asarray(keep, float) if keep else np.zeros((0, 3))
    # mutual overlap among wing: greedy
    if len(W):
        order = np.argsort(np.abs(W[:, 0]))  # outer first optional; use stable random
        rng = np.random.default_rng(SEED_WING)
        order = rng.permutation(len(W))
        accepted = []
        for i in order:
            p = W[i]
            ok = True
            for q in accepted:
                if np.linalg.norm(p - q) < thr:
                    ok = False
                    break
            if ok:
                accepted.append(p)
        W = np.asarray(accepted, float)
    print(f"  wing kept: {len(W)}")
    return W, r_use, meta


def contact_pairs(pos, r, tol=1.02):
    i, j = cell_pairs(pos, 2.2 * r)
    if len(i) == 0:
        return set()
    d = np.linalg.norm(pos[i] - pos[j], axis=1)
    m = d < 2.0 * r * tol
    return {(int(a), int(b)) if a < b else (int(b), int(a)) for a, b in zip(i[m], j[m])}


def fmt(x):
    return f"{x:.10g}"


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r.keys())
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def parse_nodes_els(mesh_lines):
    nodes = {}
    i = 0
    while i < len(mesh_lines):
        if mesh_lines[i].startswith("*NODE"):
            i += 1
            while i < len(mesh_lines) and not mesh_lines[i].startswith("*"):
                a = [x.strip() for x in mesh_lines[i].split(",")]
                if len(a) >= 4 and a[0]:
                    nodes[int(float(a[0]))] = np.array([float(a[1]), float(a[2]), float(a[3])])
                i += 1
            continue
        i += 1
    return nodes


def main():
    ensure_dirs()
    assert ORIG_INP.is_file(), ORIG_INP

    P_old, R_old, old_rows, orig_lines = parse_particles_from_inp(ORIG_INP)
    r = float(np.median(R_old))
    x_lock_old = XIN_OLD - r
    x_lock_new = XIN_NEW - r
    rad_lim = RD - r
    zlo, zhi = r, T - r
    print(f"old N={len(P_old)} r={r*1e3:.4f}mm x_lock_old={x_lock_old*1e3:.4f} x_lock_new={x_lock_new*1e3:.4f}")

    # --- mesh ---
    geo = GEO_DIR / "brazil_vstrip_xin135.geo"
    msh = GEO_DIR / "brazil_vstrip_xin135.msh"
    mesh_inp = GEO_DIR / "brazil_vstrip_xin135_mesh.inp"
    gmeta = write_geo(geo, XIN_NEW)
    print("gmsh...", flush=True)
    run_gmsh(geo, msh)
    msh_to_inp(msh, mesh_inp)
    mesh_lines = mesh_inp.read_text(encoding="utf-8").splitlines()
    mesh_lines = shift_plate_nodes(mesh_lines, DY_PLATE)
    drop_block(mesh_lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(mesh_lines, "*ELSET,ELSET=dem_strip")
    drop_block(mesh_lines, "*NSET,NSET=dem_strip")

    # --- wing particles ---
    W, r_use, pack_meta = gen_wing_particles(r, x_lock_old, x_lock_new, rad_lim, zlo, zhi, P_old)
    # force same r as old
    r_use = r

    # left/right counts
    nL = int(np.sum(W[:, 0] < 0)) if len(W) else 0
    nR = int(np.sum(W[:, 0] > 0)) if len(W) else 0

    # combined: old first (exact order), then wings sorted by x for stability of new only
    if len(W):
        o = np.argsort(W[:, 0] * 1e6 + W[:, 1] * 1e3 + W[:, 2], kind="stable")
        W = W[o]
    P_new = np.vstack([P_old, W]) if len(W) else P_old.copy()

    # old subset identity
    max_old_err = float(np.max(np.abs(P_new[: len(P_old)] - P_old)))

    # contact pair proxy (old-old)
    pairs_old = contact_pairs(P_old, r)
    pairs_new_oldsub = contact_pairs(P_new[: len(P_old)], r)
    pairs_all = contact_pairs(P_new, r)
    pairs_new_only = {(a, b) for a, b in pairs_all if a >= len(P_old) or b >= len(P_old)}

    # --- assemble inp ---
    mat_block, tail = extract_keyword_tail(orig_lines)
    # Ensure MaterialParticle dx unchanged from orig (already in mat_block)
    out_inp = OUT_DIR / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135.inp"
    header = [
        f"// CANDIDATE xin={XIN_NEW*1e3:.2f}mm widened DEM — NOT run yet",
        f"// Base: {ORIG_INP.name}; keep old N={len(P_old)} particles exact order; add wing N={len(W)}",
        f"// sig_t/tau_s/vy/dt/contact unchanged from 15 MPa scan inp",
        f"// Plate face shifted dy={DY_PLATE*1e3:.2f}mm to ±Rd; platen half-width={PW*1e3:.1f}mm",
        "// Geometry coverage OK ≠ proven runtime contact-only-DEM (no contact export)",
    ]
    with out_inp.open("w", encoding="utf-8", newline="\n") as f:
        for h in header:
            f.write(h + "\n")
        for L in mesh_lines:
            if L.startswith("// Auto-generated"):
                continue
            f.write(L + "\n")
        f.write("\n")
        for L in mat_block:
            f.write(L + "\n")
        f.write("*ParticleElement\n")
        # old rows exact text where possible
        for row in old_rows:
            # rewrite with same numbers
            f.write(
                f"{fmt(row[0])},{fmt(row[1])},{fmt(row[2])},{fmt(float(row[3]))},"
                + ",".join(str(x) for x in row[4:])
                + "\n"
            )
        for p in W:
            f.write(f"{fmt(p[0])},{fmt(p[1])},{fmt(p[2])},{fmt(r)},0,0,0,0,0,-9,\n")
        f.write("\n")
        for L in tail:
            f.write(L + "\n")

    # --- geometry checks ---
    nodes = parse_nodes_els(mesh_lines)
    femL = read_nset(mesh_lines, "fem_left")
    femR = read_nset(mesh_lines, "fem_right")
    top = read_nset(mesh_lines, "plate_top")
    bot = read_nset(mesh_lines, "plate_bot")
    fem_pts = np.array([nodes[i] for i in list(femL | femR) if i in nodes])
    plate_pts = np.array([nodes[i] for i in list(top | bot) if i in nodes])

    # FEM should be outside platen x: |x| >= XIN_NEW > PW
    fem_under_platen = int(np.sum(np.abs(fem_pts[:, 0]) <= PW + 1e-9)) if len(fem_pts) else -1
    fem_xmin = float(np.min(np.abs(fem_pts[:, 0]))) if len(fem_pts) else None
    dem_surf_xmax = float(np.max(np.abs(P_new[:, 0]) + r))
    # gap / overlap DEM surface vs FEM
    # min FEM |x| should be ~ XIN_NEW; max DEM surface should be <= XIN_NEW
    gap_iface = float(XIN_NEW - dem_surf_xmax)

    checks = dict(
        XIN_old_mm=XIN_OLD * 1e3,
        XIN_new_mm=XIN_NEW * 1e3,
        platen_halfwidth_mm=PW * 1e3,
        margin_XIN_minus_PW_mm=(XIN_NEW - PW) * 1e3,
        ytop_new_mm=gmeta["ytop"] * 1e3,
        fem_min_abs_x_mm=fem_xmin * 1e3 if fem_xmin is not None else None,
        fem_nodes_with_absx_le_PW=fem_under_platen,
        dem_surface_max_abs_x_mm=dem_surf_xmax * 1e3,
        iface_gap_XIN_minus_dem_surface_mm=gap_iface * 1e3,
        platen_x_inside_DEM_surface=dem_surf_xmax >= PW - 1e-6,
        old_particles_preserved_max_err=max_old_err,
        n_old=len(P_old),
        n_wing=len(W),
        n_total=len(P_new),
        n_wing_left=nL,
        n_wing_right=nR,
        n_old_old_contact_pairs=len(pairs_old),
        n_old_old_pairs_after=len(pairs_new_oldsub),
        old_old_pairs_identical=pairs_old == pairs_new_oldsub,
        n_new_involving_pairs=len(pairs_new_only),
        n_all_contact_pairs_proxy=len(pairs_all),
        note_bonds="Bonds are solver-generated at runtime; pair counts are geometric contact proxies (d<2r*1.02).",
        note_contact_export="Geometry coverage ≠ proven runtime platen-only-DEM contact.",
    )
    write_csv(NOTES / "geometry_coverage_check.csv", [checks])

    # material/loading audit: compare key lines
    def grab(lines, prefix):
        for k, L in enumerate(lines):
            if L.startswith(prefix):
                return L, lines[k + 1] if k + 1 < len(lines) else ""
        return "", ""

    new_lines = out_inp.read_text(encoding="utf-8").splitlines()
    audit_keys = [
        "*MaterialParticle",
        "*CalulationType",
        "*DectionContactForce",
        "*ContactDetectionAlgorithm",
        "*FullContact",
        "*TimeStepSize",
        "*FixBoundary=plate_top",
        "*step",
    ]
    diff_rows = []
    for key in audit_keys:
        o0, o1 = grab(orig_lines, key)
        n0, n1 = grab(new_lines, key)
        # for FixBoundary plate_top velocity line is the one starting 2,
        if key == "*FixBoundary=plate_top":
            # find velocity row
            def vel(lines):
                for k, L in enumerate(lines):
                    if L.startswith("*FixBoundary=plate_top") and k + 1 < len(lines) and lines[k + 1].startswith("2,"):
                        return lines[k + 1]
                return ""
            o1, n1 = vel(orig_lines), vel(new_lines)
        diff_rows.append(
            dict(
                key=key,
                old=o1 if key != "*step" else o0,
                new=n1 if key != "*step" else n0,
                same=(o1 == n1) if key != "*step" else (o0 == n0),
            )
        )
    # also sig_t from MaterialParticle
    mp_old = grab(orig_lines, "*MaterialParticle")[1]
    mp_new = grab(new_lines, "*MaterialParticle")[1]
    diff_rows.append(dict(key="MaterialParticle_full", old=mp_old, new=mp_new, same=mp_old == mp_new))
    write_csv(NOTES / "inp_keyword_diff_audit.csv", diff_rows)

    count_rows = [
        dict(item="particles_old", value=len(P_old)),
        dict(item="particles_wing_added", value=len(W)),
        dict(item="particles_total_new", value=len(P_new)),
        dict(item="contact_pairs_old_old_proxy", value=len(pairs_old)),
        dict(item="contact_pairs_old_old_after_proxy", value=len(pairs_new_oldsub)),
        dict(item="contact_pairs_new_involving_proxy", value=len(pairs_new_only)),
        dict(item="fem_left_nodes", value=len(femL)),
        dict(item="fem_right_nodes", value=len(femR)),
        dict(item="plate_top_nodes", value=len(top)),
        dict(item="plate_bot_nodes", value=len(bot)),
    ]
    write_csv(NOTES / "counts_compare.csv", count_rows)

    summary = [
        dict(
            item="XIN_choice",
            answer=f"XIN_new=13.5mm; platen half=12mm; margin=1.5mm (~1.5*d with d≈1mm)",
        ),
        dict(
            item="old_core_preserved",
            answer=f"old N={len(P_old)} coords max_err={max_old_err:.3e}; old-old contact pairs identical={pairs_old==pairs_new_oldsub}",
        ),
        dict(
            item="wing_added",
            answer=f"n_wing={len(W)} (L={nL}, R={nR}); new-involving contact pairs proxy={len(pairs_new_only)}",
        ),
        dict(
            item="fem_vs_platen",
            answer=f"fem_min_|x|={fem_xmin*1e3:.3f}mm; nodes under |x|<=PW: {fem_under_platen}; dem_surf_max_|x|={dem_surf_xmax*1e3:.3f}mm",
        ),
        dict(
            item="limitation",
            answer="No contact-pair/force export: cannot prove runtime platen contacts only DEM; geometry only removes direct FEM-under-platen possibility.",
        ),
        dict(item="out_inp", answer=str(out_inp)),
        dict(item="femdem_started", answer="NO"),
    ]
    write_csv(NOTES / "prep_short_conclusions.csv", summary, ["item", "answer"])

    # --- figures ---
    fig, ax = plt.subplots(figsize=(6.2, 6.2), dpi=140)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(RD * np.cos(th), RD * np.sin(th), "k-", lw=0.8)
    ax.axvline(XIN_OLD, color="gray", ls="--", lw=0.8, label=f"XIN_old={XIN_OLD*1e3:.2f}")
    ax.axvline(-XIN_OLD, color="gray", ls="--", lw=0.8)
    ax.axvline(XIN_NEW, color="C0", ls="-", lw=1.0, label=f"XIN_new={XIN_NEW*1e3:.2f}")
    ax.axvline(-XIN_NEW, color="C0", ls="-", lw=1.0)
    ax.axvline(PW, color="C3", ls=":", lw=1.0, label=f"platen |x|={PW*1e3:.1f}")
    ax.axvline(-PW, color="C3", ls=":", lw=1.0)
    # sample particles for plot
    rng = np.random.default_rng(0)
    idx = rng.choice(len(P_old), size=min(4000, len(P_old)), replace=False)
    ax.scatter(P_old[idx, 0], P_old[idx, 1], s=2, c="0.55", alpha=0.5, label="old DEM")
    if len(W):
        ax.scatter(W[:, 0], W[:, 1], s=3, c="C1", alpha=0.7, label="wing DEM")
    # FEM sample
    if len(fem_pts):
        ax.scatter(fem_pts[:: max(1, len(fem_pts)//800), 0], fem_pts[:: max(1, len(fem_pts)//800), 1], s=2, c="C0", alpha=0.35, label="FEM nodes")
    ax.set_aspect("equal")
    ax.set_xlim(-0.028, 0.028)
    ax.set_ylim(-0.028, 0.028)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("XIN=13.5mm candidate: old DEM + wing + new FEM")
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "xin135_overlay_old_wing_fem.png")
    plt.close(fig)

    # FEM partition extent
    fig, ax = plt.subplots(figsize=(6.0, 5.5), dpi=140)
    ax.plot(RD * np.cos(th), RD * np.sin(th), "k-", lw=0.8)
    if len(fem_pts):
        fl = np.array([nodes[i] for i in femL if i in nodes])
        fr = np.array([nodes[i] for i in femR if i in nodes])
        ax.scatter(fl[:, 0], fl[:, 1], s=2, c="C0", alpha=0.4, label="fem_left")
        ax.scatter(fr[:, 0], fr[:, 1], s=2, c="C2", alpha=0.4, label="fem_right")
    ax.axvline(XIN_NEW, color="k", ls="--", lw=0.8)
    ax.axvline(-XIN_NEW, color="k", ls="--", lw=0.8)
    ax.axvline(PW, color="C3", ls=":", lw=1.0)
    ax.axvline(-PW, color="C3", ls=":", lw=1.0)
    ax.set_aspect("equal")
    ax.set_title("New FEM partitions vs platen width")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "xin135_fem_partitions.png")
    plt.close(fig)

    # coverage bar near poles
    fig, ax = plt.subplots(figsize=(6.5, 3.6), dpi=140)
    ys = np.linspace(0.018, 0.025, 15)
    half_old, half_new, half_circ = [], [], []
    for y0 in ys:
        sel = P_old[np.abs(P_old[:, 1] - y0) < 0.0006]
        half_old.append(float(np.max(np.abs(sel[:, 0])) + r) if len(sel) else np.nan)
        sel2 = P_new[np.abs(P_new[:, 1] - y0) < 0.0006]
        half_new.append(float(np.max(np.abs(sel2[:, 0])) + r) if len(sel2) else np.nan)
        half_circ.append(float(math.sqrt(max(RD * RD - y0 * y0, 0))))
    ax.plot(ys * 1e3, np.array(half_old) * 1e3, "o-", label="old DEM surface |x|max")
    ax.plot(ys * 1e3, np.array(half_new) * 1e3, "s-", label="new DEM surface |x|max")
    ax.plot(ys * 1e3, np.array(half_circ) * 1e3, "k--", label="disk |x|")
    ax.axhline(PW * 1e3, color="C3", ls=":", label="platen half-width")
    ax.axhline(XIN_NEW * 1e3, color="C0", ls="--", label="XIN_new")
    ax.set_xlabel("y (mm)")
    ax.set_ylabel("half-width (mm)")
    ax.set_title("DEM surface coverage vs platen / XIN")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "xin135_coverage_vs_y.png")
    plt.close(fig)

    print("OUT", out_inp)
    print("checks", checks)
    print("wing L/R", nL, nR)
    print("DONE — FemDem not started")


if __name__ == "__main__":
    main()
