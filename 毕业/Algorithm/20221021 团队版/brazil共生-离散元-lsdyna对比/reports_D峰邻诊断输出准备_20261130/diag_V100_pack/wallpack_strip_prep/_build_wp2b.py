# -*- coding: utf-8 -*-
"""
WP2-B: xin=±16.0 mm 平壁共生 + 两翼 E=2.15 GPa / pn,ps=2.0e9 / ft=10 MPa
1) gmsh 生成弓形翼+压头网格
2) LS 平壁条带堆积（同 r、同 phi_dom≈0.62）
3) 装配 240k/orf20k/ctype11 快检 INP
不改源码；不覆盖正式 D / WP1 OUT。
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import time
from collections import defaultdict

import numpy as np
from scipy.spatial import cKDTree

PREP = os.path.dirname(os.path.abspath(__file__))
WP1_DIAG = os.path.join(PREP, "D_trial_WP1_diag_orf20k_stop200k_ctype11.inp")
GEO = os.path.join(PREP, "B_D50T25_xin16_symbiotic.geo")
MSH = os.path.join(PREP, "B_D50T25_xin16_symbiotic.msh")
MESH_INP = os.path.join(PREP, "B_D50T25_xin16_continuum_mesh.inp")
POS_NPY = os.path.join(PREP, "wallpack_xin16_pos.npy")
WP2B_NAME = "D_trial_WP2B_xin16_E2p15G_wallpack_orf20k_stop240k_ctype11"
WP2B_INP = os.path.join(PREP, WP2B_NAME + ".inp")

Rd = 0.025
t = 0.025
xin = 0.016
R_DECK = 0.0007621092733
WALL_CLEARANCE = 2.0e-6
pw_plate = 0.015
plate_h = 0.003
lc = 0.0025
PHI_DOM_TARGET = 0.6201  # match WP1 / formal strip packing density


def write_geo():
    geo = f"""// WP2-B: D50xT25 symbiotic, xin=±{xin} m (outside platen half-width {pw_plate} m)
SetFactory("Built-in");
Rd = {Rd};
t = {t};
lc = {lc};
xin = {xin};
ytop = Sqrt(Rd * Rd - xin * xin);
pw = {pw_plate};
plate_h = {plate_h};
y_contact = Rd;

Point(1) = {{0, 0, 0, lc}};
Point(2) = {{Rd, 0, 0, lc}};
Point(4) = {{-Rd, 0, 0, lc}};
Point(6) = {{xin, ytop, 0, lc}};
Point(7) = {{xin, -ytop, 0, lc}};
Point(8) = {{-xin, ytop, 0, lc}};
Point(9) = {{-xin, -ytop, 0, lc}};
Point(30) = {{0, Rd, 0, lc}};
Point(31) = {{0, -Rd, 0, lc}};

Line(1) = {{6, 7}};
Circle(2) = {{7, 1, 31}};
Circle(3) = {{31, 1, 9}};
Line(5) = {{9, 8}};
Circle(6) = {{8, 1, 30}};
Circle(7) = {{30, 1, 6}};
Line Loop(1) = {{1, 2, 3, 5, 6, 7}};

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

Point(20000) = {{-pw, y_contact, 0, lc}};
Point(20001) = {{ pw, y_contact, 0, lc}};
Point(20002) = {{ pw, y_contact + plate_h, 0, lc}};
Point(20003) = {{-pw, y_contact + plate_h, 0, lc}};
Line(20000) = {{20000, 20001}};
Line(20001) = {{20001, 20002}};
Line(20002) = {{20002, 20003}};
Line(20003) = {{20003, 20000}};
Line Loop(20000) = {{20000, 20001, 20002, 20003}};
Plane Surface(20000) = {{20000}};
outU[] = Extrude {{0, 0, t}} {{ Surface{{20000}}; }};

Point(21000) = {{-pw, -(y_contact + plate_h), 0, lc}};
Point(21001) = {{ pw, -(y_contact + plate_h), 0, lc}};
Point(21002) = {{ pw, -y_contact, 0, lc}};
Point(21003) = {{-pw, -y_contact, 0, lc}};
Line(21000) = {{21000, 21001}};
Line(21001) = {{21001, 21002}};
Line(21002) = {{21002, 21003}};
Line(21003) = {{21003, 21000}};
Line Loop(21000) = {{21000, 21001, 21002, 21003}};
Plane Surface(21000) = {{21000}};
outB[] = Extrude {{0, 0, t}} {{ Surface{{21000}}; }};

Physical Volume("dem_strip", 1) = {{outD[1]}};
Physical Volume("fem_right", 2) = {{outR[1]}};
Physical Volume("fem_left", 3) = {{outL[1]}};
Physical Volume("plate_bot", 4) = {{outB[1]}};
Physical Volume("plate_top", 5) = {{outU[1]}};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
"""
    with open(GEO, "w", encoding="utf-8", newline="\n") as f:
        f.write(geo)


def run_gmsh():
    # Prefer Python gmsh API (Windows Scripts/gmsh.bat is not a real .exe for CreateProcess)
    try:
        import gmsh as gmsh_api

        gmsh_api.initialize()
        try:
            gmsh_api.open(GEO)
            gmsh_api.model.mesh.generate(3)
            gmsh_api.option.setNumber("Mesh.MshFileVersion", 2.2)
            gmsh_api.write(MSH)
        finally:
            gmsh_api.finalize()
        print("GMSH API wrote", MSH)
        return
    except Exception as e:
        print("gmsh API failed:", e)
    gmsh_py = os.path.join(
        os.path.dirname(os.__file__),
        "..",
        "Scripts",
        "gmsh",
    )
    cmd = ["python", gmsh_py, GEO, "-3", "-format", "msh2", "-o", MSH]
    print("RUN", " ".join(cmd))
    subprocess.check_call(cmd)


def parse_msh2(path):
    text = open(path, encoding="utf-8", errors="replace").read().splitlines()
    nodes = {}
    phys_names = {}
    elems_by_phys = defaultdict(list)
    i = 0
    while i < len(text):
        line = text[i].strip()
        if line == "$PhysicalNames":
            i += 1
            count = int(text[i].strip())
            i += 1
            for _ in range(count):
                parts = text[i].strip().split()
                dim, tag = int(parts[0]), int(parts[1])
                name = parts[2].strip('"')
                if dim == 3:
                    phys_names[tag] = name
                i += 1
            continue
        if line == "$Nodes":
            i += 1
            nn = int(text[i].strip())
            i += 1
            for _ in range(nn):
                parts = text[i].split()
                nodes[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]))
                i += 1
            continue
        if line == "$Elements":
            i += 1
            ne = int(text[i].strip())
            i += 1
            for _ in range(ne):
                parts = text[i].split()
                etype = int(parts[1])
                ntags = int(parts[2])
                tags = [int(parts[3 + k]) for k in range(ntags)]
                conn = [int(x) for x in parts[3 + ntags :]]
                if etype == 4 and ntags >= 1 and len(conn) == 4:
                    elems_by_phys[tags[0]].append(tuple(conn))
                i += 1
            continue
        i += 1
    return nodes, phys_names, elems_by_phys


def write_id_rows(f, ids, width=10):
    ids = list(ids)
    for k in range(0, len(ids), width):
        chunk = ids[k : k + width]
        f.write(", ".join(str(x) for x in chunk))
        f.write(",\n")


def write_continuum_mesh(path, nodes, phys_names, elems_by_phys):
    keep_tags = [tag for tag, name in sorted(phys_names.items()) if name != "dem_strip" and elems_by_phys.get(tag)]
    used = set()
    for tag in keep_tags:
        for conn in elems_by_phys[tag]:
            used.update(conn)
    old_to_new = {oid: i for i, oid in enumerate(sorted(used), start=1)}
    elset_counts = {}
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("// WP2-B continuum mesh (dem_strip omitted)\n")
        f.write(f"// geo={os.path.basename(GEO)} Rd={Rd} t={t} xin={xin} pw={pw_plate} plate_h={plate_h}\n")
        f.write("*NODE\n")
        for oid in sorted(used):
            x, y, z = nodes[oid]
            f.write(f"{old_to_new[oid]}, {x:.12g}, {y:.12g}, {z:.12g}\n")
        eid = 1
        elsets = {}
        nsets = {}
        for tag in keep_tags:
            name = phys_names[tag]
            f.write(f"*ELEMENT, type=C3D4, ELSET={name}\n")
            ids, nids = [], set()
            for conn in elems_by_phys[tag]:
                c = [old_to_new[c0] for c0 in conn]
                f.write(f"{eid}, {c[0]}, {c[1]}, {c[2]}, {c[3]}\n")
                ids.append(eid)
                nids.update(c)
                eid += 1
            elsets[name] = ids
            nsets[name] = nids
            elset_counts[name] = len(ids)
        for name, ids in elsets.items():
            f.write(f"*ELSET,ELSET={name}\n")
            write_id_rows(f, ids)
        for name, nids in nsets.items():
            f.write(f"*NSET,NSET={name}\n")
            write_id_rows(f, sorted(nids))
    return elset_counts


def center_domain_volume():
    """Volume available to particle centers: |x|<=X_LIM ∩ disk rho<=RC_LIM × z-span."""
    rc = Rd - R_DECK
    xlim = xin - R_DECK - WALL_CLEARANCE
    # area of |x|<=xlim ∩ circle(rc)
    # 2 * integral_0^xlim sqrt(rc^2-x^2) dx = xlim*sqrt(rc^2-xlim^2) + rc^2*asin(xlim/rc)
    s = math.sqrt(rc * rc - xlim * xlim)
    area = 2.0 * (xlim * s + rc * rc * math.asin(xlim / rc))
    zspan = (t - R_DECK) - R_DECK
    return area * zspan


def target_n_particles():
    v_sph = (4.0 / 3.0) * math.pi * R_DECK**3
    n = int(round(PHI_DOM_TARGET * center_domain_volume() / v_sph))
    return n


def project_bounds(pos, xlim, rc_lim, zlo, zhi):
    pos[:, 0] = np.clip(pos[:, 0], -xlim, xlim)
    pos[:, 2] = np.clip(pos[:, 2], zlo, zhi)
    rho = np.hypot(pos[:, 0], pos[:, 1])
    mask = rho > rc_lim
    if np.any(mask):
        scale = rc_lim / rho[mask]
        pos[mask, 0] *= scale
        pos[mask, 1] *= scale
        pos[:, 0] = np.clip(pos[:, 0], -xlim, xlim)


def generate_wallpack(n_particles, seed=20261202):
    rng = np.random.default_rng(seed)
    r_relax = R_DECK * (1.0 + 2.0e-6)
    rc_lim = Rd - R_DECK - 5.0e-7
    xlim = xin - R_DECK - WALL_CLEARANCE
    zlo, zhi = R_DECK, t - R_DECK
    pos = []
    while len(pos) < n_particles:
        x = rng.uniform(-xlim, xlim, size=5000)
        y = rng.uniform(-rc_lim, rc_lim, size=5000)
        z = rng.uniform(zlo, zhi, size=5000)
        ok = (x * x + y * y) <= (rc_lim * rc_lim)
        pos.extend(np.column_stack([x[ok], y[ok], z[ok]]).tolist())
    pos = np.array(pos[:n_particles], dtype=np.float64)

    stages = 160
    r0frac = 0.38
    for s in range(stages):
        frac = r0frac + (1.0 - r0frac) * (s + 1) / stages
        rc = r_relax * frac
        target = 2.0 * rc
        skin = 2.18 * rc
        n_iters = 25 if s < int(stages * 0.8) else 50
        pairs = None
        for it in range(n_iters):
            if it % 5 == 0 or pairs is None:
                tree = cKDTree(pos)
                pairs = tree.query_pairs(skin, output_type="ndarray")
            if len(pairs) > 0:
                dvec = pos[pairs[:, 0]] - pos[pairs[:, 1]]
                dist = np.linalg.norm(dvec, axis=1)
                ov = (dist < target) & (dist > 1e-15)
                if np.any(ov):
                    p_act = pairs[ov]
                    dv = dvec[ov]
                    dl = dist[ov]
                    corr = (0.42 * (target - dl) / dl)[:, None] * dv
                    np.add.at(pos, p_act[:, 0], corr)
                    np.add.at(pos, p_act[:, 1], -corr)
            project_bounds(pos, xlim, rc_lim, zlo, zhi)

    target = 2.0 * r_relax
    skin = 2.12 * r_relax
    for pol in range(250):
        tree = cKDTree(pos)
        pairs = tree.query_pairs(skin, output_type="ndarray")
        if len(pairs) == 0:
            break
        for _ in range(10):
            dvec = pos[pairs[:, 0]] - pos[pairs[:, 1]]
            dist = np.linalg.norm(dvec, axis=1)
            ov = (dist < target) & (dist > 1e-15)
            if not np.any(ov):
                break
            p_act = pairs[ov]
            dv = dvec[ov]
            dl = dist[ov]
            corr = (0.35 * (target - dl) / dl)[:, None] * dv
            np.add.at(pos, p_act[:, 0], corr)
            np.add.at(pos, p_act[:, 1], -corr)
            project_bounds(pos, xlim, rc_lim, zlo, zhi)
        tree_chk = cKDTree(pos)
        p_chk = tree_chk.query_pairs(2.0 * R_DECK, output_type="ndarray")
        if len(p_chk) == 0:
            print(f"Polished ZERO overlap at R_DECK in polish {pol+1}")
            break
        if pol % 25 == 0:
            d_chk = np.linalg.norm(pos[p_chk[:, 0]] - pos[p_chk[:, 1]], axis=1)
            mx = float(np.max((2.0 * R_DECK - d_chk) / (2.0 * R_DECK)))
            print(f"  polish {pol}: n_ov={len(p_chk)}, max_rel_ov={mx:.3e}")
    return pos


def packing_stats(pos):
    tree = cKDTree(pos)
    ov = tree.query_pairs(2.0 * R_DECK, output_type="ndarray")
    bonds = tree.query_pairs(1.05 * 2.0 * R_DECK, output_type="ndarray")
    gap_left = (pos[:, 0] - R_DECK) - (-xin)
    gap_right = xin - (pos[:, 0] + R_DECK)
    gap_top = Rd - (pos[:, 1] + R_DECK)
    gap_bot = (pos[:, 1] - R_DECK) - (-Rd)
    v_sph = (4.0 / 3.0) * math.pi * R_DECK**3
    phi = len(pos) * v_sph / center_domain_volume()
    return {
        "N": int(len(pos)),
        "n_overlaps": int(len(ov)),
        "n_dem_bonds_1p05": int(len(bonds)),
        "coord_mean": round(2.0 * len(bonds) / max(len(pos), 1), 4),
        "phi_dom": round(float(phi), 6),
        "min_gap_left_um": float(np.min(gap_left) * 1e6),
        "min_gap_right_um": float(np.min(gap_right) * 1e6),
        "min_gap_top_um": float(np.min(gap_top) * 1e6),
        "min_gap_bot_um": float(np.min(gap_bot) * 1e6),
        "n_left_within_0p05rp": int(np.sum((gap_left >= 0) & (gap_left <= 0.05 * R_DECK))),
        "n_right_within_0p05rp": int(np.sum((gap_right >= 0) & (gap_right <= 0.05 * R_DECK))),
    }


def extract_block(lines, start_pred, end_pred):
    i0 = next(i for i, ln in enumerate(lines) if start_pred(ln))
    i1 = next(i for i, ln in enumerate(lines[i0 + 1 :], i0 + 1) if end_pred(ln))
    return lines[i0:i1], i0, i1


def fem_material_wp2():
    # 3-line continuum rock card (same structure as formal/WP1), E=2.15G, pn/ps=2.0e9, ft=10MPa
    r1 = "11,2300,2.15e+09,0.25,2.0e+09,2.0e+09,30,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,"
    r2 = "-10,200e6,30,100e6,1e15,2.0e+09,2.0e+09,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
    r3 = "13,1.4333333e+09,8.6e+08,1.0e+07,32,5,1.0e+07,0.00125,0.005,0.999,-10,-11,-12,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
    return [r1, r2, r3]


def assemble_inp(mesh_txt, pe_lines, wp1_lines):
    # materials: fem_left/right (WP2) + plate_top/bot from WP1 + MaterialParticle from WP1
    # controls from WP1 diag with orf/step/ctype forced
    mat_start = next(i for i, ln in enumerate(wp1_lines) if ln.strip().lower().startswith("*material=fem_left"))
    mp_i = next(i for i, ln in enumerate(wp1_lines) if ln.strip().lower().startswith("*materialparticle"))
    pe_i = next(i for i, ln in enumerate(wp1_lines) if ln.strip().lower().startswith("*particleelement"))
    # plate materials: after fem_right 3 lines
    # Structure: *Material=fem_left +3, *Material=fem_right +3, *Material=plate_top +3, *Material=plate_bot +3, *MaterialParticle
    plate_block = []
    i = mat_start
    seen_plates = 0
    while i < mp_i:
        s = wp1_lines[i].strip().lower()
        if s.startswith("*material=plate_"):
            plate_block.extend(wp1_lines[i : i + 4])
            seen_plates += 1
            i += 4
            continue
        i += 1
    assert seen_plates == 2, f"expected 2 plate materials, got {seen_plates}"

    mp_line = wp1_lines[mp_i + 1]

    # controls: from *GravitAcc (or first * after ParticleElement end) to EOF
    pe_end = next(i for i, ln in enumerate(wp1_lines[pe_i + 1 :], pe_i + 1) if ln.strip().startswith("*"))
    controls = list(wp1_lines[pe_end:])
    for idx, ln in enumerate(controls):
        s = ln.strip().lower()
        if s == "*outresultfilefrequency":
            controls[idx + 1] = "20000"
        elif s.startswith("*step "):
            controls[idx] = "*step 240000"
        elif s == "*calulationtype":
            controls[idx + 1] = "11"

    fem3 = fem_material_wp2()
    header = [
        "// WP2-B: xin=±16.0mm wallpack strip + fem wings E=2.15GPa, pn/ps=2.0e9, ft=10MPa.",
        "// Quick check: orf=20000, *step 240000, ctype=11. Do NOT overwrite formal D / WP1 / WP2A outs.",
        f"// Rd={Rd} t={t} xin={xin} r={R_DECK} N={len(pe_lines)}",
    ]
    out = []
    out.extend(header)
    # mesh already starts with // and *NODE
    mesh_lines = mesh_txt.splitlines()
    out.extend(mesh_lines)
    out.append("*Material=fem_left")
    out.extend(fem3)
    out.append("*Material=fem_right")
    out.extend(fem3)
    out.extend(plate_block)
    out.append("*MaterialParticle")
    out.append(mp_line if not mp_line.endswith(",") else mp_line)
    out.append("*ParticleElement")
    out.extend(pe_lines)
    out.extend(controls)
    return out


def main():
    t0 = time.time()
    write_geo()
    run_gmsh()
    nodes, phys, elems = parse_msh2(MSH)
    print("phys", phys)
    print({phys[t]: len(elems[t]) for t in elems})
    elset_counts = write_continuum_mesh(MESH_INP, nodes, phys, elems)
    print("continuum", elset_counts)
    assert set(elset_counts) >= {"fem_left", "fem_right", "plate_top", "plate_bot"}

    n_target = target_n_particles()
    print(f"target N={n_target} (phi_dom={PHI_DOM_TARGET}, xin={xin})")
    pos = generate_wallpack(n_target, seed=20261202)
    np.save(POS_NPY, pos)
    pstats = packing_stats(pos)
    print(json.dumps(pstats, indent=2))
    assert pstats["n_overlaps"] == 0, "particle overlaps remain"

    # format particles like WP1
    suffix = f",{R_DECK:.10g},0,0,0,0,0,-9,"
    pe_lines = [f"{x:.12g},{y:.12g},{z:.12g}{suffix}" for x, y, z in pos]
    # reparse check
    pos_p = np.array([[float(t) for t in ln.rstrip(",").split(",")[:3]] for ln in pe_lines])
    tree = cKDTree(pos_p)
    assert len(tree.query_pairs(2.0 * R_DECK, output_type="ndarray")) == 0

    wp1_lines = [l.rstrip("\r\n") for l in open(WP1_DIAG, encoding="utf-8")]
    mesh_txt = open(MESH_INP, encoding="utf-8").read()
    out_lines = assemble_inp(mesh_txt, pe_lines, wp1_lines)
    with open(WP2B_INP, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out_lines) + "\n")

    sha = hashlib.sha256(open(WP2B_INP, "rb").read()).hexdigest()
    audit = {
        "wp2b_inp": WP2B_NAME + ".inp",
        "sha256": sha,
        "elapsed_s": round(time.time() - t0, 2),
        "xin_m": xin,
        "elset_counts": elset_counts,
        "packing": pstats,
        "controls": {"orf": 20000, "step": 240000, "ctype": 11},
        "materials_fem_wings": {
            "E": "2.15e9",
            "pn_ps": "2.0e9",
            "K": "1.4333333e9",
            "G": "8.6e8",
            "ft_c": "1.0e7",
        },
        "material_particle": "unchanged from WP1/formal d50 card",
        "files": {
            "geo": os.path.basename(GEO),
            "msh": os.path.basename(MSH),
            "mesh_inp": os.path.basename(MESH_INP),
            "pos_npy": os.path.basename(POS_NPY),
        },
    }
    with open(os.path.join(PREP, "07_WP2B_单因素审计.json"), "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2, ensure_ascii=False)
    print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
