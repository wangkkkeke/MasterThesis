# -*- coding: utf-8 -*-
"""
Chapter 4.5 Benchmark: 3D Pure Torsion / Tangential Interface Force-Transfer Benchmark
(Saint-Venant Torsion Analytical Solution vs. Pure FEM vs. FEM-DEM Symbiotic Model).

Validates:
  1. Independent tangential stiffness (kt) and shear stress / torque transfer across dual FEM-DEM interfaces.
  2. Twist angle theta(y) linearity along the bar and torsional rigidity G*J = T*L/theta against Saint-Venant theory:
     For a square prism B x B (B = 24 mm): J_sv = 0.1406 * B^4.
  3. Zero axial warping interference, zero interface slip/debonding, and torque equilibrium |T_top - T_bot| / T < 1%.
All generated INP files target V100 GPU solver (CalulationType = 11).
"""
from pathlib import Path
import hashlib
import json
import math
import numpy as np
from scipy.spatial import cKDTree

# Square bar geometry (meters): B = 24 mm, total length L = 96 mm (32 mm FEM + 32 mm DEM + 32 mm FEM)
B_BAR = 0.024
L1_FEM = 0.032
L_MID = 0.032
L2_FEM = 0.032
L_TOT = L1_FEM + L_MID + L2_FEM  # 96 mm

E_MAT = 28.0e9
NU_MAT = 0.25
G_MAT = E_MAT / (2.0 * (1.0 + NU_MAT))  # 11.2 GPa
RHO_MAT = 2400.0
J_SV = 0.140577 * (B_BAR ** 4)          # Saint-Venant torsional constant for square cross-section
GJ_ANA = G_MAT * J_SV                   # Analytical torsional rigidity (N*m^2)


def format_id_list(ids, per_line=10):
    return "\n".join(", ".join(str(x) for x in ids[i:i + per_line]) + "," for i in range(0, len(ids), per_line))


def build_box_tets(xs, ys, zs, node_offset=0, elem_offset=0):
    nx, ny, nz = len(xs), len(ys), len(zs)
    nid_map = {}
    nodes = []
    nid = node_offset
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                nid += 1
                nid_map[(ix, iy, iz)] = nid
                nodes.append((nid, xs[ix], ys[iy], zs[iz]))

    coord = {n[0]: np.array([n[1], n[2], n[3]]) for n in nodes}
    elems = []
    eid = elem_offset
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            for iz in range(nz - 1):
                n000 = nid_map[(ix,     iy,     iz    )]
                n100 = nid_map[(ix + 1, iy,     iz    )]
                n010 = nid_map[(ix,     iy + 1, iz    )]
                n110 = nid_map[(ix + 1, iy + 1, iz    )]
                n001 = nid_map[(ix,     iy,     iz + 1)]
                n101 = nid_map[(ix + 1, iy,     iz + 1)]
                n011 = nid_map[(ix,     iy + 1, iz + 1)]
                n111 = nid_map[(ix + 1, iy + 1, iz + 1)]
                if (ix + iy + iz) % 2 == 0:
                    tets = [
                        (n000, n100, n110, n101),
                        (n000, n110, n010, n011),
                        (n000, n001, n101, n011),
                        (n111, n110, n101, n011),
                        (n000, n110, n101, n011),
                    ]
                else:
                    tets = [
                        (n100, n110, n010, n111),
                        (n000, n100, n010, n001),
                        (n100, n101, n001, n111),
                        (n010, n001, n011, n111),
                        (n100, n010, n001, n111),
                    ]
                for a, b, c, d in tets:
                    eid += 1
                    v = np.linalg.det(np.vstack([coord[b] - coord[a], coord[c] - coord[a], coord[d] - coord[a]]))
                    elems.append((eid, a, b, d, c) if v < 0 else (eid, a, b, c, d))
    return nodes, elems


def build_hcp_prism(x0, x1, y0, y1, z0, z1, r=0.0012):
    gap = 0.00002  # 20 um interface clearance (< 0.1*r = 120 um -> guaranteed symmetric dual-interface bonding)
    dx = 2.0 * r
    dz = math.sqrt(3.0) * r
    dy = 2.0 * math.sqrt(2.0 / 3.0) * r
    pts = []
    iy = 0
    while True:
        y = y0 + r + gap + iy * dy
        if y + r + gap > y1:
            break
        xs_off = r if (iy % 2 == 1) else 0.0
        zs_off = (r / math.sqrt(3.0)) if (iy % 2 == 1) else 0.0
        iz = 0
        while True:
            z = z0 + r + gap + zs_off + iz * dz
            if z + r + gap > z1:
                break
            row_off = r if (iz % 2 == 1) else 0.0
            ix = 0
            while True:
                x = x0 + r + gap + ((xs_off + row_off) % (2.0 * r)) + ix * dx
                if x + r + gap > x1:
                    break
                pts.append((x, y, z))
                ix += 1
            iz += 1
        iy += 1
    pts = np.array(pts, dtype=np.float64)
    tree = cKDTree(pts)
    assert len(tree.query_pairs(r=2.0 * r * 0.999)) == 0, "HCP overlap detected!"
    phi = len(pts) * (4.0 / 3.0 * math.pi * r**3) / ((x1 - x0) * (y1 - y0) * (z1 - z0))
    return pts, phi


def material_fem_block(name, rho, E, nu, sigt):
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    return (
        f"*Material={name}\n"
        f"11,{rho:.1f},{E:.6e},{nu:.2f},{sigt:.6e},{sigt:.6e},30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
        f"-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
        f"1,{K:.7e},{G:.7e},0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n"
    )


def generate_torsion_case(
    case_name: str,
    out_inp: Path,
    mode: str = "sym_match",   # "pure_fem" | "sym_raw" | "sym_match"
    theta_total_rad: float = 0.005,  # 0.005 rad = 0.2865 deg (small-strain pure elastic Saint-Venant regime)
    n_steps: int = 20000,
    dt_s: float = 1.0e-7,
    vtk_freq: int = 2000,
    mon_freq: int = 50,
    damp_local: float = 0.35,
) -> dict:
    r = 0.0012
    xs = np.linspace(-0.5 * B_BAR, 0.5 * B_BAR, 9)
    zs = np.linspace(-0.5 * B_BAR, 0.5 * B_BAR, 9)

    all_nodes, all_elems = [], []
    elsets = {}
    n_off, e_off = 0, 0
    pts_dem = np.zeros((0, 3))
    phi = 0.74

    if mode == "pure_fem":
        ys = np.linspace(0.0, L_TOT, 33)
        nd, el = build_box_tets(xs, ys, zs, n_off, e_off)
        all_nodes.extend(nd); all_elems.extend(el)
        elsets["fem_bar"] = ([n[0] for n in nd], [e[0] for e in el])
    else:
        ys_bot = np.linspace(0.0, L1_FEM, 11)
        nd1, el1 = build_box_tets(xs, ys_bot, zs, n_off, e_off)
        all_nodes.extend(nd1); all_elems.extend(el1)
        elsets["fem_bot"] = ([n[0] for n in nd1], [e[0] for e in el1])
        n_off += len(nd1); e_off += len(el1)

        ys_top = np.linspace(L1_FEM + L_MID, L_TOT, 11)
        nd2, el2 = build_box_tets(xs, ys_top, zs, n_off, e_off)
        all_nodes.extend(nd2); all_elems.extend(el2)
        elsets["fem_top"] = ([n[0] for n in nd2], [e[0] for e in el2])

        pts_dem, phi = build_hcp_prism(-0.5 * B_BAR, 0.5 * B_BAR, L1_FEM, L1_FEM + L_MID, -0.5 * B_BAR, 0.5 * B_BAR, r=r)

    # Bottom face (y = 0) fixed; Top face (y = L_TOT) twisted by constant angular velocity omega around Y-axis
    bot_nids = [nid for nid, x, y, z in all_nodes if abs(y - 0.0) < 1e-7]
    top_nodes = [(nid, x, y, z) for nid, x, y, z in all_nodes if abs(y - L_TOT) < 1e-7]
    top_nids = [t[0] for t in top_nodes]

    # Angular velocity omega = theta_total / (n_steps * dt_s)
    # Tangential velocity on top face: vx = +omega * z, vz = -omega * x, vy = 0 (free or constrained; keep vy free for pure Saint-Venant warping!)
    omega = theta_total_rad / (n_steps * dt_s)
    T_ana = GJ_ANA * theta_total_rad / L_TOT  # Expected analytical torque (N*m)

    # DEM parameters:
    # From P1 tensile-matched stiffness scaled to r=1.2mm:
    kn_base = 2.4516e7 * (r / 0.0007467955)
    kt_raw = 0.40 * kn_base
    kt_match = 0.65 * kn_base  # tuned tangential/normal ratio for shear modulus G = 11.2 GPa
    kt_use = kt_match if mode == "sym_match" else kt_raw
    rho0_dem = RHO_MAT / max(phi, 0.5)
    sigt_high = 5.0e8

    out = [
        f"// Ch4.5 3D Pure Torsion Benchmark ({case_name}, mode={mode}) - Saint-Venant Analytical Verification",
        f"// Square prism B={B_BAR*1e3:.1f}mm, L={L_TOT*1e3:.1f}mm, G={G_MAT*1e-9:.2f}GPa, GJ={GJ_ANA:.5f} N*m^2, T_ana={T_ana:.3f} N*m",
        "*NODE",
    ]
    for nid, x, y, z in all_nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")

    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for eid, a, b, c, d in all_elems:
        out.append(f"{eid}, {a}, {b}, {c}, {d}")

    for sname, (nids, eids) in elsets.items():
        out.append(f"*ELSET,ELSET={sname}")
        out.append(format_id_list(eids))
        out.append(f"*NSET,NSET={sname}")
        out.append(format_id_list(nids))

    out.append("*NSET,NSET=bot_fix")
    out.append(format_id_list(bot_nids))
    out.append("*NSET,NSET=top_twist")
    out.append(format_id_list(top_nids))

    # Individual top node sets for exact circumferential velocity prescription vx = +omega*z, vz = -omega*x
    for nid, x, y, z in top_nodes:
        out.append(f"*NSET,NSET=tw_{nid}")
        out.append(str(nid))

    for sname in elsets:
        out.append(material_fem_block(sname, RHO_MAT, E_MAT, NU_MAT, 5.0e8).rstrip())

    if len(pts_dem) > 0:
        out.append("*MaterialParticle")
        out.append(
            f"3,{rho0_dem:.6f},2.2,-3,{2.0*r:.9f},{kn_base:.6e},-6,{kt_use:.6e},0.4,-9,{damp_local:.3f},{sigt_high:.6e},0.2,{sigt_high*3:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
        )
        out.append("*ParticleElement")
        for x, y, z in pts_dem:
            out.append(f"{x:.9f},{y:.9f},{z:.9f},{r:.9f},0,0,0,0,0,-9")

    out.extend([
        "*GravitAcc\n0,0,0,",
        "*AdaptConvertCriterion\n0",
        "*DamageCriticalValue\n0.99",
        "*FixBoundary=bot_fix\n1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=bot_fix\n2,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=bot_fix\n3,0,-1,-2,-3,-4,-5,",
    ])

    for nid, x, y, z in top_nodes:
        vx = +omega * z
        vz = -omega * x
        out.append(f"*FixBoundary=tw_{nid}\n1,{vx:.8e},-1,-2,-3,-4,-5,")
        out.append(f"*FixBoundary=tw_{nid}\n3,{vz:.8e},-1,-2,-3,-4,-5,")

    out.extend([
        "*MonitorNode=top_twist\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=bot_fix\n1,-1,-2,-3,-4,-5,-6,-7,",
        f"*UpdateMonitorDataFrequency\n{mon_freq}",
        "*DampNode\n2,0,0.12,",
        "*DampStrainRate\n0,0,-2,-3,-4,-5,-6,",
        "*CalulationType\n11",
        "*TotalOrIncrementMethod\n1",
        "*NumTHMpStep\n0,0,1",
        "*DectionContactForce\n1",
        "*ContactDetectionAlgorithm\n24",
        "*FullContact\n1",
        "*MaxContactNumber1Elem\n0,300,-2,-3,-4,-5,-6,",
        "*MaxCellNum\n0,50000000,-2,-3,-4,-5,-6,",
        "*OutRestoreFileFrequency\n100000000",
        f"*OutResultFileFrequency\n{vtk_freq}",
        "*OutPostFormat\nvtk",
        "*OutContinuumStresFileFrequency\n100000000",
        "*UpdateConsoleResultFrequency\n500",
        f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{dt_s:.6e},-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{dt_s:.6e},-17,",
        "*setAccuracy\n1e-15",
        "*Begin",
        f"*step {n_steps}",
        "*End",
    ])

    out_inp.parent.mkdir(parents=True, exist_ok=True)
    out_inp.write_text("\n".join(out) + "\n", encoding="utf-8")
    return {
        "case": case_name, "mode": mode, "n_fem_elems": len(all_elems),
        "n_dem_particles": len(pts_dem), "phi_dem": round(phi, 5),
        "kn_base": kn_base, "kt_use": kt_use, "theta_rad": theta_total_rad,
        "T_analytical_Nm": round(T_ana, 4), "n_steps": n_steps, "dt_s": dt_s,
    }


if __name__ == "__main__":
    pack = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\Ch4_5_Torsion_Shear\V100_pack")
    pack.mkdir(parents=True, exist_ok=True)
    meta_list = []
    bat_lines = ["@echo off", "REM Ch4.5 3D Pure Torsion Benchmark - V100 (ctype=11) Batch Runner", ""]
    for cname, m in [
        ("T0_PureFEM_ct11", "pure_fem"),
        ("T1_Sym_Raw_ct11", "sym_raw"),
        ("T2_Sym_Match_ct11", "sym_match"),
    ]:
        inp_p = pack / f"{cname}.inp"
        info = generate_torsion_case(cname, inp_p, mode=m)
        info["sha256_12"] = hashlib.sha256(inp_p.read_bytes()).hexdigest()[:12]
        meta_list.append(info)
        bat_lines.append(f"echo === Running {cname} on V100 (ctype=11) ===")
        bat_lines.append(f"FemDem.exe {cname}.inp")
        print("Generated:", info)
    (pack / "RUN_ALL_V100.bat").write_text("\n".join(bat_lines) + "\n", encoding="utf-8")
    (pack / "pack_manifest.json").write_text(json.dumps(meta_list, indent=2, ensure_ascii=False), encoding="utf-8")
