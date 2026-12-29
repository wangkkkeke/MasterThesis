# -*- coding: utf-8 -*-
"""
Chapter 4.4 Benchmark: Itasca-style 3D Foundation Settlement / Elastic Half-Space
Box-Embedded FEM-DEM Symbiotic Coordination Benchmark.

Validates:
  1. 5-face box-embedded FEM-DEM interface (left/right/front/back/bottom) under static contact footing load.
  2. Footing load-settlement stiffness P/delta against Pure FEM & Boussinesq/Timoshenko rigid footing theory.
  3. Vertical settlement depth decay w(y) and stress/displacement continuity across the bottom interface (y = 60 mm).
  4. Zero false debonding / zero broken bonds under quasi-static compaction.
"""
from pathlib import Path
import math
import numpy as np
from scipy.spatial import cKDTree

# Domain & Footing geometry (meters)
LX, LZ, HY = 0.200, 0.200, 0.120   # 200 x 200 x 120 mm elastic ground block
B_FOOT = 0.040                      # 40 x 40 mm rigid square footing
H_FOOT = 0.010                      # 10 mm thick steel footing
# Embedded DEM box: x in [-HW, +HW], z in [-HW, +HW], y in [Y_BOT_DEM, HY]
Y_BOT_DEM = 0.060                   # 60 mm deep DEM core (1.5 * B_FOOT)
HW_DEM_TARGET = 0.036               # 72 x 72 mm plan area (1.8 * B_FOOT)

E_ROCK = 28.0e9
NU_ROCK = 0.25
RHO_ROCK = 2400.0
E_STEEL = 210.0e9
NU_STEEL = 0.30
RHO_STEEL = 7850.0


def format_id_list(ids, per_line=10):
    return "\n".join(", ".join(str(x) for x in ids[i:i + per_line]) + "," for i in range(0, len(ids), per_line))


def build_hex_grid_tets(xs, ys, zs, keep_cell_fn, node_offset=0, elem_offset=0):
    """Build conforming C3D4 tetrahedral mesh on a structured 3D grid, keeping only cells where keep_cell_fn(ix,iy,iz) is True."""
    nx, ny, nz = len(xs), len(ys), len(zs)
    # First collect used nodes
    used_cells = []
    used_nodes = set()
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            for iz in range(nz - 1):
                if keep_cell_fn(ix, iy, iz):
                    used_cells.append((ix, iy, iz))
                    for dx in (0, 1):
                        for dy in (0, 1):
                            for dz in (0, 1):
                                used_nodes.add((ix + dx, iy + dy, iz + dz))

    sorted_nodes = sorted(used_nodes)
    nid_map = {}
    nodes = []
    for idx, (ix, iy, iz) in enumerate(sorted_nodes, start=1):
        nid = node_offset + idx
        nid_map[(ix, iy, iz)] = nid
        nodes.append((nid, xs[ix], ys[iy], zs[iz]))

    # 5-tet decomposition with alternating parity so diagonals match across ALL shared faces!
    coord = {nid: np.array([x, y, z]) for nid, x, y, z in nodes}
    elems = []
    eid = elem_offset
    for ix, iy, iz in used_cells:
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
        # Verify positive signed volume
        for a, b, c, d in tets:
            eid += 1
            v = np.linalg.det(np.vstack([coord[b] - coord[a], coord[c] - coord[a], coord[d] - coord[a]]))
            if v < 0:
                elems.append((eid, a, b, d, c))
            else:
                elems.append((eid, a, b, c, d))

    return nodes, elems, nid_map


def build_hcp_box(x_min, x_max, y_min, y_max, z_min, z_max, r=0.0020):
    """Build zero-overlap HCP sphere packing strictly inside [x_min,x_max] x [y_min,y_max] x [z_min,z_max]."""
    gap = 0.00004  # 40 um clearance to 5 FEM walls (< 0.1*r = 200 um -> guarantees 5-face bonding!)
    dx = 2.0 * r
    dz = math.sqrt(3.0) * r
    dy = 2.0 * math.sqrt(2.0 / 3.0) * r

    pts = []
    iy = 0
    while True:
        y = y_min + r + gap + iy * dy
        if y + r + gap > y_max:
            break
        # ABAB stacking in Y
        x_shift = r if (iy % 2 == 1) else 0.0
        z_shift = (r / math.sqrt(3.0)) if (iy % 2 == 1) else 0.0
        iz = 0
        while True:
            z = z_min + r + gap + z_shift + iz * dz
            if z + r + gap > z_max:
                break
            row_x_off = r if (iz % 2 == 1) else 0.0
            ix = 0
            while True:
                x = x_min + r + gap + ((x_shift + row_x_off) % (2.0 * r)) + ix * dx
                if x + r + gap > x_max:
                    break
                pts.append((x, y, z))
                ix += 1
            iz += 1
        iy += 1

    pts = np.array(pts, dtype=np.float64)
    # Hard zero-overlap assertion via cKDTree
    tree = cKDTree(pts)
    pairs = tree.query_pairs(r=2.0 * r * 0.999)
    assert len(pairs) == 0, f"HCP overlap detected: {len(pairs)} pairs!"

    # Effective packing fraction
    vol_box = (x_max - x_min) * (y_max - y_min) * (z_max - z_min)
    phi = len(pts) * (4.0 / 3.0 * math.pi * r**3) / vol_box
    return pts, phi


def material_fem_block(name, rho, E, nu, sigt, rigid_like=False):
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    if rigid_like:
        return (
            f"*Material={name}\n"
            f"11,{rho:.1f},{E:.6e},{nu:.2f},{sigt:.6e},{sigt:.6e},0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n"
            f"-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
            f"1,{K:.7e},{G:.7e},0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n"
        )
    return (
        f"*Material={name}\n"
        f"11,{rho:.1f},{E:.6e},{nu:.2f},{sigt:.6e},{sigt:.6e},30,-7,0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
        f"-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
        f"1,{K:.7e},{G:.7e},0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n"
    )


def generate_settlement_case(
    case_name: str,
    out_inp: Path,
    mode: str = "sym_match",   # "pure_fem" | "sym_raw" | "sym_match"
    v_load_m_s: float = 0.02,  # gentle quasi-static loading
    n_steps: int = 12000,
    dt_s: float = 2.0e-7,      # total disp = 0.02 * 12000 * 2e-7 = 0.048 mm (48 um)
    vtk_freq: int = 1000,
    mon_freq: int = 50,
    damp_local: float = 0.50,
) -> dict:
    r = 0.0020
    # Structured coordinates with exact interfaces at x = +-0.036, z = +-0.036, y = 0.060
    xs = np.array([-0.100, -0.076, -0.056, -0.036, -0.020, -0.008, 0.008, 0.020, 0.036, 0.056, 0.076, 0.100])
    zs = np.array([-0.100, -0.076, -0.056, -0.036, -0.020, -0.008, 0.008, 0.020, 0.036, 0.056, 0.076, 0.100])
    ys = np.array([0.000, 0.020, 0.040, 0.060, 0.075, 0.090, 0.105, 0.120])

    # Identify DEM box index ranges
    ix_lo = int(np.where(np.isclose(xs, -HW_DEM_TARGET))[0][0])
    ix_hi = int(np.where(np.isclose(xs, +HW_DEM_TARGET))[0][0])
    iz_lo = int(np.where(np.isclose(zs, -HW_DEM_TARGET))[0][0])
    iz_hi = int(np.where(np.isclose(zs, +HW_DEM_TARGET))[0][0])
    iy_lo = int(np.where(np.isclose(ys, Y_BOT_DEM))[0][0])

    def keep_ground(ix, iy, iz):
        if mode == "pure_fem":
            return True
        # Carve out the 5-face embedded DEM box: ix in [ix_lo, ix_hi), iz in [iz_lo, iz_hi), iy >= iy_lo
        in_dem = (ix_lo <= ix < ix_hi) and (iz_lo <= iz < iz_hi) and (iy >= iy_lo)
        return not in_dem

    ground_nodes, ground_elems, g_map = build_hex_grid_tets(xs, ys, zs, keep_ground, node_offset=0, elem_offset=0)
    n_off = len(ground_nodes)
    e_off = len(ground_elems)

    # DEM particles (if symbiotic)
    pts_dem = np.zeros((0, 3))
    phi_dem = 0.74
    if mode != "pure_fem":
        pts_dem, phi_dem = build_hcp_box(-HW_DEM_TARGET, HW_DEM_TARGET, Y_BOT_DEM, HY, -HW_DEM_TARGET, HW_DEM_TARGET, r=r)
        y_top_surface = float(pts_dem[:, 1].max() + r)
        # Put footing just 0.02 mm above actual DEM top surface (small enough to contact cleanly without huge idle travel;
        # wait: to avoid false face-bonding between steel footing and DEM, keep gap = 0.22 mm > 0.1*r = 0.20 mm,
        # OR better yet: let footing contact at gap = 0.00022 m and adjust total travel!)
        foot_gap = 0.00022
    else:
        y_top_surface = HY
        foot_gap = 0.00001  # pure FEM contact engages immediately

    # Rigid steel square footing: 40 x 40 x 10 mm
    xf = np.linspace(-0.5 * B_FOOT, 0.5 * B_FOOT, 5)
    zf = np.linspace(-0.5 * B_FOOT, 0.5 * B_FOOT, 5)
    yf = np.linspace(y_top_surface + foot_gap, y_top_surface + foot_gap + H_FOOT, 3)
    foot_nodes, foot_elems, _ = build_hex_grid_tets(xf, yf, zf, lambda i, j, k: True, node_offset=n_off, elem_offset=e_off)

    all_nodes = ground_nodes + foot_nodes
    ground_nids = [n[0] for n in ground_nodes]
    ground_eids = [e[0] for e in ground_elems]
    foot_nids = [n[0] for n in foot_nodes]
    foot_eids = [e[0] for e in foot_elems]

    # Boundary node sets on outer ground boundaries
    bot_nids = [nid for nid, x, y, z in ground_nodes if abs(y - 0.0) < 1e-7]
    side_x_nids = [nid for nid, x, y, z in ground_nodes if abs(abs(x) - 0.5 * LX) < 1e-7]
    side_z_nids = [nid for nid, x, y, z in ground_nodes if abs(abs(z) - 0.5 * LZ) < 1e-7]

    # DEM calibrated parameters (P0/P1 compression-matched vs raw)
    # From P1 compression calibration (U2_P0Match_C): kn = 1.2990729e7 at r = 0.7467955 mm gives E_comp = 28.59 GPa (+2.09%)
    kn_match = 1.2990729e7 * (E_ROCK / 28.0e9) * (r / 0.0007467955)
    kn_raw = 3.2846e7 * (E_ROCK / 28.0e9) * (r / 0.0007467955)
    kn_use = kn_match if mode == "sym_match" else kn_raw
    kt_use = 0.4 * kn_use
    rho0_dem = RHO_ROCK / max(phi_dem, 0.5)
    sigt_high = 5.0e8  # Elastic benchmark: zero bond breakage

    # Adjust loading speed so net indentation after closing foot_gap is ~0.080 mm for all cases
    net_indent = 0.000080  # 80 um
    total_travel = foot_gap + net_indent
    v_use = total_travel / (n_steps * dt_s)

    out = [
        f"// Ch4.4 Itasca-style 3D Foundation Settlement Benchmark ({case_name}, mode={mode})",
        f"// Ground: 200x200x120mm, Footing: 40x40x10mm, DEM box: 72x72x60mm, r={r*1e3:.2f}mm",
        "*NODE",
    ]
    for nid, x, y, z in all_nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")

    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for eid, a, b, c, d in ground_elems + foot_elems:
        out.append(f"{eid}, {a}, {b}, {c}, {d}")

    for sname, nids, eids in [
        ("fem_ground", ground_nids, ground_eids),
        ("footing", foot_nids, foot_eids),
    ]:
        out.append(f"*ELSET,ELSET={sname}")
        out.append(format_id_list(eids))
        out.append(f"*NSET,NSET={sname}")
        out.append(format_id_list(nids))

    for sname, nids in [
        ("bot_fix", bot_nids),
        ("side_x", side_x_nids),
        ("side_z", side_z_nids),
    ]:
        out.append(f"*NSET,NSET={sname}")
        out.append(format_id_list(nids))

    out.append(material_fem_block("fem_ground", RHO_ROCK, E_ROCK, NU_ROCK, 5.0e8, rigid_like=False).rstrip())
    out.append(material_fem_block("footing", RHO_STEEL, E_STEEL, NU_STEEL, 2.8e9, rigid_like=True).rstrip())

    if len(pts_dem) > 0:
        out.append("*MaterialParticle")
        out.append(
            f"3,{rho0_dem:.6f},2.2,-3,{2.0*r:.9f},{kn_use:.6e},-6,{kt_use:.6e},0.4,-9,{damp_local:.3f},{sigt_high:.6e},0.2,{sigt_high*3:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
        )
        out.append("*ParticleElement")
        for x, y, z in pts_dem:
            out.append(f"{x:.9f},{y:.9f},{z:.9f},{r:.9f},0,0,0,0,0,-9")

    out.extend([
        "*GravitAcc\n0,0,0,",
        "*AdaptConvertCriterion\n0",
        "*DamageCriticalValue\n0.99",
        # Ground boundaries: bottom fixed in Y (and X/Z to prevent rigid drift), side walls roller-constrained
        "*FixBoundary=bot_fix\n1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=bot_fix\n2,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=bot_fix\n3,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=side_x\n1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=side_z\n3,0,-1,-2,-3,-4,-5,",
        # Footing rigid downward velocity
        "*FixBoundary=footing\n1,0,-1,-2,-3,-4,-5,",
        f"*FixBoundary=footing\n2,{-abs(v_use):.8g},-1,-2,-3,-4,-5,",
        "*FixBoundary=footing\n3,0,-1,-2,-3,-4,-5,",
        "*MonitorNode=footing\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=bot_fix\n1,-1,-2,-3,-4,-5,-6,-7,",
        f"*UpdateMonitorDataFrequency\n{mon_freq}",
        "*DampNode\n2,0,0.15,",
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
        "case": case_name, "mode": mode, "n_fem_elems": len(ground_elems) + len(foot_elems),
        "n_dem_particles": len(pts_dem), "phi_dem": round(phi_dem, 5),
        "kn_use": kn_use, "foot_gap_mm": round(foot_gap * 1e3, 4),
        "net_indent_mm": round(net_indent * 1e3, 4), "v_load_m_s": round(v_use, 5),
        "n_steps": n_steps, "dt_s": dt_s,
    }


if __name__ == "__main__":
    import hashlib, json
    pack = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\Ch4_4_Itasca_Settlement\V100_pack")
    pack.mkdir(parents=True, exist_ok=True)
    meta_list = []
    bat_lines = ["@echo off", "REM Ch4.4 Itasca 3D Foundation Settlement Benchmark - V100 (ctype=11) Batch Runner", ""]
    for cname, m in [
        ("S0_PureFEM_ct11", "pure_fem"),
        ("S1_Sym_Raw_ct11", "sym_raw"),
        ("S2_Sym_Match_ct11", "sym_match"),
    ]:
        inp_p = pack / f"{cname}.inp"
        info = generate_settlement_case(cname, inp_p, mode=m)
        info["sha256_12"] = hashlib.sha256(inp_p.read_bytes()).hexdigest()[:12]
        meta_list.append(info)
        bat_lines.append(f"echo === Running {cname} on V100 (ctype=11) ===")
        bat_lines.append(f"FemDem.exe {cname}.inp")
        print("Generated:", info)
    (pack / "RUN_ALL_V100.bat").write_text("\n".join(bat_lines) + "\n", encoding="utf-8")
    (pack / "pack_manifest.json").write_text(json.dumps(meta_list, indent=2, ensure_ascii=False), encoding="utf-8")
