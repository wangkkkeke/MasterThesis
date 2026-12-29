# -*- coding: utf-8 -*-
"""
Chapter 4.4 v2 patch (S0_PureFEM_v2_ct11) + Chapter 4.5 v2 (T0/T1/T2_v2_ct11 using verified native
*FixBoundary mode 4 rotation about Z-axis: `4, omega, 0, 0, 0, 0, -1, 3,`).
Generates a compact 4-case V100 bundle under Ch4_4_4_5_V100_Bundle_v2\ (zero local solver execution).
"""
import hashlib, json, math, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(BASE / "Ch4_4_Itasca_Settlement"))
import build_settlement_benchmark as bset

BUNDLE_V2 = BASE / "Ch4_4_4_5_V100_Bundle_v2"
BUNDLE_V2.mkdir(parents=True, exist_ok=True)


def build_s0_purefem_direct(out_inp: Path) -> dict:
    """
    S0_PureFEM_v2_ct11: Exact conforming Pure FEM reference for the 200x200x120mm ground block,
    applying uniform rigid vertical velocity directly on the 40x40mm top footing footprint nodes
    (zero penalty-contact compliance artifact -> exact reference for Boussinesq/Fox & S2_Sym_Match).
    """
    xs = np.array([-0.100, -0.076, -0.056, -0.036, -0.020, -0.008, 0.008, 0.020, 0.036, 0.056, 0.076, 0.100])
    zs = np.array([-0.100, -0.076, -0.056, -0.036, -0.020, -0.008, 0.008, 0.020, 0.036, 0.056, 0.076, 0.100])
    ys = np.array([0.000, 0.020, 0.040, 0.060, 0.075, 0.090, 0.105, 0.120])

    nodes, elems, _ = bset.build_hex_grid_tets(xs, ys, zs, lambda i, j, k: True, 0, 0)
    nids = [n[0] for n in nodes]
    eids = [e[0] for e in elems]

    bot_nids = [nid for nid, x, y, z in nodes if abs(y - 0.0) < 1e-7]
    side_x_nids = [nid for nid, x, y, z in nodes if abs(abs(x) - 0.100) < 1e-7]
    side_z_nids = [nid for nid, x, y, z in nodes if abs(abs(z) - 0.100) < 1e-7]
    # Exact 40x40 mm rigid square footing footprint on y = 120 mm
    foot_nids = [nid for nid, x, y, z in nodes if abs(y - 0.120) < 1e-7 and abs(x) <= 0.0201 and abs(z) <= 0.0201]

    n_steps = 12000
    dt_s = 2.0e-7
    target_w = 0.000060  # 60 um (matching S2_Sym_Match actual DEM top settlement 60.98 um)
    v_use = target_w / (n_steps * dt_s)

    out = [
        "// Ch4.4 S0_PureFEM_v2_ct11: Exact Pure FEM 3D Foundation Settlement Reference (Direct Rigid Footing Footprint)",
        f"// Ground: 200x200x120mm, Footing footprint: 40x40mm ({len(foot_nids)} nodes), w_target=60um",
        "*NODE",
    ]
    for nid, x, y, z in nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")
    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for eid, a, b, c, d in elems:
        out.append(f"{eid}, {a}, {b}, {c}, {d}")
    out.append("*ELSET,ELSET=fem_ground\n" + bset.format_id_list(eids))
    out.append("*NSET,NSET=fem_ground\n" + bset.format_id_list(nids))
    out.append("*NSET,NSET=bot_fix\n" + bset.format_id_list(bot_nids))
    out.append("*NSET,NSET=side_x\n" + bset.format_id_list(side_x_nids))
    out.append("*NSET,NSET=side_z\n" + bset.format_id_list(side_z_nids))
    out.append("*NSET,NSET=footing\n" + bset.format_id_list(foot_nids))
    out.append(bset.material_fem_block("fem_ground", bset.RHO_ROCK, bset.E_ROCK, bset.NU_ROCK, 5.0e8, rigid_like=False).rstrip())
    out.extend([
        "*GravitAcc\n0,0,0,",
        "*AdaptConvertCriterion\n0",
        "*DamageCriticalValue\n0.99",
        "*FixBoundary=bot_fix\n1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=bot_fix\n2,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=bot_fix\n3,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=side_x\n1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=side_z\n3,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=footing\n1,0,-1,-2,-3,-4,-5,",
        f"*FixBoundary=footing\n2,{-v_use:.8g},-1,-2,-3,-4,-5,",
        "*FixBoundary=footing\n3,0,-1,-2,-3,-4,-5,",
        "*MonitorNode=footing\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=bot_fix\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*UpdateMonitorDataFrequency\n50",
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
        "*OutResultFileFrequency\n1000",
        "*OutPostFormat\nvtk",
        "*OutContinuumStresFileFrequency\n100000000",
        "*UpdateConsoleResultFrequency\n500",
        f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{dt_s:.6e},-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{dt_s:.6e},-17,",
        "*setAccuracy\n1e-15",
        "*Begin",
        f"*step {n_steps}",
        "*End",
    ])
    out_inp.write_text("\n".join(out) + "\n", encoding="utf-8")
    return {"case": out_inp.stem, "n_fem_elems": len(elems), "n_foot_nodes": len(foot_nids), "sha256_12": hashlib.sha256(out_inp.read_bytes()).hexdigest()[:12]}


# ---- Chapter 4.5 v2: Z-axis Torsion with verified native *FixBoundary mode 4 (axis=3) ----
B_BAR = 0.024
L1, LM, L2 = 0.032, 0.032, 0.032
L_TOT = L1 + LM + L2
E_MAT, NU_MAT, RHO_MAT = 28.0e9, 0.25, 2400.0
G_MAT = E_MAT / (2.0 * (1.0 + NU_MAT))
J_SV = 0.140577 * (B_BAR ** 4)
GJ_ANA = G_MAT * J_SV


def build_hcp_z_prism(x0, x1, y0, y1, z0, z1, r=0.0012):
    gap = 0.00002
    dx = 2.0 * r
    dy = math.sqrt(3.0) * r
    dz = 2.0 * math.sqrt(2.0 / 3.0) * r
    pts = []
    iz = 0
    while True:
        z = z0 + r + gap + iz * dz
        if z + r + gap > z1:
            break
        xs_off = r if (iz % 2 == 1) else 0.0
        ys_off = (r / math.sqrt(3.0)) if (iz % 2 == 1) else 0.0
        iy = 0
        while True:
            y = y0 + r + gap + ys_off + iy * dy
            if y + r + gap > y1:
                break
            row_off = r if (iy % 2 == 1) else 0.0
            ix = 0
            while True:
                x = x0 + r + gap + ((xs_off + row_off) % (2.0 * r)) + ix * dx
                if x + r + gap > x1:
                    break
                pts.append((x, y, z))
                ix += 1
            iy += 1
        iz += 1
    pts = np.array(pts, dtype=np.float64)
    assert len(cKDTree(pts).query_pairs(r=2.0 * r * 0.999)) == 0, "HCP overlap!"
    phi = len(pts) * (4.0 / 3.0 * math.pi * r**3) / ((x1 - x0) * (y1 - y0) * (z1 - z0))
    return pts, phi


def build_torsion_z_v2(case_name: str, out_inp: Path, mode: str) -> dict:
    r = 0.0012
    xs = np.linspace(-0.5 * B_BAR, 0.5 * B_BAR, 9)
    ys = np.linspace(-0.5 * B_BAR, 0.5 * B_BAR, 9)
    all_nodes, all_elems, elsets = [], [], {}
    n_off, e_off = 0, 0
    pts_dem, phi = np.zeros((0, 3)), 0.74

    if mode == "pure_fem":
        zs = np.linspace(0.0, L_TOT, 33)
        nd, el, _ = bset.build_hex_grid_tets(xs, ys, zs, lambda i, j, k: True, n_off, e_off)
        all_nodes.extend(nd); all_elems.extend(el)
        elsets["fem_bar"] = ([n[0] for n in nd], [e[0] for e in el])
    else:
        zs_bot = np.linspace(0.0, L1, 11)
        nd1, el1, _ = bset.build_hex_grid_tets(xs, ys, zs_bot, lambda i, j, k: True, n_off, e_off)
        all_nodes.extend(nd1); all_elems.extend(el1)
        elsets["fem_bot"] = ([n[0] for n in nd1], [e[0] for e in el1])
        n_off += len(nd1); e_off += len(el1)

        zs_top = np.linspace(L1 + LM, L_TOT, 11)
        nd2, el2, _ = bset.build_hex_grid_tets(xs, ys, zs_top, lambda i, j, k: True, n_off, e_off)
        all_nodes.extend(nd2); all_elems.extend(el2)
        elsets["fem_top"] = ([n[0] for n in nd2], [e[0] for e in el2])

        pts_dem, phi = build_hcp_z_prism(-0.5 * B_BAR, 0.5 * B_BAR, -0.5 * B_BAR, 0.5 * B_BAR, L1, L1 + LM, r=r)

    bot_nids = [nid for nid, x, y, z in all_nodes if abs(z - 0.0) < 1e-7]
    top_nids = [nid for nid, x, y, z in all_nodes if abs(z - L_TOT) < 1e-7]

    n_steps = 20000
    dt_s = 1.0e-7
    theta_tot = 0.005  # 0.005 rad
    omega = theta_tot / (n_steps * dt_s)  # 2.5 rad/s around Z-axis (axis=3)
    T_ana = GJ_ANA * theta_tot / L_TOT

    kn_base = 2.4516e7 * (r / 0.0007467955)
    kt_use = (0.65 if mode == "sym_match" else 0.40) * kn_base
    rho0_dem = RHO_MAT / max(phi, 0.5)
    sigt_high = 5.0e8

    out = [
        f"// Ch4.5 v2 3D Pure Torsion about Z-axis ({case_name}, mode={mode}) - Verified Native FixBoundary Mode 4 (axis=3)",
        f"// Square bar B=24mm, L=96mm, G=11.2GPa, GJ={GJ_ANA:.5f} Nm^2, theta={theta_tot} rad, T_ana={T_ana:.3f} Nm",
        "*NODE",
    ]
    for nid, x, y, z in all_nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")
    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for eid, a, b, c, d in all_elems:
        out.append(f"{eid}, {a}, {b}, {c}, {d}")
    for sname, (nids, eids) in elsets.items():
        out.append(f"*ELSET,ELSET={sname}\n" + bset.format_id_list(eids))
        out.append(f"*NSET,NSET={sname}\n" + bset.format_id_list(nids))
    out.append("*NSET,NSET=bot_fix\n" + bset.format_id_list(bot_nids))
    out.append("*NSET,NSET=top_twist\n" + bset.format_id_list(top_nids))

    for sname in elsets:
        out.append(bset.material_fem_block(sname, RHO_MAT, E_MAT, NU_MAT, 5.0e8, rigid_like=False).rstrip())

    if len(pts_dem) > 0:
        out.append("*MaterialParticle")
        out.append(
            f"3,{rho0_dem:.6f},2.2,-3,{2.0*r:.9f},{kn_base:.6e},-6,{kt_use:.6e},0.4,-9,0.350,{sigt_high:.6e},0.2,{sigt_high*3:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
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
        # Verified native mode 4 pure rotation around Z-axis (center 0,0,0; vx=0; axis=3)
        f"*FixBoundary=top_twist\n4,{omega:.6f},0,0,0,0,-1,3,",
        "*MonitorNode=top_twist\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=bot_fix\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*UpdateMonitorDataFrequency\n50",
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
        "*OutResultFileFrequency\n2000",
        "*OutPostFormat\nvtk",
        "*OutContinuumStresFileFrequency\n100000000",
        "*UpdateConsoleResultFrequency\n500",
        f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{dt_s:.6e},-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{dt_s:.6e},-17,",
        "*setAccuracy\n1e-15",
        "*Begin",
        f"*step {n_steps}",
        "*End",
    ])
    out_inp.write_text("\n".join(out) + "\n", encoding="utf-8")
    return {"case": case_name, "mode": mode, "n_fem_elems": len(all_elems), "n_dem": len(pts_dem), "omega_rad_s": omega, "T_ana_Nm": round(T_ana, 4), "sha256_12": hashlib.sha256(out_inp.read_bytes()).hexdigest()[:12]}


if __name__ == "__main__":
    metas = []
    metas.append(build_s0_purefem_direct(BUNDLE_V2 / "S0_PureFEM_v2_ct11.inp"))
    for cname, m in [("T0_PureFEM_v2_ct11", "pure_fem"), ("T1_Sym_Raw_v2_ct11", "sym_raw"), ("T2_Sym_Match_v2_ct11", "sym_match")]:
        metas.append(build_torsion_z_v2(cname, BUNDLE_V2 / f"{cname}.inp", m))

    bat = ["@echo off", "REM V100 (ctype=11) v2 Patch: Exact S0_PureFEM + Native Mode-4 Z-Axis Pure Torsion (T0/T1/T2)", ""]
    for m in metas:
        bat.append(f"echo === Running {m['case']} on V100 ===")
        bat.append(f"FemDem.exe {m['case']}.inp")
    bat.append("echo ALL 4 V2 CASES COMPLETED!")
    bat.append("pause")
    (BUNDLE_V2 / "RUN_V2_V100.bat").write_text("\n".join(bat) + "\n", encoding="utf-8")
    (BUNDLE_V2 / "manifest_v2.json").write_text(json.dumps(metas, indent=2, ensure_ascii=False), encoding="utf-8")
    for m in metas:
        print("Generated:", m)
