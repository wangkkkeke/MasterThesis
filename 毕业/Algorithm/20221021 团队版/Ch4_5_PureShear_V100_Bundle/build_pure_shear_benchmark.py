# -*- coding: utf-8 -*-
"""
Chapter 4.5 Benchmark: 3D Cross-Interface Simple Shear / Tangential Force-Transfer Benchmark
(Pure FEM vs. Symbiotic Raw vs. Symbiotic Shear-Matched, V100 ctype=11).

Uses 100% verified translational *FixBoundary (mode 1/2/3) — zero risk!
Geometry: 48 x 48 x 60 mm^3 3-layer stack along Y:
  - Bottom FEM: y in [0, 20] mm
  - Middle HCP DEM shear core: y in [20, 40] mm (dual horizontal interfaces at y = 20, 40 mm)
  - Top FEM: y in [40, 60] mm
Loading:
  - Bottom face (y = 0): fixed (ux = uy = uz = 0)
  - Top face (y = 60 mm): prescribed horizontal tangential displacement dx = +30 um (vx > 0, uy = uz = 0)
Analytical Solution (3D Linear Elasticity Simple Shear):
  - Shear modulus G = E / (2*(1+nu)) = 11.2 GPa (E = 28 GPa, nu = 0.25)
  - Nominal shear strain gamma = dx / H = 30e-6 / 0.060 = 500e-6 rad
  - Analytical shear force V_ana = G * A * gamma = 11.2e9 * (0.048^2) * 500e-6 = 12,902.4 N (12.902 kN)
"""
import hashlib, json, math, sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(BASE / "Ch4_4_Itasca_Settlement"))
import build_settlement_benchmark as bset

# v2: v1 left a 2.28 mm void above the HCP stack, so the top FEM face
# (y = 40 mm) sat outside the solver face-bond window (center distance <= 1.05 r).
# The top block was kinematically driven but mechanically disconnected.
BUNDLE = BASE / "Ch4_5_PureShear_V100_Bundle_v2"
BUNDLE.mkdir(parents=True, exist_ok=True)
FACE_BOND_FACTOR = 1.05

B_X, B_Z = 0.048, 0.048
H1, HM, H2 = 0.020, 0.020, 0.020
H_TOT = H1 + HM + H2
E_MAT, NU_MAT, RHO_MAT = 28.0e9, 0.25, 2400.0
G_MAT = E_MAT / (2.0 * (1.0 + NU_MAT))  # 11.2 GPa
DX_TOT = 0.000030  # 30 um -> gamma = 500 urad
V_ANA = G_MAT * (B_X * B_Z) * (DX_TOT / H_TOT)  # 12902.4 N


def build_hcp_shear_layer(x0, x1, y0, y1, z0, z1, r=0.0015):
    # 25 um is only the clearance to whichever wall the generator can actually reach.
    # HCP layer spacing cannot be compressed (spheres already touch), so the top
    # remainder is closed later by moving the upper FEM face, not by shrinking dy.
    gap = 0.000025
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
    assert len(cKDTree(pts).query_pairs(r=2.0 * r * 0.999)) == 0, "HCP overlap!"
    phi = len(pts) * (4.0 / 3.0 * math.pi * r**3) / ((x1 - x0) * (y1 - y0) * (z1 - z0))
    return pts, phi


def build_shear_case(case_name: str, out_inp: Path, mode: str) -> dict:
    r = 0.0015
    xs = np.linspace(-0.5 * B_X, 0.5 * B_X, 13)
    zs = np.linspace(-0.5 * B_Z, 0.5 * B_Z, 13)
    all_nodes, all_elems, elsets = [], [], {}
    n_off, e_off = 0, 0
    pts_dem, phi = np.zeros((0, 3)), 0.74
    y_face_top = H1 + HM
    n_bot = n_top = 0
    d_bot = d_top = 0.0

    if mode == "pure_fem":
        ys = np.linspace(0.0, H_TOT, 16)
        nd, el, _ = bset.build_hex_grid_tets(xs, ys, zs, lambda i, j, k: True, n_off, e_off)
        all_nodes.extend(nd); all_elems.extend(el)
        elsets["fem_block"] = ([n[0] for n in nd], [e[0] for e in el])
    else:
        ys_bot = np.linspace(0.0, H1, 6)
        nd1, el1, _ = bset.build_hex_grid_tets(xs, ys_bot, zs, lambda i, j, k: True, n_off, e_off)
        all_nodes.extend(nd1); all_elems.extend(el1)
        elsets["fem_bot"] = ([n[0] for n in nd1], [e[0] for e in el1])
        n_off += len(nd1); e_off += len(el1)

        pts_dem, phi = build_hcp_shear_layer(-0.5 * B_X, 0.5 * B_X, H1, H1 + HM, -0.5 * B_Z, 0.5 * B_Z, r=r)
        # Seat the upper FEM face on the actual top sphere layer.
        # v1 used y = 40 mm and left a 2.28 mm gap: center distance 3.78 mm
        # > 1.05 r = 1.575 mm, so dem_fembond_build created no top-interface bonds.
        y_face_top = float(pts_dem[:, 1].max() + r + 0.000025)
        y_face_bot = H1
        d_bot = float(pts_dem[:, 1].min() - y_face_bot)
        d_top = float(y_face_top - pts_dem[:, 1].max())
        bond_max = FACE_BOND_FACTOR * r
        if not (r < d_bot <= bond_max and r < d_top <= bond_max):
            raise RuntimeError(
                f"interface center distance outside face-bond window: "
                f"d_bot={d_bot*1e3:.4f} mm, d_top={d_top*1e3:.4f} mm, "
                f"window=({r*1e3:.4f}, {bond_max*1e3:.4f}] mm"
            )
        n_bot = int(np.sum(np.abs(pts_dem[:, 1] - pts_dem[:, 1].min()) < 1e-9))
        n_top = int(np.sum(np.abs(pts_dem[:, 1] - pts_dem[:, 1].max()) < 1e-9))
        if n_bot < 10 or n_top < 10:
            raise RuntimeError(f"interface layer too sparse: n_bot={n_bot}, n_top={n_top}")

        ys_top = np.linspace(y_face_top, H_TOT, 6)
        nd2, el2, _ = bset.build_hex_grid_tets(xs, ys_top, zs, lambda i, j, k: True, n_off, e_off)
        all_nodes.extend(nd2); all_elems.extend(el2)
        elsets["fem_top"] = ([n[0] for n in nd2], [e[0] for e in el2])

    bot_nids = [nid for nid, x, y, z in all_nodes if abs(y - 0.0) < 1e-7]
    top_nids = [nid for nid, x, y, z in all_nodes if abs(y - H_TOT) < 1e-7]

    n_steps = 20000
    dt_s = 1.5e-7
    vx_load = DX_TOT / (n_steps * dt_s)  # 0.01 m/s gentle quasi-static shear

    # DEM parameters:
    # SH1_Sym_Raw uses standard uncalibrated P1 raw kn/kt; SH2_Sym_Match scales kt/kn to match macro G = 11.2 GPa
    kn_raw = 3.2846e7 * (r / 0.0007467955)
    kt_raw = 0.40 * kn_raw
    kn_match = 1.65e7 * (r / 0.0007467955)
    kt_match = 0.40 * kn_match

    kn_use = kn_match if mode == "sym_match" else kn_raw
    kt_use = kt_match if mode == "sym_match" else kt_raw
    rho0_dem = RHO_MAT / max(phi, 0.5)
    sigt_high = 5.0e8

    out = [
        f"// Ch4.5 3D Cross-Interface Simple Shear Benchmark ({case_name}, mode={mode})",
        f"// Block: 48x48x60mm, upper FEM face seated at y={y_face_top*1e3:.3f} mm, G=11.2GPa, dx=30um, V_ana={V_ANA:.2f} N",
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
    out.append("*NSET,NSET=top_shear\n" + bset.format_id_list(top_nids))

    for sname in elsets:
        out.append(bset.material_fem_block(sname, RHO_MAT, E_MAT, NU_MAT, 5.0e8, rigid_like=False).rstrip())

    if len(pts_dem) > 0:
        out.append("*MaterialParticle")
        out.append(
            f"3,{rho0_dem:.6f},2.2,-3,{2.0*r:.9f},{kn_use:.6e},-6,{kt_use:.6e},0.4,-9,0.400,{sigt_high:.6e},0.2,{sigt_high*3:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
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
        f"*FixBoundary=top_shear\n1,{vx_load:.8g},-1,-2,-3,-4,-5,",
        "*FixBoundary=top_shear\n2,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=top_shear\n3,0,-1,-2,-3,-4,-5,",
        "*MonitorNode=top_shear\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=bot_fix\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*UpdateMonitorDataFrequency\n50",
        "*DampNode\n2,0,0.18,",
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
    return {
        "case": case_name, "mode": mode, "n_fem_elems": len(all_elems), "n_dem": len(pts_dem),
        "phi": round(phi, 5), "kn_use": round(kn_use, 1), "kt_use": round(kt_use, 1),
        "y_face_top_mm": round(y_face_top * 1e3, 4),
        "d_bot_mm": round(d_bot * 1e3, 4), "d_top_mm": round(d_top * 1e3, 4),
        "n_layer_bot": n_bot, "n_layer_top": n_top,
        "V_ana_N": round(V_ANA, 2), "sha256_12": hashlib.sha256(out_inp.read_bytes()).hexdigest()[:12],
    }


if __name__ == "__main__":
    metas = []
    for cname, m in [
        ("SH0_PureFEM_ct11", "pure_fem"),
        ("SH1_Sym_Raw_ct11", "sym_raw"),
        ("SH2_Sym_Match_ct11", "sym_match"),
    ]:
        metas.append(build_shear_case(cname, BUNDLE / f"{cname}.inp", m))
    bat = ["@echo off", "REM Ch4.5 3D Pure Shear Tangential Transfer Benchmark - V100 (ctype=11)", ""]
    for m in metas:
        bat.append(f"echo === Running {m['case']} on V100 ===")
        bat.append(f"FemDem.exe {m['case']}.inp")
    bat.append("echo ALL 3 PURE SHEAR CASES COMPLETED!")
    bat.append("pause")
    (BUNDLE / "RUN_CH4_5_SHEAR_V100.bat").write_text("\n".join(bat) + "\n", encoding="utf-8")
    (BUNDLE / "manifest_shear.json").write_text(json.dumps(metas, indent=2, ensure_ascii=False), encoding="utf-8")
    for m in metas:
        print("Generated:", m)
