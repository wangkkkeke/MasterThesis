# -*- coding: utf-8 -*-
"""
Stage 3d — D3 Quasi-Static Three-Point Bending Equilibrium & Rate-Sensitivity Builder
Generates:
  1. Cornejo_stage3d_PureFEM_ref.inp  : Matched pure-FEM 3PB elastic reference (vy=-0.05 m/s, head_gap=0.020 mm)
  2. Cornejo_stage3d_D3a_vy0p05.inp   : Symbiotic HCP at vy = -0.05 m/s (target net deflection = 0.100 mm -> load duration 2.0 ms ~ 3.2 T1)
  3. Cornejo_stage3d_D3b_vy0p02.inp   : Symbiotic HCP at vy = -0.02 m/s (target net deflection = 0.100 mm -> load duration 5.0 ms ~ 8.0 T1)
Optional CLI argument: [kn_scale=1.0] [head_gap_mm=0.100] [dt_est=1.47e-8]
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

TEAM_ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
TOOLS_DIR = TEAM_ROOT / "tools"
sys.path.insert(0, str(TOOLS_DIR))
from msh2_to_femdem_inp import parse_msh2, write_id_rows  # noqa: E402

STAGE3D_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage3d_zerogap_probe"
sys.path.insert(0, str(STAGE3D_DIR))
from build_stage3d_D2_hcp import (  # noqa: E402
    E_TARGET,
    NU_TARGET,
    RHO_SPEC,
    SRC_MSH,
    build_clean_continuum_mesh,
    generate_hcp_cornejo,
    write_symbiotic_inp,
)

D3_DIR = STAGE3D_DIR / "D3_quasistatic_b1116"


def write_pure_fem_ref(out_path: Path, head_gap: float, vy_head: float, n_steps: int, out_vtk_freq: int, mon_freq: int) -> dict:
    nodes_raw, phys_names, elems_by_phys = parse_msh2(SRC_MSH)
    name_to_tag = {name: tag for tag, name in phys_names.items()}
    lh_tag = name_to_tag["load_head"]
    lh_nids = {nid for conn in elems_by_phys[lh_tag] for nid in conn}
    lh_ymin_old = min(nodes_raw[nid][1] for nid in lh_nids)
    dy_head = (0.060 + head_gap) - lh_ymin_old

    pn_wing = 2.8e8
    pn_pad = 2.8e9
    e_pad = 5.6e10
    nu_pad = 0.30
    k_bulk_wing = E_TARGET / (3.0 * (1.0 - 2.0 * NU_TARGET))
    g_shear_wing = E_TARGET / (2.0 * (1.0 + NU_TARGET))
    k_bulk_pad = e_pad / (3.0 * (1.0 - 2.0 * nu_pad))
    g_shear_pad = e_pad / (2.0 * (1.0 + nu_pad))

    order = ["fem_left", "dem_mid", "fem_right", "support_L", "support_R", "load_head"]
    with out_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// Cornejo G2 Stage 3d — Matched Pure-FEM 3PB Elastic Reference (Build 8.7.97)\n")
        f.write("*NODE\n")
        for nid in sorted(nodes_raw.keys()):
            x, y, z = nodes_raw[nid]
            if nid in lh_nids:
                y = round(y + dy_head, 9)
            f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

        eid = 1
        elsets = {}
        nsets = {}
        for name in order:
            tag = name_to_tag[name]
            f.write(f"*ELEMENT, type=C3D4, ELSET={name}\n")
            eids = []
            ns = set()
            for c0, c1, c2, c3 in elems_by_phys[tag]:
                f.write(f"{eid}, {c0}, {c1}, {c2}, {c3}\n")
                eids.append(eid)
                ns.update((c0, c1, c2, c3))
                eid += 1
            elsets[name] = eids
            nsets[name] = ns

        for name in order:
            f.write(f"*ELSET,ELSET={name}\n")
            write_id_rows(f, elsets[name])
        for name in order:
            f.write(f"*NSET,NSET={name}\n")
            write_id_rows(f, sorted(nsets[name]))

        for reg in ("fem_left", "dem_mid", "fem_right"):
            f.write(f"*Material={reg}\n")
            f.write(
                f"11,{RHO_SPEC:.6g},{E_TARGET:.6e},{NU_TARGET},{pn_wing:.6e},{pn_wing:.6e},30,-7,"
                "0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
            )
            f.write("-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n")
            f.write(f"1,{k_bulk_wing:.7e},{g_shear_wing:.7e}," + ",".join(["0"] * 37) + ",\n")

        for pad in ("support_L", "support_R", "load_head"):
            f.write(f"*Material={pad}\n")
            f.write(
                f"11,7800,{e_pad:.6e},{nu_pad},{pn_pad:.6e},{pn_pad:.6e},0,-7,"
                "1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n"
            )
            f.write("-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n")
            f.write(f"1,{k_bulk_pad:.7e},{g_shear_pad:.7e}," + ",".join(["0"] * 37) + ",\n")

        f.write("*GravitAcc\n0,0,0,\n")
        f.write("*FixBoundary=support_L\n1,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=support_L\n2,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=support_L\n3,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=support_R\n2,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=support_R\n3,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=load_head\n1,0,-1,-2,-3,-4,-5,\n")
        f.write(f"*FixBoundary=load_head\n2,{vy_head},-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=load_head\n3,0,-1,-2,-3,-4,-5,\n")

        f.write("*MonitorNode=load_head\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write("*MonitorNode=support_L\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write("*MonitorNode=support_R\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write(f"*UpdateMonitorDataFrequency\n{mon_freq}\n")

        f.write("*CalulationType\n1\n")
        f.write("*TotalOrIncrementMethod\n1\n")
        f.write("*NumTHMpStep\n0,0,1\n")
        f.write("*DectionContactForce\n1\n")
        f.write("*ContactDetectionAlgorithm\n24\n")
        f.write("*FullContact\n1\n")
        f.write("*MaxCellNum\n0,50000000,-2,-3,-4,-5,-6,\n")
        f.write("*DampNode\n2,0,0.5,\n")
        f.write("*OutRestoreFileFrequency\n100000000\n")
        f.write(f"*OutResultFileFrequency\n{out_vtk_freq}\n")
        f.write("*OutPostFormat\nvtk\n")
        f.write(f"*OutContinuumStresFileFrequency\n{out_vtk_freq}\n")
        f.write("*UpdateConsoleResultFrequency\n1000\n")
        f.write("*TimeStepSize\n1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n")
        f.write("*setAccuracy\n1e-15\n")
        f.write("*Begin\n")
        f.write(f"*step {n_steps}\n")
        f.write("*End\n")
    return {"path": str(out_path), "sha256": hashlib.sha256(out_path.read_bytes()).hexdigest()}


def main() -> None:
    kn_scale = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    head_gap = float(sys.argv[2]) * 1e-3 if len(sys.argv) > 2 else 1.00e-4  # default 0.100 mm
    dt_est = float(sys.argv[3]) if len(sys.argv) > 3 else 1.47e-8
    net_defl_target = 1.00e-4  # 0.100 mm net elastic deflection

    D3_DIR.mkdir(parents=True, exist_ok=True)
    P, r, hcp_stats = generate_hcp_cornejo()
    y_surf_max = hcp_stats["y_surf_max_mm"] * 1e-3
    y_head_bot = round(y_surf_max + head_gap, 9)
    new_nodes, new_elems = build_clean_continuum_mesh(y_head_bot)

    # Pure FEM reference: head_gap_fem = 0.010 mm, vy = -0.05 m/s, net_defl = 0.100 mm -> total stroke 0.110 mm
    # Note: pure FEM includes notch tets (min edge 0.584 mm), we inspect its dt first or give enough steps
    fem_ref_path = D3_DIR / "Cornejo_stage3d_PureFEM_ref.inp"
    fem_info = write_pure_fem_ref(fem_ref_path, head_gap=1.0e-5, vy_head=-0.05, n_steps=200000, out_vtk_freq=25000, mon_freq=200)

    # D3a: vy = -0.05 m/s -> total stroke = head_gap + 0.100 mm
    stroke_total = head_gap + net_defl_target
    steps_d3a = int(math.ceil((stroke_total / 0.05) / dt_est / 10000.0)) * 10000
    d3a_path = D3_DIR / "Cornejo_stage3d_D3a_vy0p05.inp"
    d3a_info = write_symbiotic_inp(
        d3a_path, new_nodes, new_elems, P, r,
        head_gap=head_gap, vy_head=-0.05, n_steps=steps_d3a, out_vtk_freq=25000, mon_freq=250,
    )

    # D3b: vy = -0.02 m/s -> total stroke = head_gap + 0.100 mm
    steps_d3b = int(math.ceil((stroke_total / 0.02) / dt_est / 10000.0)) * 10000
    d3b_path = D3_DIR / "Cornejo_stage3d_D3b_vy0p02.inp"
    d3b_info = write_symbiotic_inp(
        d3b_path, new_nodes, new_elems, P, r,
        head_gap=head_gap, vy_head=-0.02, n_steps=steps_d3b, out_vtk_freq=50000, mon_freq=500,
    )

    # Apply optional kn_scale if != 1.0
    if abs(kn_scale - 1.0) > 1e-9:
        kn_new = (math.pi * r * E_TARGET / 2.0) * kn_scale
        kt_new = kn_new / 2.5
        for p in (d3a_path, d3b_path):
            txt = p.read_text(encoding="utf-8")
            kn_old = math.pi * r * E_TARGET / 2.0
            kt_old = kn_old / 2.5
            txt = txt.replace(f"{kn_old:.6e},-6,{kt_old:.6e}", f"{kn_new:.6e},-6,{kt_new:.6e}")
            p.write_text(txt, encoding="utf-8", newline="\n")

    meta = {"kn_scale": kn_scale, "head_gap_mm": head_gap * 1e3, "fem_ref": fem_info, "d3a": d3a_info, "d3b": d3b_info, "steps_d3a": steps_d3a, "steps_d3b": steps_d3b}
    (D3_DIR / "D3_build_manifest.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(meta, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
