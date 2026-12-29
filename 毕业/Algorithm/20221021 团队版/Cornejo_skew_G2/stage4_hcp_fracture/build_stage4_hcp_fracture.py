# -*- coding: utf-8 -*-
"""
Stage 4 — Formal Symbiotic HCP 3D Mixed-Mode (I+III) Helical Fracture Builder
Builds on Stage 3d D3a PASS configuration (Build 8.7.97, vy = -0.05 m/s, head_gap = 0.060 mm):
  1. Cornejo_stage4_S4a_skew45_sigt40MPa.inp : gamma = 45 deg skew notch (Mode I+III helical twist)
  2. Cornejo_stage4_S4b_modeI_gamma0_sigt40MPa.inp : gamma = 0 deg straight notch (Pure Mode I control)
Material parameters (zero empirical tuning):
  - E = 28 GPa, nu = 0.38, rho = 2400 kg/m3
  - kn = pi * r * E / 2 = 3.8906e7 N/m, kt = kn / 2.5 = 1.5562e7 N/m
  - sig_t = 40.0 MPa (= Cornejo §6.3 f_t), tau_s = 3 * sig_t = 120.0 MPa (Rankine tension-dominant)
  - mu = 0.4, zeta = 0.3, mu_r = 0.25, local_damp = 0.7, mom = 0
  - *step 520000 (total stroke = 0.380 mm, net deflection = 0.320 mm -> well past ~0.19 mm peak)
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

TEAM_ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
TOOLS_DIR = TEAM_ROOT / "tools"
STAGE3D_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage3d_zerogap_probe"
sys.path.insert(0, str(TOOLS_DIR))
sys.path.insert(0, str(STAGE3D_DIR))

from msh2_to_femdem_inp import write_id_rows  # noqa: E402
from build_stage3d_D2_hcp import (  # noqa: E402
    A_NOTCH,
    B_THICK,
    DEM_HALF,
    E_TARGET,
    H_BEAM,
    IFACE_GAP,
    NU_TARGET,
    RHO_SPEC,
    W_NOTCH,
    build_clean_continuum_mesh,
)

STAGE4_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage4_hcp_fracture"


def generate_hcp_notched(gamma_deg: float) -> tuple[np.ndarray, float, dict]:
    k_half = 19
    n_x_intervals = 2 * k_half
    r = (2.0 * DEM_HALF - 2.0 * IFACE_GAP) / (2.0 + n_x_intervals * math.sqrt(3.0))
    a = 2.0 * r
    c = a * math.sqrt(8.0 / 3.0)

    e1 = np.array([0.0, 0.0, 1.0])
    e2 = np.array([1.0, 0.0, 0.0])
    e3 = np.array([0.0, 1.0, 0.0])

    a1 = a * e1
    a2 = a * (-0.5 * e1 + (math.sqrt(3.0) / 2.0) * e2)
    a3 = c * e3
    basis2 = (2.0 / 3.0) * a1 + (1.0 / 3.0) * a2 + 0.5 * a3

    layer_dy = 0.5 * c
    n_layers = int(math.floor((H_BEAM - 2.0 * IFACE_GAP - 2.0 * r) / layer_dy)) + 1
    if n_layers % 2 == 0:
        n_layers -= 1
    y_span = 2.0 * r + (n_layers - 1) * layer_dy
    y_bottom_center = 0.5 * (H_BEAM - y_span) + r

    pts_list = []
    k_y_cells = (n_layers + 1) // 2
    for ky in range(-2, k_y_cells + 2):
        for jx in range(-k_half - 3, k_half + 4):
            for iz in range(-35, 36):
                base = iz * a1 + jx * a2 + ky * a3 + np.array([0.0, y_bottom_center, 0.0])
                pts_list.append(base)
                pts_list.append(base + basis2)

    P = np.array(pts_list, dtype=float)
    eps = 1e-11
    mask_box = (
        (P[:, 0] - r >= -DEM_HALF + IFACE_GAP - eps)
        & (P[:, 0] + r <= DEM_HALF - IFACE_GAP + eps)
        & (P[:, 1] - r >= 0.0 - eps)
        & (P[:, 1] + r <= H_BEAM + eps)
        & (P[:, 2] - r >= -0.5 * B_THICK + IFACE_GAP - eps)
        & (P[:, 2] + r <= 0.5 * B_THICK - IFACE_GAP + eps)
    )
    P = P[mask_box]
    P = np.unique(np.round(P, 12), axis=0)

    # Notch normal in (x,z) for H+: centerline x_c(z) = -z * tan(gamma) -> x*cos(gamma) + z*sin(gamma) = 0
    gam = math.radians(gamma_deg)
    d_perp = np.abs(P[:, 0] * math.cos(gam) + P[:, 2] * math.sin(gam))
    dx_slot = np.maximum(0.0, d_perp - 0.5 * W_NOTCH)
    dy_slot = np.maximum(0.0, P[:, 1] - A_NOTCH)
    dist_to_notch = np.hypot(dx_slot, dy_slot)
    n_before = len(P)
    P = P[dist_to_notch >= r - 1e-9]

    tree = cKDTree(P)
    pairs = tree.query_pairs(2.0 * r * 1.005, output_type="ndarray")
    dists = np.linalg.norm(P[pairs[:, 0]] - P[pairs[:, 1]], axis=1)
    n_ov = int(np.sum(dists < 2.0 * r * 0.999999))

    parent = list(range(len(P)))

    def find(u: int) -> int:
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for u, v in pairs:
        ru, rv = find(int(u)), find(int(v))
        if ru != rv:
            parent[rv] = ru
    comp = Counter(find(i) for i in range(len(P)))
    assert n_ov == 0 and len(comp) == 1

    gL = (P[:, 0] + DEM_HALF) - r
    gR = (DEM_HALF - P[:, 0]) - r
    y_surf_max = float((P[:, 1] + r).max())
    stats = {
        "gamma_deg": gamma_deg,
        "r_m": r,
        "N_total": int(len(P)),
        "N_carved": int(n_before - len(P)),
        "N_bonds": int(len(pairs)),
        "n_overlap": n_ov,
        "n_components": len(comp),
        "gap_min_L_um": float(gL.min() * 1e6),
        "gap_min_R_um": float(gR.min() * 1e6),
        "y_surf_max_mm": y_surf_max * 1e3,
    }
    return P, r, stats


def write_fracture_inp(
    out_path: Path,
    new_nodes: dict[int, tuple[float, float, float]],
    new_elems: dict[str, list[tuple[int, int, int, int]]],
    P: np.ndarray,
    r: float,
    gamma_deg: float,
    sig_t: float,
    tau_s: float,
    head_gap: float = 6.0e-5,
    vy_head: float = -0.05,
    n_steps: int = 520000,
    out_vtk_freq: int = 20000,
    mon_freq: int = 250,
) -> dict:
    dx = 2.0 * r
    kn = math.pi * r * E_TARGET / 2.0
    kt = kn / 2.5
    pn_wing = 2.8e8
    pn_pad = 2.8e9
    e_pad = 5.6e10
    nu_pad = 0.30
    k_bulk_wing = E_TARGET / (3.0 * (1.0 - 2.0 * NU_TARGET))
    g_shear_wing = E_TARGET / (2.0 * (1.0 + NU_TARGET))
    k_bulk_pad = e_pad / (3.0 * (1.0 - 2.0 * nu_pad))
    g_shear_pad = e_pad / (2.0 * (1.0 + nu_pad))

    with out_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(f"// Cornejo G2 Stage 4 — Formal 3D Symbiotic HCP Fracture (gamma={gamma_deg} deg, Build 8.7.97)\n")
        f.write(f"// N={len(P)}, r={r:.9f}m, sig_t={sig_t:.3e}Pa, tau_s={tau_s:.3e}Pa, vy={vy_head}m/s, step={n_steps}\n")
        f.write("*NODE\n")
        for nid in sorted(new_nodes.keys()):
            x, y, z = new_nodes[nid]
            f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

        eid = 1
        elsets: dict[str, list[int]] = {}
        nsets: dict[str, set[int]] = {}
        for name in ["fem_left", "fem_right", "support_L", "support_R", "load_head"]:
            f.write(f"*ELEMENT, type=C3D4, ELSET={name}\n")
            eids = []
            ns = set()
            for c0, c1, c2, c3 in new_elems[name]:
                f.write(f"{eid}, {c0}, {c1}, {c2}, {c3}\n")
                eids.append(eid)
                ns.update((c0, c1, c2, c3))
                eid += 1
            elsets[name] = eids
            nsets[name] = ns

        for name in ["fem_left", "fem_right", "support_L", "support_R", "load_head"]:
            f.write(f"*ELSET,ELSET={name}\n")
            write_id_rows(f, elsets[name])
        for name in ["fem_left", "fem_right", "support_L", "support_R", "load_head"]:
            f.write(f"*NSET,NSET={name}\n")
            write_id_rows(f, sorted(nsets[name]))

        for wing in ("fem_left", "fem_right"):
            f.write(f"*Material={wing}\n")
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

        sentinels = ",".join(str(-k) for k in range(17, 40))
        f.write("*MaterialParticle\n")
        f.write(
            f"3,{RHO_SPEC:.6g},2.2,-3,{dx:.9f},{kn:.6e},-6,{kt:.6e},0.4,-9,0.3,{sig_t:.6e},0.2,{tau_s:.6e},0.25,0.7,0,{sentinels},\n"
        )

        f.write("*ParticleElement\n")
        for x, y, z in P:
            f.write(f"{x:.12g},{y:.12g},{z:.12g},{r:.10g},0,0,0,0,0,-9\n")

        f.write("*GravitAcc\n0,0,0,\n")
        f.write("*AdaptConvertCriterion\n0\n")
        f.write("*DamageCriticalValue\n0.99\n")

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
        f.write("*MaxContactNumber1Elem\n0,300,-2,-3,-4,-5,-6,\n")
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
    STAGE4_DIR.mkdir(parents=True, exist_ok=True)
    head_gap = 6.0e-5  # 60 um verified zero-welding gap

    # 1. S4a: gamma = 45 deg skew notch (Mode I+III helical fracture)
    P45, r45, st45 = generate_hcp_notched(45.0)
    y_head_45 = round(st45["y_surf_max_mm"] * 1e-3 + head_gap, 9)
    nn45, ne45 = build_clean_continuum_mesh(y_head_45)
    s4a_dir = STAGE4_DIR / "S4a_skew45_sigt40MPa_b1116"
    s4a_dir.mkdir(parents=True, exist_ok=True)
    s4a_info = write_fracture_inp(
        s4a_dir / "Cornejo_stage4_S4a_skew45_sigt40MPa.inp",
        nn45, ne45, P45, r45,
        gamma_deg=45.0, sig_t=40.0e6, tau_s=120.0e6,
        head_gap=head_gap, vy_head=-0.05, n_steps=520000, out_vtk_freq=20000, mon_freq=250,
    )

    # 2. S4b: gamma = 0 deg straight notch (Pure Mode I internal control)
    P0, r0, st0 = generate_hcp_notched(0.0)
    y_head_0 = round(st0["y_surf_max_mm"] * 1e-3 + head_gap, 9)
    nn0, ne0 = build_clean_continuum_mesh(y_head_0)
    s4b_dir = STAGE4_DIR / "S4b_modeI_gamma0_sigt40MPa_b1116"
    s4b_dir.mkdir(parents=True, exist_ok=True)
    s4b_info = write_fracture_inp(
        s4b_dir / "Cornejo_stage4_S4b_modeI_gamma0_sigt40MPa.inp",
        nn0, ne0, P0, r0,
        gamma_deg=0.0, sig_t=40.0e6, tau_s=120.0e6,
        head_gap=head_gap, vy_head=-0.05, n_steps=520000, out_vtk_freq=20000, mon_freq=250,
    )

    manifest = {"S4a_skew45": {"stats": st45, "deck": s4a_info}, "S4b_gamma0": {"stats": st0, "deck": s4b_info}}
    (STAGE4_DIR / "Stage4_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
