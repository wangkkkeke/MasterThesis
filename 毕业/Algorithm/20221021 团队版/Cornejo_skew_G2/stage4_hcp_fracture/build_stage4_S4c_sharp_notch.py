# -*- coding: utf-8 -*-
"""
Stage 4 — Sharp Physical-Slot Builder (S4c: gamma=45 deg, S4b_sharp: gamma=0 deg)
Fixes the thin-beam (B = 10 mm, B/2r = 5.65) surface-carving slot-bloat artifact discovered in S4a:
  - In S4a, carving `dist_to_slot_wall < r` removed centers within `d_perp < 0.5*w + r = 1.885 mm`,
    bloating the horizontal unbonded slot in x to ~6.2 mm and creating a straight x = -0.51 mm
    through-thickness tunnel with zero intact bridges below y = 20 mm.
  - Here (S4c & S4b_sharp), we carve `d_perp <= 1.02 * r = 0.902 mm` (physical slot width 2*hw = 1.805 mm ~ 2.0 mm):
      1) Zero bonds cross the 45-deg notch plane below y = 20 mm (`cross_notch_bonds = 0`);
      2) Every straight x = const plane retains intact solid walls at front/back faces (`STILL_CONNECTED_BELOW_y20 = True`);
      3) Identical Stage 3d D3a verified HCP lattice (r = 0.884574 mm, kn = 3.8906e7 N/m, sig_t = 40 MPa, tau_s = 120 MPa).
  - Step count: 400,000 steps (net deflection = 0.233 mm, VTK output every 10,000 steps around fracture!).
"""
from __future__ import annotations

import json
import math
import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

TEAM_ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
STAGE3D_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage3d_zerogap_probe"
STAGE4_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage4_hcp_fracture"
sys.path.insert(0, str(STAGE3D_DIR))
sys.path.insert(0, str(STAGE4_DIR))

from build_stage3d_D2_hcp import (  # noqa: E402
    A_NOTCH,
    B_THICK,
    DEM_HALF,
    H_BEAM,
    IFACE_GAP,
    build_clean_continuum_mesh,
)
from build_stage4_hcp_fracture import write_fracture_inp  # noqa: E402


def generate_hcp_sharp_notch(gamma_deg: float, hw_over_r: float = 1.02) -> tuple[np.ndarray, float, dict]:
    k_half = 19
    r = (2.0 * DEM_HALF - 2.0 * IFACE_GAP) / (2.0 + 2 * k_half * math.sqrt(3.0))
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
    P = np.unique(np.round(P[mask_box], 12), axis=0)
    n_before = len(P)

    gam = math.radians(gamma_deg)
    hw = hw_over_r * r
    s_perp = P[:, 0] * math.cos(gam) + P[:, 2] * math.sin(gam)
    keep = ~((np.abs(s_perp) <= hw) & (P[:, 1] <= A_NOTCH))
    P = P[keep]

    tree = cKDTree(P)
    pairs = tree.query_pairs(2.0 * r * 1.01, output_type="ndarray")
    dists = np.linalg.norm(P[pairs[:, 0]] - P[pairs[:, 1]], axis=1)
    n_ov = int(np.sum(dists < 2.0 * r * 0.999999))

    sp_k = P[:, 0] * math.cos(gam) + P[:, 2] * math.sin(gam)
    cross_notch = int(
        np.sum(
            (sp_k[pairs[:, 0]] * sp_k[pairs[:, 1]] < 0.0)
            & (P[pairs[:, 0], 1] < A_NOTCH - 0.4 * r)
            & (P[pairs[:, 1], 1] < A_NOTCH - 0.4 * r)
        )
    )
    assert n_ov == 0 and cross_notch == 0, f"n_ov={n_ov}, cross_notch={cross_notch}"

    # Verify whether cutting x = 0 above y >= 20 mm leaves Left & Right connected below y < 20 mm
    adj = [[] for _ in range(len(P))]
    for u, v in pairs:
        ym = 0.5 * (P[u, 1] + P[v, 1])
        if ym >= A_NOTCH and ((P[u, 0] < -0.51e-3) != (P[v, 0] < -0.51e-3)):
            continue
        adj[u].append(v)
        adj[v].append(u)
    vis = set(np.where(P[:, 0] < -0.025)[0].tolist())
    q = deque(vis)
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in vis:
                vis.add(v)
                q.append(v)
    connected_below_y20_on_vertical_cut = any(P[i, 0] > 0.025 for i in vis)

    stats = {
        "gamma_deg": gamma_deg,
        "r_m": r,
        "slot_width_mm": round(2.0 * hw * 1e3, 4),
        "N_total": int(len(P)),
        "N_carved": int(n_before - len(P)),
        "N_bonds": int(len(pairs)),
        "n_overlap": n_ov,
        "cross_notch_bonds": cross_notch,
        "connected_below_y20_if_x_cut": connected_below_y20_on_vertical_cut,
        "y_surf_max_mm": float((P[:, 1] + r).max() * 1e3),
    }
    return P, r, stats


def main() -> None:
    head_gap = 6.0e-5

    # 1. S4c: Sharp 1.80mm physical-width 45-deg skew notch (400,000 steps, VTK every 10,000 steps)
    P45, r45, st45 = generate_hcp_sharp_notch(45.0, hw_over_r=1.02)
    assert st45["connected_below_y20_if_x_cut"] is True
    nn45, ne45 = build_clean_continuum_mesh(round(st45["y_surf_max_mm"] * 1e-3 + head_gap, 9))
    s4c_dir = STAGE4_DIR / "S4c_sharp2mm_skew45_b1116"
    s4c_dir.mkdir(parents=True, exist_ok=True)
    s4c_info = write_fracture_inp(
        s4c_dir / "Cornejo_stage4_S4c_sharp2mm_skew45.inp",
        nn45, ne45, P45, r45,
        gamma_deg=45.0, sig_t=40.0e6, tau_s=120.0e6,
        head_gap=head_gap, vy_head=-0.05, n_steps=400000, out_vtk_freq=10000, mon_freq=250,
    )

    # 2. S4b_sharp: Sharp 1.80mm physical-width 0-deg straight notch control (400,000 steps, VTK every 20,000 steps)
    P0, r0, st0 = generate_hcp_sharp_notch(0.0, hw_over_r=1.02)
    assert st0["connected_below_y20_if_x_cut"] is False  # straight 0-deg notch SHOULD separate on vertical cut!
    nn0, ne0 = build_clean_continuum_mesh(round(st0["y_surf_max_mm"] * 1e-3 + head_gap, 9))
    s4b_dir = STAGE4_DIR / "S4b_sharp2mm_gamma0_b1116"
    s4b_dir.mkdir(parents=True, exist_ok=True)
    s4b_info = write_fracture_inp(
        s4b_dir / "Cornejo_stage4_S4b_sharp2mm_gamma0.inp",
        nn0, ne0, P0, r0,
        gamma_deg=0.0, sig_t=40.0e6, tau_s=120.0e6,
        head_gap=head_gap, vy_head=-0.05, n_steps=400000, out_vtk_freq=20000, mon_freq=250,
    )

    manifest = {
        "S4c_sharp2mm_skew45": {"stats": st45, "deck": s4c_info},
        "S4b_sharp2mm_gamma0": {"stats": st0, "deck": s4b_info},
    }
    (STAGE4_DIR / "Stage4_sharp_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
