# -*- coding: utf-8 -*-
"""
Stage 3d — D2 Symbiotic HCP Builder for Cornejo_skew_G2 (Build 8.7.97)
Replaces broken *MaterialSph+*excavate (which left 1.0 mm air gap at x=+-30 mm)
with explicit zero-overlap 12-coordinated HCP *ParticleElement + *MaterialParticle:
  - Bilateral lateral interfaces (x = -0.030 m, +0.030 m): exact 5.0 um clearance -> v=2.2 bond_fem coupling
  - Top indenter (load_head): +150.0 um (0.150 mm > 0.1 r) clearance -> 0 bond_fem on indenter, pure penalty contact
  - Skew notch (H+: xc(z) = -z, gamma=45 deg, a=20 mm, w=2 mm): exact geometric exclusion
  - Physical stiffness: kn = pi * r * E / 2 = 3.8906e7 N/m, kt = kn / 2.5 = 1.5562e7 N/m, dx = 2r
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
sys.path.insert(0, str(TOOLS_DIR))
from msh2_to_femdem_inp import parse_msh2, write_id_rows  # noqa: E402

SRC_MSH = TEAM_ROOT / "Cornejo_skew_G2" / "v01_baseline" / "cornejo_skew_v01.msh"
STAGE3D_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage3d_zerogap_probe"
D2_DIR = STAGE3D_DIR / "D2_hcp_cal_b1116"
B1116_DIR = TEAM_ROOT / "团队版-2026-11-16"

# Geometry constants (SI)
L_SPAN = 0.240
H_BEAM = 0.060
B_THICK = 0.010
DEM_HALF = 0.030
A_NOTCH = 0.020
W_NOTCH = 0.002
IFACE_GAP = 5.0e-6       # 5.0 um at x = +-0.030 m -> inside bond_fem capture window
HEAD_GAP = 1.50e-4       # 150.0 um above top sphere surface -> outside bond_fem capture window
E_TARGET = 2.8e10        # 28 GPa
NU_TARGET = 0.38
RHO_SPEC = 2400.0


def generate_hcp_cornejo() -> tuple[np.ndarray, float, dict]:
    """
    Generate exact 12-coordinated HCP lattice with:
      e3 = [0, 1, 0] (horizontal basal planes -> perfectly flat top & bottom layers!)
      e1 = [0, 0, 1] (close-packed rows along z)
      e2 = [1, 0, 0] (row spacing sqrt(3)*r along x)
    Choose K_half = 19 -> 2*K_half = 38 intervals of sqrt(3)*r across x in [-0.030+5um+r, +0.030-5um-r].
    """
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

    # Number of unit cells along y (each unit cell has 2 layers: A at k*c, B at (k+0.5)*c)
    layer_dy = 0.5 * c  # sqrt(8/3) * r
    n_layers = int(math.floor((H_BEAM - 2.0 * IFACE_GAP - 2.0 * r) / layer_dy)) + 1
    # Prefer odd n_layers so BOTH bottom (l=0) and top (l=n_layers-1) are A-layers with exact bilateral 5um x-columns!
    if n_layers % 2 == 0:
        n_layers -= 1
    y_span = 2.0 * r + (n_layers - 1) * layer_dy
    y_bottom_center = 0.5 * (H_BEAM - y_span) + r

    # Generate candidate lattice points using exact unit-cell vectors A = [a1, a2, a3]
    pts_list = []
    k_y_cells = (n_layers + 1) // 2
    for ky in range(-2, k_y_cells + 2):
        for jx in range(-k_half - 3, k_half + 4):
            for iz in range(-35, 36):
                base = iz * a1 + jx * a2 + ky * a3 + np.array([0.0, y_bottom_center, 0.0])
                pts_list.append(base)
                pts_list.append(base + basis2)

    P = np.array(pts_list, dtype=float)
    # Clip to DEM outer box with 5um margin on x, z and [y_bottom_center, top]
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

    # Carve 45-degree skew notch (H+: centerline x_c(z) = -z => |x + z|/sqrt(2) <= W_NOTCH/2, 0 <= y <= A_NOTCH)
    d_perp = np.abs(P[:, 0] + P[:, 2]) / math.sqrt(2.0)
    dx_slot = np.maximum(0.0, d_perp - 0.5 * W_NOTCH)
    dy_slot = np.maximum(0.0, P[:, 1] - A_NOTCH)
    dist_to_notch = np.hypot(dx_slot, dy_slot)
    mask_outside_notch = dist_to_notch >= r - 1e-9
    n_before_notch = len(P)
    P = P[mask_outside_notch]

    # Audit neighborhood, overlaps, coordination, connectivity
    tree = cKDTree(P)
    pairs = tree.query_pairs(2.0 * r * 1.005, output_type="ndarray")
    dists = np.linalg.norm(P[pairs[:, 0]] - P[pairs[:, 1]], axis=1)
    n_ov = int(np.sum(dists < 2.0 * r * 0.999999))
    cn = np.zeros(len(P), dtype=int)
    np.add.at(cn, pairs[:, 0], 1)
    np.add.at(cn, pairs[:, 1], 1)

    is_bnd = (
        (np.abs(P[:, 0]) >= DEM_HALF - 3.05 * r)
        | (P[:, 1] <= 3.05 * r)
        | (P[:, 1] >= H_BEAM - 3.05 * r)
        | (np.abs(P[:, 2]) >= 0.5 * B_THICK - 3.05 * r)
        | (dist_to_notch[mask_outside_notch] <= 3.05 * r)
    )
    interior = ~is_bnd

    # Connected components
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

    gL = (P[:, 0] + DEM_HALF) - r
    gR = (DEM_HALF - P[:, 0]) - r
    y_surf_max = float((P[:, 1] + r).max())
    y_surf_min = float((P[:, 1] - r).min())
    top_pad_mask = (np.abs(P[:, 0]) <= 0.003) & ((y_surf_max - (P[:, 1] + r)) < 1e-6)

    stats = {
        "r_m": r,
        "d_m": 2.0 * r,
        "N_total": int(len(P)),
        "N_carved_by_notch": int(n_before_notch - len(P)),
        "N_bonds_ideal": int(len(pairs)),
        "n_overlap": n_ov,
        "nn_min_over_2r": float(dists.min() / (2.0 * r)),
        "nn_max_over_2r": float(dists.max() / (2.0 * r)),
        "cn_mean_all": float(cn.mean()),
        "cn_mean_interior": float(cn[interior].mean()) if np.any(interior) else None,
        "frac_cn12_interior": float(np.mean(cn[interior] == 12)) if np.any(interior) else None,
        "n_components": len(comp),
        "largest_component_frac": max(comp.values()) / len(P),
        "gap_min_L_um": float(gL.min() * 1e6),
        "gap_min_R_um": float(gR.min() * 1e6),
        "n_iface_L_within_20um": int(np.sum(gL <= 20e-6)),
        "n_iface_R_within_20um": int(np.sum(gR <= 20e-6)),
        "y_surf_min_mm": y_surf_min * 1e3,
        "y_surf_max_mm": y_surf_max * 1e3,
        "n_top_under_pad": int(np.sum(top_pad_mask)),
    }
    assert n_ov == 0, f"Overlap detected: {n_ov}"
    assert len(comp) == 1, f"Disconnected components: {len(comp)}"
    assert abs(stats["frac_cn12_interior"] - 1.0) < 1e-9, f"Interior not 12-coordinated: {stats}"
    return P, r, stats


def build_clean_continuum_mesh(y_head_bot_target: float) -> tuple[dict[int, tuple[float, float, float]], dict[str, list[tuple[int, int, int, int]]]]:
    nodes_raw, phys_names, elems_by_phys = parse_msh2(SRC_MSH)
    keep_names = ["fem_left", "fem_right", "support_L", "support_R", "load_head"]
    name_to_tag = {name: tag for tag, name in phys_names.items()}

    used_old_nids: set[int] = set()
    lh_old_nids: set[int] = set()
    for name in keep_names:
        tag = name_to_tag[name]
        for conn in elems_by_phys[tag]:
            used_old_nids.update(conn)
            if name == "load_head":
                lh_old_nids.update(conn)

    # Current load_head bottom in cornejo_skew_v01.msh is y = 0.060000 m
    lh_ymin_old = min(nodes_raw[nid][1] for nid in lh_old_nids)
    dy_head = y_head_bot_target - lh_ymin_old

    old_to_new: dict[int, int] = {}
    new_nodes: dict[int, tuple[float, float, float]] = {}
    for new_id, old_id in enumerate(sorted(used_old_nids), start=1):
        old_to_new[old_id] = new_id
        x, y, z = nodes_raw[old_id]
        if old_id in lh_old_nids:
            y = round(y + dy_head, 9)
        new_nodes[new_id] = (x, y, z)

    new_elems: dict[str, list[tuple[int, int, int, int]]] = {}
    for name in keep_names:
        tag = name_to_tag[name]
        new_elems[name] = [tuple(old_to_new[k] for k in conn) for conn in elems_by_phys[tag]]
    return new_nodes, new_elems


def write_symbiotic_inp(
    out_path: Path,
    new_nodes: dict[int, tuple[float, float, float]],
    new_elems: dict[str, list[tuple[int, int, int, int]]],
    P: np.ndarray,
    r: float,
    head_gap: float,
    vy_head: float,
    n_steps: int,
    out_vtk_freq: int,
    mon_freq: int,
    pn_wing: float = 2.8e8,
    pn_pad: float = 2.8e9,
    e_pad: float = 5.6e10,
) -> dict:
    dx = 2.0 * r
    kn = math.pi * r * E_TARGET / 2.0
    kt = kn / 2.5
    k_bulk_wing = E_TARGET / (3.0 * (1.0 - 2.0 * NU_TARGET))
    g_shear_wing = E_TARGET / (2.0 * (1.0 + NU_TARGET))
    nu_pad = 0.30
    k_bulk_pad = e_pad / (3.0 * (1.0 - 2.0 * nu_pad))
    g_shear_pad = e_pad / (2.0 * (1.0 + nu_pad))

    with out_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// Cornejo G2 Stage 3d — Symbiotic HCP Zero-Gap Elastic Equilibrium Probe (Build 8.7.97)\n")
        f.write(f"// HCP N={len(P)}, r={r:.9f} m, lateral gap=5.0 um (bond_fem), head gap={head_gap*1e3:.3f} mm (pure contact)\n")
        f.write(f"// kn={kn:.6e} N/m, kt={kt:.6e} N/m, vy_head={vy_head} m/s, step={n_steps}\n")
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

        # 40-column *MaterialParticle (Build 8.7.97 format with cols 15-17 = 0.25, 0.7, 0)
        sentinels = ",".join(str(-k) for k in range(17, 40))
        f.write("*MaterialParticle\n")
        f.write(
            f"3,{RHO_SPEC:.6g},2.2,-3,{dx:.9f},{kn:.6e},-6,{kt:.6e},0.4,-9,0.3,1e12,0.2,1e12,0.25,0.7,0,{sentinels},\n"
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

    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    return {"path": str(out_path), "sha256": sha, "kn": kn, "kt": kt, "dx": dx, "n_nodes": len(new_nodes), "n_elems": sum(len(v) for v in new_elems.values())}


def main() -> None:
    D2_DIR.mkdir(parents=True, exist_ok=True)
    P, r, hcp_stats = generate_hcp_cornejo()
    y_surf_max = hcp_stats["y_surf_max_mm"] * 1e-3
    y_head_bot = round(y_surf_max + HEAD_GAP, 9)

    new_nodes, new_elems = build_clean_continuum_mesh(y_head_bot)

    # D2 short calibration deck: 40,000 steps, vy = -0.20 m/s (fast enough to close 0.150 mm gap if dt ~ 2e-8 s!)
    deck_name = "Cornejo_stage3d_D2_hcp_cal.inp"
    d2_archive = D2_DIR / deck_name
    d2_run = B1116_DIR / deck_name
    if (B1116_DIR / f"out-{d2_run.stem}").exists():
        raise RuntimeError("Output dir already exists!")

    info = write_symbiotic_inp(
        d2_archive,
        new_nodes,
        new_elems,
        P,
        r,
        head_gap=HEAD_GAP,
        vy_head=-0.20,
        n_steps=120000,
        out_vtk_freq=20000,
        mon_freq=200,
    )
    d2_run.write_bytes(d2_archive.read_bytes())

    # Also write a control deck with load_head lifted +10 mm ONLY for 3-second AttachConsole face-bond zero-head check
    ctrl_path = D2_DIR / "Cornejo_stage3d_D2_head10mm_initcheck.inp"
    nodes_far, elems_far = build_clean_continuum_mesh(y_surf_max + 0.010)
    write_symbiotic_inp(
        ctrl_path,
        nodes_far,
        elems_far,
        P,
        r,
        head_gap=0.010,
        vy_head=-0.20,
        n_steps=10,
        out_vtk_freq=20000,
        mon_freq=100,
    )

    report = {"hcp_stats": hcp_stats, "y_head_bot_m": y_head_bot, "deck_info": info}
    (D2_DIR / "D2_hcp_packing_audit.json").write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
