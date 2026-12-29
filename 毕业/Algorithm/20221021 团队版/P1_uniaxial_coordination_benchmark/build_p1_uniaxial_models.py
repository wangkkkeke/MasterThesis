# -*- coding: utf-8 -*-
"""
P1 Chapter 4 Benchmark Builder & Independent From-Disk Static Auditor:
3D Uniaxial Tension & Tension-Compression Deformation Coordination Across Dual Symbiotic FEM-DEM Interfaces
Target Solver: FemDem.exe Build 8.7.97 (2026-11-16), CPU Mode (*CalulationType = 1)

Phase 1 Decks Generated:
  - gate_200/   : 200-step initialization & topology probes for U0_FEM_T and U1_Raw_T
  - formal_run/ :
      * U0_FEM_T.inp, U0_FEM_C.inp         (Pure 3D FEM reference bar: +30 um tension / -30 um compression)
      * U1_Raw_T.inp, U1_Raw_C.inp         (3-zone FEM-DEM-FEM, first-principles raw kn = pi*r*E/2)
      * U2_P0Match_T.inp, U2_P0Match_C.inp (3-zone FEM-DEM-FEM, P0 compressive-wave-calibrated kn)

Phase 2 Decks (generated via --build-tens-match <kn_tens> after measuring U1_Raw_T):
      * U3_TensMatch_T.inp, U3_TensMatch_C.inp
      * U3_TensMatch_T_slow.inp            (Half loading velocity 0.009375 m/s, 160,000 steps)
      * U4_TensMatch_T_v3.inp              (v = 3.0 incremental interface spring comparison)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P1_uniaxial_coordination_benchmark")
GATE200_DIR = BENCH_DIR / "gate_200"
FORMAL_DIR = BENCH_DIR / "formal_run"

# ==============================================================================
# 1. Frozen Geometry & Material Constants (100% Inherited from P0 Benchmark)
# ==============================================================================
B_WIDTH = 0.012                  # 12.0 mm square cross-section: x, z in [-0.006, +0.006] m
A_AREA = B_WIDTH * B_WIDTH       # 1.44e-4 m^2
H_ELEM = 0.002                   # 2.0 mm transverse & wing axial hex spacing -> 6 x 6 grid
NX = 6
NZ = 6

# Inherit exact P0 HCP crystal constants: [0001] || -Y, N_cells_P0 = 82 per 0.200 m
C_HCP = 0.200 / 82.0                                 # 2.4390243902439024e-3 m
DY_LAYER = 0.5 * C_HCP                               # 1.2195121951219512e-3 m
R_SPHERE = C_HCP / (2.0 * math.sqrt(8.0 / 3.0))      # 7.467956534118051e-4 m
D_SPHERE = 2.0 * R_SPHERE
IFACE_GAP = 5.0e-6                                   # Exact 5.000 um clearance at BOTH interfaces!
LAT_MARGIN_MIN = 5.0e-6

L_WING = 0.020                                       # 20.000 mm top & bottom FEM wings (10 layers each, Yahya 60mm scale)
NY_WING = 10
N_CELLS_DEM = 8                                      # 8 HCP unit cells + capping A-layer -> 17 layers (odd -> A-layer on both ends!)
M_LAYERS_DEM = 2 * N_CELLS_DEM + 1                   # 17 layers (9 A-layers of 68 + 8 B-layers of 60 = 1,092 spheres)
L_DEM = N_CELLS_DEM * C_HCP + 2.0 * (R_SPHERE + IFACE_GAP)  # 0.020515786398718026 m
NY_MID_FEM = 10                                      # For U0_FEM reference mesh in middle zone

Y_TOP = 0.0
Y_IFACE1 = -L_WING                                   # -0.040000000000 m (s_I1 = 0.040 m)
Y_IFACE2 = -(L_WING + L_DEM)                         # -0.080527981551 m (s_I2 = 0.080527981551 m)
Y_BOT = -(2.0 * L_WING + L_DEM)                      # -0.120527981551 m (L_tot = 0.120527981551 m)
L_TOT = -Y_BOT

# Continuum linear elastic constants (exact match to P0 formal decks)
RHO_FEM = 2400.0
E_FEM = 28.0e9
NU_FEM = 0.25
K_BULK_FEM = E_FEM / (3.0 * (1.0 - 2.0 * NU_FEM))
G_SHEAR_FEM = E_FEM / (2.0 * (1.0 + NU_FEM))
PN_FEM = 2.8e9

# DEM densities & stiffnesses
RHO_DEM_RAW = 2400.0
RHO_DEM_MATCH = 3774.73053286                        # Calibrated from P0 phi_int = 0.63580717 -> rho_eff = 2400.0 kg/m^3
KN_RAW = 0.5 * math.pi * R_SPHERE * E_FEM            # 3.284579e+07 N/m
KT_RAW = 0.4 * KN_RAW
KN_P0_MATCH = 1.2990729e7                            # P0 compressive-wave calibrated stiffness
KT_P0_MATCH = 5.1962916e6

MU_DEM = 0.4
ZETA_QS = 0.35                                       # Quasi-static contact/bond viscous damping
DAMP_LOCAL_QS = 0.25                                 # Quasi-static DEM local non-viscous damping
DAMP_NODE_FEM_QS = 0.25                              # Quasi-static FEM local Cundall damping (low drag bias)
MU_ROLL_DEM = 0.0
MOM_FLAG_DEM = 0
SIG_T_LOCK = 1.0e12
TAU_S_LOCK = 3.0e12
CFL_DEM = 0.2

# Fixed quasi-static time integration protocol (strictly < 2.52e-8 s FemDem auto-CFL!)
DT_FIXED = 2.0e-8                                    # 20.0 ns fixed step (100% stable across all Raw/Match cases)
STEPS_STD = 36000                                    # T = 0.720 ms (~40.6 bar wave transits on 60.52 mm specimen)
V_LOAD_STD = 30.0e-6 / (STEPS_STD * DT_FIXED)        # 0.0416666667 m/s -> exact |dL| = 30.000000 um at step 36,000
STEPS_SLOW = 72000                                   # T = 1.440 ms (~81.2 bar wave transits)
V_LOAD_SLOW = 30.0e-6 / (STEPS_SLOW * DT_FIXED)      # 0.0208333333 m/s -> exact |dL| = 30.000000 um at step 72,000
MON_FREQ_STD = 60                                    # 600 uniform monitor samples
VTK_FREQ_STD = 3000                                  # 13 snapshots (1, 3000, ..., 36000)


# ==============================================================================
# 2. Structured 4-Quadrant Mirror-Symmetric C3D4 Mesh Builders
# ==============================================================================
KUHN_6 = [
    ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)),
    ((0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1)),
    ((0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),
    ((0, 0, 0), (0, 1, 1), (0, 0, 1), (1, 1, 1)),
    ((0, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)),
    ((0, 0, 0), (1, 0, 1), (1, 0, 0), (1, 1, 1)),
]


def build_tet_block_from_y_coords(
    y_coords_desc: list[float],
    nid_start: int = 1,
) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, int, int, int]]]:
    """
    Build a watertight 4-quadrant mirror-symmetric C3D4 block for a monotonically
    decreasing list of y plane coordinates y_coords_desc[0] > y_coords_desc[1] > ...
    """
    ny = len(y_coords_desc) - 1
    nodes: dict[int, tuple[float, float, float]] = {}
    grid_nid: dict[tuple[int, int, int], int] = {}

    nid = nid_start
    for jy, y_val in enumerate(y_coords_desc):
        y = round(y_val, 12)
        for kz in range(NZ + 1):
            z = round(-0.5 * B_WIDTH + kz * H_ELEM, 12)
            for ix in range(NX + 1):
                x = round(-0.5 * B_WIDTH + ix * H_ELEM, 12)
                nodes[nid] = (x, y, z)
                grid_nid[(ix, jy, kz)] = nid
                nid += 1

    elems: list[tuple[int, int, int, int]] = []
    for jy in range(ny):
        v_pair = (jy + 1, jy)  # y(jy) > y(jy+1) -> dy > 0
        for kz in range(NZ):
            if kz >= NZ // 2:
                w_pair = (kz, kz + 1)
                flip_z = False
            else:
                w_pair = (kz + 1, kz)
                flip_z = True
            for ix in range(NX):
                if ix >= NX // 2:
                    u_pair = (ix, ix + 1)
                    flip_x = False
                else:
                    u_pair = (ix + 1, ix)
                    flip_x = True
                odd_reflection = flip_x ^ flip_z
                for c0, c1, c2, c3 in KUHN_6:
                    n0 = grid_nid[(u_pair[c0[0]], v_pair[c0[1]], w_pair[c0[2]])]
                    n1 = grid_nid[(u_pair[c1[0]], v_pair[c1[1]], w_pair[c1[2]])]
                    n2 = grid_nid[(u_pair[c2[0]], v_pair[c2[1]], w_pair[c2[2]])]
                    n3 = grid_nid[(u_pair[c3[0]], v_pair[c3[1]], w_pair[c3[2]])]
                    if odd_reflection:
                        elems.append((n0, n1, n3, n2))
                    else:
                        elems.append((n0, n1, n2, n3))

    return nodes, elems


def build_pure_fem_reference_mesh() -> tuple[dict[int, tuple[float, float, float]], dict[str, list[tuple[int, int, int, int]]]]:
    y_top_seg = [Y_TOP - j * H_ELEM for j in range(NY_WING + 1)]  # 0.0 down to -0.040
    dy_mid = L_DEM / NY_MID_FEM
    y_mid_seg = [Y_IFACE1 - j * dy_mid for j in range(1, NY_MID_FEM + 1)]  # below -0.040 down to Y_IFACE2
    y_bot_seg = [Y_IFACE2 - j * H_ELEM for j in range(1, NY_WING + 1)]     # below Y_IFACE2 down to Y_BOT
    y_all = y_top_seg + y_mid_seg + y_bot_seg
    assert len(y_all) == NY_WING + NY_MID_FEM + NY_WING + 1
    assert abs(y_all[0] - Y_TOP) < 1e-15 and abs(y_all[NY_WING] - Y_IFACE1) < 1e-15
    assert abs(y_all[NY_WING + NY_MID_FEM] - Y_IFACE2) < 1e-15 and abs(y_all[-1] - Y_BOT) < 1e-15

    nodes, elems = build_tet_block_from_y_coords(y_all, nid_start=1)
    return nodes, {"rod_fem": elems}


def build_three_zone_symbiotic_mesh() -> tuple[dict[int, tuple[float, float, float]], dict[str, list[tuple[int, int, int, int]]]]:
    y_top_seg = [Y_TOP - j * H_ELEM for j in range(NY_WING + 1)]
    nodes_top, elems_top = build_tet_block_from_y_coords(y_top_seg, nid_start=1)

    y_bot_seg = [Y_IFACE2 - j * H_ELEM for j in range(NY_WING + 1)]
    next_nid = max(nodes_top.keys()) + 1
    nodes_bot, elems_bot = build_tet_block_from_y_coords(y_bot_seg, nid_start=next_nid)

    nodes_all = dict(nodes_top)
    nodes_all.update(nodes_bot)
    return nodes_all, {"fem_top": elems_top, "fem_bot": elems_bot}


def build_dual_interface_hcp() -> tuple[np.ndarray, dict]:
    """
    Generate the 33-layer HCP lattice between Y_IFACE1 (-0.040 m) and Y_IFACE2 (-0.080527981551 m):
      - m = 0  (A-layer, 68 spheres): y_0  = Y_IFACE1 - (R_SPHERE + 5.000e-6) -> exact 5.000 um top clearance!
      - m = 32 (A-layer, 68 spheres): y_32 = Y_IFACE2 + (R_SPHERE + 5.000e-6) -> exact 5.000 um bottom clearance!
    """
    half_allow = 0.5 * B_WIDTH - R_SPHERE - LAT_MARGIN_MIN
    dz_row = D_SPHERE * math.sqrt(3.0) / 2.0
    shift_x = -0.5 * D_SPHERE
    shift_z = 0.0

    a_basal: list[tuple[float, float]] = []
    b_basal: list[tuple[float, float]] = []
    for j in range(-10, 11):
        z_a = shift_z + j * dz_row
        if abs(z_a) <= half_allow + 1e-12:
            for i in range(-10, 11):
                x_a = shift_x + (i + (0.5 if (j % 2 != 0) else 0.0)) * D_SPHERE
                if abs(x_a) <= half_allow + 1e-12:
                    a_basal.append((round(x_a, 12), round(z_a, 12)))

        z_b = shift_z + (j + 1.0 / 3.0) * dz_row
        if abs(z_b) <= half_allow + 1e-12:
            for i in range(-10, 11):
                x_b = shift_x + (i + (0.5 if (j % 2 == 0) else 0.0)) * D_SPHERE
                if abs(x_b) <= half_allow + 1e-12:
                    b_basal.append((round(x_b, 12), round(z_b, 12)))

    a_basal.sort(key=lambda t: (t[1], t[0]))
    b_basal.sort(key=lambda t: (t[1], t[0]))
    assert len(a_basal) == 68 and len(b_basal) == 60

    pts: list[tuple[float, float, float]] = []
    layer_ids: list[int] = []
    for m in range(M_LAYERS_DEM):
        ym = Y_IFACE1 - (R_SPHERE + IFACE_GAP) - m * DY_LAYER
        y_round = round(ym, 12)
        basal = a_basal if (m % 2 == 0) else b_basal
        for x, z in basal:
            pts.append((x, y_round, z))
            layer_ids.append(m)

    arr = np.array(pts, dtype=np.float64)
    gap_top = float(Y_IFACE1 - (np.max(arr[:, 1]) + R_SPHERE))
    gap_bot = float((np.min(arr[:, 1]) - R_SPHERE) - Y_IFACE2)
    assert abs(gap_top - IFACE_GAP) < 1e-11, f"Top gap mismatch: {gap_top}"
    assert abs(gap_bot - IFACE_GAP) < 1e-11, f"Bottom gap mismatch: {gap_bot}"

    meta = {
        "n_cells_dem": N_CELLS_DEM,
        "m_layers_dem": M_LAYERS_DEM,
        "n_particles": int(len(arr)),
        "n_A_layer": 68,
        "n_B_layer": 60,
        "r_m": R_SPHERE,
        "L_wing_m": L_WING,
        "L_dem_m": L_DEM,
        "L_tot_m": L_TOT,
        "y_iface1_m": Y_IFACE1,
        "y_iface2_m": Y_IFACE2,
        "gap_top_um": round(gap_top * 1e6, 6),
        "gap_bot_um": round(gap_bot * 1e6, 6),
    }
    return arr, meta


# ==============================================================================
# 3. Deck Writer for Build 8.7.97
# ==============================================================================
def write_id_rows(f, ids: list[int], per_line: int = 10) -> None:
    for i in range(0, len(ids), per_line):
        chunk = ", ".join(str(x) for x in ids[i : i + per_line])
        f.write(chunk + ",\n")


def find_layer_nids(nodes: dict[int, tuple[float, float, float]], y_target: float, tol: float = 1e-7) -> list[int]:
    matched = [nid for nid, (_, y, _) in nodes.items() if abs(y - y_target) <= tol]
    matched.sort()
    assert len(matched) == (NX + 1) * (NZ + 1), f"Expected 49 nodes at y={y_target}, got {len(matched)}"
    return matched


def find_single_node(nodes: dict[int, tuple[float, float, float]], x_t: float, y_t: float, z_t: float, tol: float = 1e-7) -> int:
    matched = [
        nid
        for nid, (x, y, z) in nodes.items()
        if abs(x - x_t) <= tol and abs(y - y_t) <= tol and abs(z - z_t) <= tol
    ]
    assert len(matched) == 1, f"Expected 1 node at ({x_t}, {y_t}, {z_t}), got {matched}"
    return matched[0]


def write_p1_inp(
    out_path: Path,
    case_code: str,
    nodes: dict[int, tuple[float, float, float]],
    elem_blocks: dict[str, list[tuple[int, int, int, int]]],
    particles: np.ndarray | None,
    vy_load: float,
    rho_dem: float,
    kn_dem: float,
    kt_dem: float,
    v_mode: float,
    n_steps: int,
    mon_freq: int,
    vtk_freq: int,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)

    monitor_ys = {
        "end_fix": Y_TOP,
        "M_top": -0.5 * L_WING,
        "Iface1_FEM": Y_IFACE1,
        "Iface2_FEM": Y_IFACE2,
        "M_bot": Y_IFACE2 - 0.5 * L_WING,
        "end_load": Y_BOT,
    }
    pin_sets = {
        "pin_top_c": [find_single_node(nodes, 0.0, Y_TOP, 0.0)],
        "pin_top_x": [find_single_node(nodes, 0.5 * B_WIDTH, Y_TOP, 0.0)],
        "pin_bot_c": [find_single_node(nodes, 0.0, Y_BOT, 0.0)],
        "pin_bot_x": [find_single_node(nodes, 0.5 * B_WIDTH, Y_BOT, 0.0)],
    }

    with out_path.open("w", encoding="utf-8", newline="\n") as f:
        mode_str = "TENSION (+30 um)" if vy_load < 0 else "COMPRESSION (-30 um)"
        f.write(f"// P1 Uniaxial Coordination Benchmark ({case_code}) — {mode_str}\n")
        f.write(f"// Target: FemDem.exe Build 8.7.97 (CalulationType=1), dt={DT_FIXED:.6e} s, steps={n_steps}\n")
        f.write(f"// vy_load={vy_load:.8g} m/s, v_mode={v_mode:.1f}, kn={kn_dem:.7e} N/m, kt={kt_dem:.7e} N/m\n")

        f.write("*NODE\n")
        for nid in sorted(nodes.keys()):
            x, y, z = nodes[nid]
            f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

        eid_counter = 1
        block_eids: dict[str, list[int]] = {}
        block_nids: dict[str, list[int]] = {}
        for bname, belems in elem_blocks.items():
            f.write(f"*ELEMENT, type=C3D4, ELSET={bname}\n")
            eids = []
            nset_b: set[int] = set()
            for c0, c1, c2, c3 in belems:
                f.write(f"{eid_counter}, {c0}, {c1}, {c2}, {c3}\n")
                eids.append(eid_counter)
                nset_b.update((c0, c1, c2, c3))
                eid_counter += 1
            block_eids[bname] = eids
            block_nids[bname] = sorted(nset_b)

        for bname, eids in block_eids.items():
            f.write(f"*ELSET,ELSET={bname}\n")
            write_id_rows(f, eids)

        for bname, bnids in block_nids.items():
            f.write(f"*NSET,NSET={bname}\n")
            write_id_rows(f, bnids)

        for mname, y_val in monitor_ys.items():
            mnids = find_layer_nids(nodes, y_val)
            f.write(f"*NSET,NSET={mname}\n")
            write_id_rows(f, mnids)

        for pname, pnids in pin_sets.items():
            f.write(f"*NSET,NSET={pname}\n")
            write_id_rows(f, pnids)

        for bname in elem_blocks.keys():
            f.write(f"*Material={bname}\n")
            f.write(
                f"11,{RHO_FEM:.6g},{E_FEM:.6e},{NU_FEM},{PN_FEM:.6e},{PN_FEM:.6e},0,-7,"
                "0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
            )
            f.write(
                "-10,1e12,30,1e12,1e15,1e12,1e12,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,"
                "-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
            )
            f.write(f"1,{K_BULK_FEM:.7e},{G_SHEAR_FEM:.7e}," + ",".join(["0"] * 37) + ",\n")

        if particles is not None and len(particles) > 0:
            sentinels = ",".join(str(-k) for k in range(17, 40))
            f.write("*MaterialParticle\n")
            f.write(
                f"3,{rho_dem:.10g},{v_mode:.1f},-3,{D_SPHERE:.9f},{kn_dem:.7e},-6,{kt_dem:.7e},{MU_DEM},"
                f"-9,{ZETA_QS},{SIG_T_LOCK:.6e},{CFL_DEM},{TAU_S_LOCK:.6e},"
                f"{MU_ROLL_DEM},{DAMP_LOCAL_QS},{MOM_FLAG_DEM},{sentinels},\n"
            )
            f.write("*ParticleElement\n")
            for x, y, z in particles:
                f.write(f"{x:.12g},{y:.12g},{z:.12g},{R_SPHERE:.10g},0,0,0,0,0,-9\n")

        f.write("*GravitAcc\n0,0,0,\n")
        f.write("*AdaptConvertCriterion\n0\n")
        f.write("*DamageCriticalValue\n2\n")

        # Free-Poisson statically determinate axial boundary conditions:
        f.write("*FixBoundary=end_fix\n2,0,-1,-2,-3,-4,-5,\n")
        f.write(f"*FixBoundary=end_load\n2,{vy_load:.8g},-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=pin_top_c\n1,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=pin_top_c\n3,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=pin_top_x\n3,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=pin_bot_c\n1,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=pin_bot_c\n3,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=pin_bot_x\n3,0,-1,-2,-3,-4,-5,\n")

        for mname in monitor_ys.keys():
            f.write(f"*MonitorNode={mname}\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write(f"*UpdateMonitorDataFrequency\n{mon_freq}\n")

        f.write(f"*DampNode\n2,0,{DAMP_NODE_FEM_QS},\n")
        f.write("*DampStrainRate\n0,0,-2,-3,-4,-5,-6,\n")

        f.write("*CalulationType\n1\n")
        f.write("*TotalOrIncrementMethod\n1\n")
        f.write("*NumTHMpStep\n0,0,1\n")
        f.write("*DectionContactForce\n1\n")
        f.write("*ContactDetectionAlgorithm\n24\n")
        f.write("*FullContact\n1\n")
        f.write("*MaxContactNumber1Elem\n0,300,-2,-3,-4,-5,-6,\n")
        f.write("*MaxCellNum\n0,50000000,-2,-3,-4,-5,-6,\n")
        f.write("*OutRestoreFileFrequency\n100000000\n")
        f.write(f"*OutResultFileFrequency\n{vtk_freq}\n")
        f.write("*OutPostFormat\nvtk\n")
        f.write("*OutContinuumStresFileFrequency\n100000000\n")
        f.write("*UpdateConsoleResultFrequency\n2000\n")
        f.write(
            f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{DT_FIXED:.6e},"
            f"-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{DT_FIXED:.6e},-17,\n"
        )
        f.write("*setAccuracy\n1e-15\n")
        f.write("*Begin\n")
        f.write(f"*step {n_steps}\n")
        f.write("*End\n")


# ==============================================================================
# 4. Independent From-Disk Static Auditor
# ==============================================================================
def audit_deck_from_disk(inp_path: Path, expected_components: int, has_dem: bool) -> dict:
    lines = inp_path.read_text(encoding="utf-8").splitlines()
    section = None
    nodes: dict[int, tuple[float, float, float]] = {}
    elems: list[tuple[int, int, int, int, int]] = []
    particles: list[tuple[float, float, float, float]] = []
    mat_p = None
    fix_b = []

    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if not ln or ln.startswith("//"):
            i += 1
            continue
        if ln.startswith("*"):
            low = ln.lower()
            if low == "*node":
                section = "node"
            elif low.startswith("*element"):
                section = "elem"
            elif low == "*materialparticle":
                section = "matp"
            elif low == "*particleelement":
                section = "part"
            elif low.startswith("*fixboundary="):
                bname = ln.split("=", 1)[1].strip()
                i += 1
                fix_b.append((bname, lines[i].strip()))
                section = None
            else:
                section = None
            i += 1
            continue

        if section == "node":
            ps = [x.strip() for x in ln.split(",") if x.strip()]
            nodes[int(ps[0])] = (float(ps[1]), float(ps[2]), float(ps[3]))
        elif section == "elem":
            ps = [int(x.strip()) for x in ln.split(",") if x.strip()]
            elems.append((ps[0], ps[1], ps[2], ps[3], ps[4]))
        elif section == "matp":
            mat_p = ln
        elif section == "part":
            ps = [x.strip() for x in ln.split(",") if x.strip()]
            particles.append((float(ps[0]), float(ps[1]), float(ps[2]), float(ps[3])))
        i += 1

    used_nids: set[int] = set()
    vols = []
    face_to_elems: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for idx, (_, n0, n1, n2, n3) in enumerate(elems):
        used_nids.update((n0, n1, n2, n3))
        p0, p1, p2, p3 = np.array(nodes[n0]), np.array(nodes[n1]), np.array(nodes[n2]), np.array(nodes[n3])
        vol = float(np.linalg.det(np.stack([p1 - p0, p2 - p0, p3 - p0], axis=1)) / 6.0)
        vols.append(vol)
        for ftri in ((n0, n1, n2), (n0, n1, n3), (n0, n2, n3), (n1, n2, n3)):
            face_to_elems[tuple(sorted(ftri))].append(idx)

    orphan_nodes = len(nodes) - len(used_nids)
    face_counts = Counter(len(v) for v in face_to_elems.values())
    parent = list(range(len(elems)))

    def find(u: int) -> int:
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for adj in face_to_elems.values():
        if len(adj) == 2:
            ru, rv = find(adj[0]), find(adj[1])
            if ru != rv:
                parent[rv] = ru
    n_comp = len({find(k) for k in range(len(elems))})

    assert orphan_nodes == 0, f"{inp_path.name}: orphan_nodes={orphan_nodes}"
    assert set(face_counts.keys()) == {1, 2}, f"{inp_path.name}: non-manifold faces={face_counts}"
    assert n_comp == expected_components, f"{inp_path.name}: expected {expected_components} components, got {n_comp}"
    assert min(vols) > 0.0, f"{inp_path.name}: negative/zero tet volume!"

    dem_audit = None
    if has_dem:
        arr = np.array(particles, dtype=np.float64)
        xyz = arr[:, :3]
        rad = arr[:, 3]
        tree = cKDTree(xyz)
        pairs = tree.query_pairs(r=2.05 * R_SPHERE)
        dists = [float(np.linalg.norm(xyz[a] - xyz[b])) for a, b in pairs]
        min_dist = min(dists)
        overlap_pairs = sum(1 for d in dists if d < 2.0 * R_SPHERE - 1e-10)
        pp_contact_pairs = sum(1 for d in dists if abs(d - 2.0 * R_SPHERE) <= 1e-7)
        assert overlap_pairs == 0, f"{inp_path.name}: {overlap_pairs} overlapping sphere pairs!"

        gap_top_um = (Y_IFACE1 - float(np.max(xyz[:, 1] + rad))) * 1e6
        gap_bot_um = (float(np.min(xyz[:, 1] - rad)) - Y_IFACE2) * 1e6
        lat_margin_um = (0.5 * B_WIDTH - float(np.max(np.maximum(np.abs(xyz[:, 0]), np.abs(xyz[:, 2])) + rad))) * 1e6
        assert abs(gap_top_um - 5.0) < 1e-4 and abs(gap_bot_um - 5.0) < 1e-4
        assert lat_margin_um >= 5.0 - 1e-4

        dem_audit = {
            "n_particles": len(particles),
            "pp_nearest_pairs": pp_contact_pairs,
            "overlap_pairs": overlap_pairs,
            "min_center_dist_mm": round(min_dist * 1e3, 6),
            "gap_iface1_um": round(gap_top_um, 4),
            "gap_iface2_um": round(gap_bot_um, 4),
            "min_lateral_margin_um": round(lat_margin_um, 4),
            "material_particle_line": mat_p,
        }

    return {
        "file": str(inp_path),
        "sha256": hashlib.sha256(inp_path.read_bytes()).hexdigest(),
        "size_bytes": inp_path.stat().st_size,
        "n_nodes": len(nodes),
        "n_elems": len(elems),
        "tet_components": n_comp,
        "min_tet_vol_m3": min(vols),
        "sum_tet_vol_m3": sum(vols),
        "fix_boundaries": fix_b,
        "dem_audit": dem_audit,
    }


def build_phase1() -> None:
    nodes_fem, blocks_fem = build_pure_fem_reference_mesh()
    nodes_sym, blocks_sym = build_three_zone_symbiotic_mesh()
    pts_hcp, hcp_meta = build_dual_interface_hcp()

    # 1. 200-step Gate Probes (U0_FEM_T_gate200 & U1_Raw_T_gate200)
    g_u0 = GATE200_DIR / "U0_FEM_T_gate200.inp"
    g_u1 = GATE200_DIR / "U1_Raw_T_gate200.inp"
    write_p1_inp(g_u0, "gate200:U0_FEM_T", nodes_fem, blocks_fem, None, -V_LOAD_STD, RHO_DEM_RAW, KN_RAW, KT_RAW, 2.0, 200, 10, 100)
    write_p1_inp(g_u1, "gate200:U1_Raw_T", nodes_sym, blocks_sym, pts_hcp, -V_LOAD_STD, RHO_DEM_RAW, KN_RAW, KT_RAW, 2.0, 200, 10, 100)

    # 2. Formal Phase 1 Decks (U0_FEM, U1_Raw, U2_P0Match x Tension/Compression)
    specs = [
        ("U0_FEM_T", nodes_fem, blocks_fem, None, -V_LOAD_STD, RHO_DEM_RAW, KN_RAW, KT_RAW, 2.0, 1, False),
        ("U0_FEM_C", nodes_fem, blocks_fem, None, +V_LOAD_STD, RHO_DEM_RAW, KN_RAW, KT_RAW, 2.0, 1, False),
        ("U1_Raw_T", nodes_sym, blocks_sym, pts_hcp, -V_LOAD_STD, RHO_DEM_RAW, KN_RAW, KT_RAW, 2.0, 2, True),
        ("U1_Raw_C", nodes_sym, blocks_sym, pts_hcp, +V_LOAD_STD, RHO_DEM_RAW, KN_RAW, KT_RAW, 2.0, 2, True),
        ("U2_P0Match_T", nodes_sym, blocks_sym, pts_hcp, -V_LOAD_STD, RHO_DEM_MATCH, KN_P0_MATCH, KT_P0_MATCH, 2.0, 2, True),
        ("U2_P0Match_C", nodes_sym, blocks_sym, pts_hcp, +V_LOAD_STD, RHO_DEM_MATCH, KN_P0_MATCH, KT_P0_MATCH, 2.0, 2, True),
    ]

    audits = {
        "geometry_meta": hcp_meta,
        "gate_200": {
            "U0_FEM_T_gate200": audit_deck_from_disk(g_u0, 1, False),
            "U1_Raw_T_gate200": audit_deck_from_disk(g_u1, 2, True),
        },
        "formal_phase1": {},
    }
    for code, nds, blks, pts, vy, rho_d, kn_d, kt_d, vm, ncomp, has_d in specs:
        p = FORMAL_DIR / f"{code}.inp"
        write_p1_inp(p, f"formal:{code}", nds, blks, pts, vy, rho_d, kn_d, kt_d, vm, STEPS_STD, MON_FREQ_STD, VTK_FREQ_STD)
        audits["formal_phase1"][code] = audit_deck_from_disk(p, ncomp, has_d)

    out_json = BENCH_DIR / "static_audit_phase1.json"
    out_json.write_text(json.dumps(audits, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[PASS] Phase 1 decks generated & audited -> {out_json}")


def build_phase2_tens_match(kn_tens: float) -> None:
    kt_tens = 0.4 * kn_tens
    nodes_sym, blocks_sym = build_three_zone_symbiotic_mesh()
    pts_hcp, _ = build_dual_interface_hcp()

    specs = [
        ("U3_TensMatch_T", -V_LOAD_STD, 2.0, STEPS_STD, MON_FREQ_STD, VTK_FREQ_STD),
        ("U3_TensMatch_C", +V_LOAD_STD, 2.0, STEPS_STD, MON_FREQ_STD, VTK_FREQ_STD),
        ("U3_TensMatch_T_slow", -V_LOAD_SLOW, 2.0, STEPS_SLOW, 120, 6000),
        ("U4_TensMatch_T_v3", -V_LOAD_STD, 3.0, STEPS_STD, MON_FREQ_STD, VTK_FREQ_STD),
    ]
    audits = {"kn_tens_N_m": kn_tens, "kt_tens_N_m": kt_tens, "formal_phase2": {}}
    for code, vy, vm, nst, mfreq, vfreq in specs:
        p = FORMAL_DIR / f"{code}.inp"
        write_p1_inp(p, f"formal:{code}", nodes_sym, blocks_sym, pts_hcp, vy, RHO_DEM_MATCH, kn_tens, kt_tens, vm, nst, mfreq, vfreq)
        audits["formal_phase2"][code] = audit_deck_from_disk(p, 2, True)

    out_json = BENCH_DIR / "static_audit_phase2.json"
    out_json.write_text(json.dumps(audits, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[PASS] Phase 2 tensile-calibrated decks generated & audited -> {out_json}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-tens-match", type=float, default=None, help="Calibrated kn_tens (N/m) for Phase 2")
    args = ap.parse_args()
    if args.build_tens_match is None:
        build_phase1()
    else:
        build_phase2_tens_match(args.build_tens_match)
