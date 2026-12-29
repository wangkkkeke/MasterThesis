# -*- coding: utf-8 -*-
"""
P0 Stress-Wave Across Symbiotic FEM-DEM Interface Benchmark Builder & Independent Static Auditor
Target Solver: FemDem.exe Build 8.7.97 (2026-11-16), CPU Mode (*CalulationType = 1)

Locked Decisions (Rev.2 Final):
  - D1-A: Original unmodified VBoundary.dll (itype = 101), wave propagation along -Y (s = -y)
  - dt = 3.0e-9 s (manual fixed), formal total steps = 46,000 (T_sim = 138.0 us)
  - T1 scope: Generate ONLY A, B-raw, C-raw (B-match & C-match await B-raw measured wave speed in T3)
  - HCP [0001] || -Y (angle = 0.0 deg), N_cells = 82 per 0.200 m -> r = 0.746795653 mm
  - v = 2.0 (displacement-spring bond_fem), zero numerical damping across FEM and DEM
  - Also generates T2 controlled gate decks:
      * gate_200/   : 200-step initialization probe (0.600 us)
      * gate_10005/ : independent 10,005-step full-pulse & shutoff check (30.015 us, mon_freq = 1)
"""
from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
FORMAL_DIR = BENCH_DIR / "formal_46000"
GATE200_DIR = BENCH_DIR / "gate_200"
GATE10005_DIR = BENCH_DIR / "gate_10005"
AUDIT_JSON = BENCH_DIR / "static_audit_T1.json"

# ==============================================================================
# 1. Frozen Geometry, Material, and Time-Integration Constants (SI Units)
# ==============================================================================
B_WIDTH = 0.012                  # 12.0 mm square cross-section: x, z in [-0.006, +0.006] m
A_AREA = B_WIDTH * B_WIDTH       # 1.44e-4 m^2
H_ELEM = 0.002                   # 2.0 mm structured cubic hex cell size -> 6 x 6 cross-section
NX = 6
NZ = 6

L_BAR = 0.400                    # 400.0 mm main waveguide bar: y in [-0.400, 0.000] m (s in [0, 0.400] m)
L_IFACE = 0.200                  # C-raw symbiotic interface at y_I = -0.200 m (s_I = 0.200 m)
L_CAP_B = 0.120                  # B-raw upstream extended FEM buffer cap: y in [0.000, +0.120] m

N_CELLS_HALF = 82                # Exact integer HCP unit cells per 0.200 m half-bar
C_HCP = L_IFACE / N_CELLS_HALF   # 2.4390243902439024e-3 m
DY_LAYER = 0.5 * C_HCP           # 1.2195121951219512e-3 m
R_SPHERE = C_HCP / (2.0 * math.sqrt(8.0 / 3.0))  # 7.467956534118051e-4 m
D_SPHERE = 2.0 * R_SPHERE
IFACE_GAP = 5.0e-6               # Exact 5.000 um net surface clearance (< 0.05 r) for bond_fem capture
LAT_MARGIN_MIN = 5.0e-6          # Minimum lateral free-surface margin >= 5.0 um

RHO_FEM = 2400.0                 # kg/m^3
E_FEM = 28.0e9                   # 28.0 GPa
NU_FEM = 0.25                    # Poisson ratio = 0.25
K_BULK_FEM = E_FEM / (3.0 * (1.0 - 2.0 * NU_FEM))
G_SHEAR_FEM = E_FEM / (2.0 * (1.0 + NU_FEM))
PN_FEM = 2.8e9                   # Penalty stiffness parameter (Pa)

RHO_DEM_RAW = 2400.0             # kg/m^3 (B-raw & C-raw)
V_MODE = 2.0                     # 1.5 < v <= 2.5: PP bond + displacement-spring bond_fem
KN_RAW = 0.5 * math.pi * R_SPHERE * E_FEM
KT_RAW = 0.4 * KN_RAW
MU_DEM = 0.4
ZETA_DEM = 0.0                   # Zero normal viscous damping
DAMP_LOCAL_DEM = 0.0             # Zero local non-viscous damping
MU_ROLL_DEM = 0.0                # Zero rolling friction
MOM_FLAG_DEM = 0
SIG_T_LOCK = 1.0e12              # Locked elastic bond tensile strength (Pa)
TAU_S_LOCK = 3.0e12              # Locked elastic bond shear strength (Pa)
CFL_DEM = 0.2

DT_FIXED = 3.0e-9                # 3.0 ns fixed global & DEM substep time step
STEPS_FORMAL = 46000             # 138.000 us formal wave propagation duration
STEPS_GATE200 = 200              # 0.600 us initialization probe
STEPS_GATE10005 = 10005          # 30.015 us full 10,000-step pulse + shutoff plateau check


# ==============================================================================
# 2. Structured 4-Quadrant Mirror-Symmetric Conforming C3D4 Waveguide Mesh
# ==============================================================================
def build_symmetric_tet_rod(y_min: float, y_max: float) -> tuple[dict[int, tuple[float, float, float]], list[tuple[int, int, int, int]], dict[int, list[int]]]:
    """
    Build a 100% conforming (watertight) 6-tet/hex C3D4 mesh on:
      x in [-0.006, +0.006] m (6 intervals of 2.0 mm),
      y in [y_min, y_max] m   (ny intervals of 2.0 mm),
      z in [-0.006, +0.006] m (6 intervals of 2.0 mm),
    with exact 4-quadrant mirror symmetry across x = 0 and z = 0 and positive tet volumes.
    """
    ny = int(round((y_max - y_min) / H_ELEM))
    assert abs((y_max - y_min) - ny * H_ELEM) < 1e-12, f"Non-integer ny for [{y_min}, {y_max}]"

    nodes: dict[int, tuple[float, float, float]] = {}
    grid_nid: dict[tuple[int, int, int], int] = {}
    y_layer_nids: dict[int, list[int]] = defaultdict(list)

    nid = 1
    # Order j from top (y_max, s_min) down to bottom (y_min, s_max) for clean axial indexing
    for jy in range(ny + 1):
        y = round(y_max - jy * H_ELEM, 9)
        for kz in range(NZ + 1):
            z = round(-0.5 * B_WIDTH + kz * H_ELEM, 9)
            for ix in range(NX + 1):
                x = round(-0.5 * B_WIDTH + ix * H_ELEM, 9)
                nodes[nid] = (x, y, z)
                grid_nid[(ix, jy, kz)] = nid
                y_layer_nids[jy].append(nid)
                nid += 1

    # Standard Kuhn 6-tet decomposition on unit cube [0,1]^3 along main diagonal (000)->(111).
    # In standard right-handed (dx>0, dy>0, dz>0), each tuple below has det([v1-v0, v2-v0, v3-v0]) = +h^3 > 0:
    kuhn_6 = [
        ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 1), (0, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 1), (1, 0, 0), (1, 1, 1)),
    ]

    elems: list[tuple[int, int, int, int]] = []
    for jy in range(ny):
        # jy increases downward (y decreases), so v0=jy+1 (lower y), v1=jy (higher y) -> dy = +H_ELEM > 0
        v_pair = (jy + 1, jy)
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
                for c0, c1, c2, c3 in kuhn_6:
                    n0 = grid_nid[(u_pair[c0[0]], v_pair[c0[1]], w_pair[c0[2]])]
                    n1 = grid_nid[(u_pair[c1[0]], v_pair[c1[1]], w_pair[c1[2]])]
                    n2 = grid_nid[(u_pair[c2[0]], v_pair[c2[1]], w_pair[c2[2]])]
                    n3 = grid_nid[(u_pair[c3[0]], v_pair[c3[1]], w_pair[c3[2]])]
                    if odd_reflection:
                        elems.append((n0, n1, n3, n2))
                    else:
                        elems.append((n0, n1, n2, n3))

    return nodes, elems, y_layer_nids


# ==============================================================================
# 3. Frozen Master HCP Lattice ([0001] || -Y, N_cells = 82, r = 0.746795653 mm)
# ==============================================================================
def build_frozen_master_hcp() -> tuple[np.ndarray, np.ndarray, dict]:
    """
    Generate the frozen master HCP lattice in y in [-0.400, 0.000] m:
      - Crystal orientation: [0001] c-axis e3 = (0, -1, 0) strictly parallel to -Y (theta = 0.0 deg)
      - Basal layers (0001) in X-Z plane:
          even m (A-layer): n_A = 68 spheres
          odd  m (B-layer): n_B = 60 spheres
      - Layer y_m = -(r + 5.000e-6) - m * dy_layer, m = 0..326 (327 layers, 20,932 spheres for Model B)
      - Model C slice (y <= -0.200 m): exact slice m = 164..326 (163 layers, 10,436 spheres),
        where m = 164 = 2 * 82 is an A-layer at y_164 = -0.200 - (r + 5.000e-6), giving
        exact 5.000 um clearance to y_I = -0.200 m and bit-identical coordinates to Model B!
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
    assert len(a_basal) == 68 and len(b_basal) == 60, f"Unexpected basal counts: {len(a_basal)}, {len(b_basal)}"

    pts_b: list[tuple[float, float, float]] = []
    layer_idx_b: list[int] = []
    m = 0
    while True:
        ym = -(R_SPHERE + IFACE_GAP) - m * DY_LAYER
        if ym - R_SPHERE < -L_BAR - 1e-12:
            break
        basal = a_basal if (m % 2 == 0) else b_basal
        y_round = round(ym, 12)
        for x, z in basal:
            pts_b.append((x, y_round, z))
            layer_idx_b.append(m)
        m += 1

    arr_b = np.array(pts_b, dtype=np.float64)
    layers_arr = np.array(layer_idx_b, dtype=np.int32)
    mask_c = layers_arr >= (2 * N_CELLS_HALF)  # m >= 164
    arr_c = arr_b[mask_c].copy()

    v_sphere = (4.0 / 3.0) * math.pi * (R_SPHERE ** 3)
    mp_raw = RHO_DEM_RAW * v_sphere
    lam_int = (len(a_basal) + len(b_basal)) * mp_raw / C_HCP
    rho_eff_int = lam_int / A_AREA
    phi_int = rho_eff_int / RHO_DEM_RAW

    meta = {
        "n_cells_per_200mm": N_CELLS_HALF,
        "c_hcp_m": C_HCP,
        "dy_layer_m": DY_LAYER,
        "r_m": R_SPHERE,
        "d_m": D_SPHERE,
        "n_A_layer": len(a_basal),
        "n_B_layer": len(b_basal),
        "n_layers_B": int(layers_arr.max() + 1),
        "n_layers_C": int(layers_arr.max() + 1 - 2 * N_CELLS_HALF),
        "Np_B": int(len(arr_b)),
        "Np_C": int(len(arr_c)),
        "mp_raw_kg": mp_raw,
        "lambda_m_int_kg_per_m": lam_int,
        "rho_eff_int_kg_m3": rho_eff_int,
        "phi_int": phi_int,
    }
    return arr_b, arr_c, meta


# ==============================================================================
# 4. FemDem Build 8.7.97 Deck Writer
# ==============================================================================
def write_id_rows(f, ids: list[int], per_line: int = 10) -> None:
    for i in range(0, len(ids), per_line):
        chunk = ", ".join(str(x) for x in ids[i : i + per_line])
        f.write(chunk + ",\n")


def find_layer_nids_at_y(nodes: dict[int, tuple[float, float, float]], y_target: float, tol: float = 1e-7) -> list[int]:
    matched = [nid for nid, (_, y, _) in nodes.items() if abs(y - y_target) <= tol]
    matched.sort()
    assert len(matched) == (NX + 1) * (NZ + 1), f"Expected 49 nodes at y={y_target}, got {len(matched)}"
    return matched


def write_p0_inp(
    out_path: Path,
    case_code: str,
    nodes: dict[int, tuple[float, float, float]],
    elems: list[tuple[int, int, int, int]],
    elset_name: str,
    monitor_ys: dict[str, float],
    particles: np.ndarray | None,
    n_steps: int,
    mon_freq: int,
    vtk_freq: int,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(f"// P0 Stress-Wave Benchmark ({case_code}) — Target: FemDem.exe Build 8.7.97\n")
        f.write("// Locked D1-A: Original VBoundary.dll itype=101 along -Y (s = -y), dt = 3.0e-9 s\n")
        f.write(f"// steps = {n_steps}, mon_freq = {mon_freq}, vtk_freq = {vtk_freq}, zero numerical damping\n")

        f.write("*NODE\n")
        for nid in sorted(nodes.keys()):
            x, y, z = nodes[nid]
            f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

        f.write(f"*ELEMENT, type=C3D4, ELSET={elset_name}\n")
        for eid, (c0, c1, c2, c3) in enumerate(elems, start=1):
            f.write(f"{eid}, {c0}, {c1}, {c2}, {c3}\n")

        all_eids = list(range(1, len(elems) + 1))
        f.write(f"*ELSET,ELSET={elset_name}\n")
        write_id_rows(f, all_eids)

        all_nids = sorted(nodes.keys())
        f.write(f"*NSET,NSET={elset_name}\n")
        write_id_rows(f, all_nids)

        for mname, y_val in monitor_ys.items():
            mnids = find_layer_nids_at_y(nodes, y_val)
            f.write(f"*NSET,NSET={mname}\n")
            write_id_rows(f, mnids)

        # Pure linear elastic continuum material (-10 = no plasticity/failure)
        f.write(f"*Material={elset_name}\n")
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
                f"3,{RHO_DEM_RAW:.6g},{V_MODE:.1f},-3,{D_SPHERE:.9f},{KN_RAW:.6e},-6,{KT_RAW:.6e},{MU_DEM},"
                f"-9,{ZETA_DEM},{SIG_T_LOCK:.6e},{CFL_DEM},{TAU_S_LOCK:.6e},"
                f"{MU_ROLL_DEM},{DAMP_LOCAL_DEM},{MOM_FLAG_DEM},{sentinels},\n"
            )
            f.write("*ParticleElement\n")
            for x, y, z in particles:
                f.write(f"{x:.12g},{y:.12g},{z:.12g},{R_SPHERE:.10g},0,0,0,0,0,-9\n")

        f.write("*GravitAcc\n0,0,0,\n")
        f.write("*AdaptConvertCriterion\n0\n")
        f.write("*DamageCriticalValue\n2\n")

        # D1-A: Original VBoundary.dll itype = 101 on loading end NSET=load
        f.write("*FixBoundary=load\n101,0,-1,-2,-3,-4,-5,\n")

        for mname in monitor_ys.keys():
            f.write(f"*MonitorNode={mname}\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write(f"*UpdateMonitorDataFrequency\n{mon_freq}\n")

        # Zero numerical damping (explicitly zero BOTH *DampNode and *DampStrainRate!)
        f.write("*DampNode\n2,0,0.0,\n")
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
        f.write("*UpdateConsoleResultFrequency\n1000\n")
        f.write(
            f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{DT_FIXED:.6e},"
            f"-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{DT_FIXED:.6e},-17,\n"
        )
        f.write("*setAccuracy\n1e-15\n")
        f.write("*Begin\n")
        f.write(f"*step {n_steps}\n")
        f.write("*End\n")


# ==============================================================================
# 5. Independent From-Disk Static Auditor (Zero Shared In-Memory Trust!)
# ==============================================================================
def parse_inp_from_disk(inp_path: Path) -> dict:
    lines = inp_path.read_text(encoding="utf-8").splitlines()
    section = None
    cur_name = None
    nodes: dict[int, tuple[float, float, float]] = {}
    elems: list[tuple[int, int, int, int, int]] = []
    nsets: dict[str, list[int]] = defaultdict(list)
    elsets: dict[str, list[int]] = defaultdict(list)
    particles: list[tuple[float, float, float, float, int, float, float, float, int]] = []
    mat_particle_lines: list[str] = []
    fix_bounds: list[tuple[str, str]] = []
    monitors: list[str] = []
    scalars: dict[str, str] = {}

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
            elif low.startswith("*nset"):
                section = "nset"
                cur_name = ln.split("NSET=")[1].strip()
            elif low.startswith("*elset"):
                section = "elset"
                cur_name = ln.split("ELSET=")[1].strip()
            elif low == "*materialparticle":
                section = "mat_particle"
            elif low == "*particleelement":
                section = "particle"
            elif low.startswith("*fixboundary="):
                bname = ln.split("=", 1)[1].strip()
                i += 1
                fix_bounds.append((bname, lines[i].strip()))
                section = None
            elif low.startswith("*monitornode="):
                mname = ln.split("=", 1)[1].strip()
                monitors.append(mname)
                i += 1
                section = None
            elif low.startswith("*step"):
                scalars["*step"] = ln.split()[1].strip()
                section = None
            elif low in (
                "*dampnode",
                "*dampstrainrate",
                "*timestepsize",
                "*updatemonitordatafrequency",
                "*outresultfilefrequency",
                "*outcontinuumstresfilefrequency",
                "*calulationtype",
            ):
                i += 1
                scalars[low] = lines[i].strip()
                section = None
            else:
                section = None
            i += 1
            continue

        if section == "node":
            parts = [p.strip() for p in ln.split(",") if p.strip()]
            nodes[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]))
        elif section == "elem":
            parts = [int(p.strip()) for p in ln.split(",") if p.strip()]
            elems.append((parts[0], parts[1], parts[2], parts[3], parts[4]))
        elif section == "nset":
            for p in ln.split(","):
                if p.strip():
                    nsets[cur_name].append(int(p.strip()))
        elif section == "elset":
            for p in ln.split(","):
                if p.strip():
                    elsets[cur_name].append(int(p.strip()))
        elif section == "mat_particle":
            mat_particle_lines.append(ln)
        elif section == "particle":
            parts = [p.strip() for p in ln.split(",") if p.strip()]
            particles.append(
                (
                    float(parts[0]),
                    float(parts[1]),
                    float(parts[2]),
                    float(parts[3]),
                    int(parts[4]),
                    float(parts[5]),
                    float(parts[6]),
                    float(parts[7]),
                    int(parts[8]),
                )
            )
        i += 1

    return {
        "sha256": hashlib.sha256(inp_path.read_bytes()).hexdigest(),
        "size_bytes": inp_path.stat().st_size,
        "nodes": nodes,
        "elems": elems,
        "nsets": dict(nsets),
        "elsets": dict(elsets),
        "particles": particles,
        "mat_particle": mat_particle_lines,
        "fix_bounds": fix_bounds,
        "monitors": monitors,
        "scalars": scalars,
    }


def audit_single_deck(inp_path: Path, expected_y_Load: float, expected_y_iface: float | None, expected_len_fem: float, expected_len_dem: float) -> tuple[dict, np.ndarray | None]:
    d = parse_inp_from_disk(inp_path)
    nodes = d["nodes"]
    elems = d["elems"]

    # 1. Mesh connectivity, orphan nodes, positive volume, conforming shared faces
    used_nids: set[int] = set()
    vols = []
    face_to_elems: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for idx, (eid, n0, n1, n2, n3) in enumerate(elems):
        used_nids.update((n0, n1, n2, n3))
        p0 = np.array(nodes[n0])
        p1 = np.array(nodes[n1])
        p2 = np.array(nodes[n2])
        p3 = np.array(nodes[n3])
        vol = float(np.linalg.det(np.stack([p1 - p0, p2 - p0, p3 - p0], axis=1)) / 6.0)
        vols.append(vol)
        for ftri in ((n0, n1, n2), (n0, n1, n3), (n0, n2, n3), (n1, n2, n3)):
            face_to_elems[tuple(sorted(ftri))].append(idx)

    orphan_nodes = len(nodes) - len(used_nids)
    face_counts = Counter(len(v) for v in face_to_elems.values())
    # Connected components of tets via shared faces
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
    tet_components = len({find(i) for i in range(len(elems))})
    vol_sum = float(sum(vols))
    vol_expected = A_AREA * expected_len_fem

    assert orphan_nodes == 0, f"{inp_path.name}: orphan_nodes={orphan_nodes}"
    assert set(face_counts.keys()) == {1, 2}, f"{inp_path.name}: non-manifold face counts {face_counts}"
    assert tet_components == 1, f"{inp_path.name}: disconnected tet components={tet_components}"
    assert min(vols) > 0.0 and abs(vol_sum - vol_expected) < 1e-12, f"{inp_path.name}: bad tet volume"

    # Check exterior boundary area == 2*A + 4*B*L_fem (proves ZERO internal unshared cracked faces!)
    ext_faces = [ftri for ftri, adj in face_to_elems.items() if len(adj) == 1]
    ext_area = 0.0
    for n0, n1, n2 in ext_faces:
        pa, pb, pc = np.array(nodes[n0]), np.array(nodes[n1]), np.array(nodes[n2])
        ext_area += 0.5 * float(np.linalg.norm(np.cross(pb - pa, pc - pa)))
    expected_ext_area = 2.0 * A_AREA + 4.0 * B_WIDTH * expected_len_fem
    assert abs(ext_area - expected_ext_area) < 1e-11, f"{inp_path.name}: internal hanging diagonal! ext_area={ext_area} vs {expected_ext_area}"

    # 2. Boundary & Monitor NSET audit
    load_nids = d["nsets"].get("load", [])
    load_ys = [nodes[nid][1] for nid in load_nids]
    assert len(load_nids) == 49 and max(abs(y - expected_y_Load) for y in load_ys) < 1e-12
    assert d["fix_bounds"] == [("load", "101,0,-1,-2,-3,-4,-5,")], f"Bad FixBoundary: {d['fix_bounds']}"

    # 3. Time step, output frequencies & zero damping audit
    sc = d["scalars"]
    ts_cols = [c.strip() for c in sc["*timestepsize"].split(",") if c.strip()]
    assert ts_cols[0] == "0" and abs(float(ts_cols[7]) - DT_FIXED) < 1e-18 and abs(float(ts_cols[16]) - DT_FIXED) < 1e-18
    assert sc["*dampnode"] == "2,0,0.0,"
    assert sc["*dampstrainrate"] == "0,0,-2,-3,-4,-5,-6,"
    assert int(sc["*outcontinuumstresfilefrequency"]) == 100000000

    # 4. DEM audit (if present)
    dem_report = None
    p_coords = None
    if d["particles"]:
        mp_cols = [c.strip() for c in d["mat_particle"][0].split(",") if c.strip()]
        rho0_in = float(mp_cols[1])
        v_in = float(mp_cols[2])
        kn_in = float(mp_cols[5])
        kt_in = float(mp_cols[7])
        zeta_in = float(mp_cols[10])
        damp_loc_in = float(mp_cols[15])
        assert abs(v_in - 2.0) < 1e-9 and zeta_in == 0.0 and damp_loc_in == 0.0

        arr = np.array([[p[0], p[1], p[2]] for p in d["particles"]], dtype=np.float64)
        rads = np.array([p[3] for p in d["particles"]], dtype=np.float64)
        v_init = np.array([[p[5], p[6], p[7]] for p in d["particles"]], dtype=np.float64)
        ifix_arr = np.array([p[8] for p in d["particles"]], dtype=np.int32)
        p_coords = arr

        r0 = float(rads[0])
        assert np.max(np.abs(rads - r0)) < 1e-15
        assert np.max(np.abs(v_init)) == 0.0 and np.all(ifix_arr == 0)

        tree = cKDTree(arr)
        pairs = tree.query_pairs(2.0 * r0 * 1.0001, output_type="ndarray")
        dists = np.linalg.norm(arr[pairs[:, 0]] - arr[pairs[:, 1]], axis=1)
        n_overlap = int(np.sum(dists < 2.0 * r0 * (1.0 - 1e-9)))
        assert n_overlap == 0, f"{inp_path.name}: {n_overlap} overlapping sphere pairs!"

        # Connected components of DEM bond network
        p_par = list(range(len(arr)))

        def find_p(u: int) -> int:
            while p_par[u] != u:
                p_par[u] = p_par[p_par[u]]
                u = p_par[u]
            return u

        for u, v in pairs:
            ru, rv = find_p(int(u)), find_p(int(v))
            if ru != rv:
                p_par[rv] = ru
        dem_components = len({find_p(i) for i in range(len(arr))})
        assert dem_components == 1

        # Exact interface 5.000 um gap
        assert expected_y_iface is not None
        gaps = expected_y_iface - (arr[:, 1] + r0)
        min_gap = float(np.min(gaps))
        n_first_layer = int(np.sum(np.abs(gaps - min_gap) < 1e-9))
        assert abs(min_gap - IFACE_GAP) < 1e-10, f"Bad interface gap: {min_gap}"
        assert n_first_layer == 68, f"Expected 68 A-layer spheres at interface, got {n_first_layer}"

        # Particle mass & linear density
        mp = rho0_in * (4.0 / 3.0) * math.pi * (r0 ** 3)
        m_total = len(arr) * mp
        lam_box = m_total / expected_len_dem
        lam_int = 128.0 * mp / C_HCP
        dem_report = {
            "N_particles": len(arr),
            "N_pp_bonds": int(len(pairs)),
            "n_overlap": n_overlap,
            "nn_dist_min_over_2r": float(np.min(dists) / (2.0 * r0)),
            "nn_dist_max_over_2r": float(np.max(dists) / (2.0 * r0)),
            "dem_components": dem_components,
            "interface_y_m": expected_y_iface,
            "interface_min_gap_um": min_gap * 1e6,
            "n_interface_A_layer_spheres": n_first_layer,
            "mp_mg": mp * 1e6,
            "total_dem_mass_g": m_total * 1e3,
            "lambda_m_int_kg_m": lam_int,
            "lambda_m_box_kg_m": lam_box,
            "phi_int": (lam_int / A_AREA) / rho0_in,
            "phi_box": (lam_box / A_AREA) / rho0_in,
            "zeta": zeta_in,
            "damp_local": damp_loc_in,
            "v_mode": v_in,
        }

    report = {
        "file": str(inp_path),
        "sha256": d["sha256"],
        "size_MB": round(d["size_bytes"] / (1024 * 1024), 3),
        "n_nodes": len(nodes),
        "n_elems": len(elems),
        "orphan_nodes": orphan_nodes,
        "tet_components": tet_components,
        "tet_vol_min": float(min(vols)),
        "tet_vol_max": float(max(vols)),
        "exterior_faces": face_counts[1],
        "interior_shared_faces": face_counts[2],
        "watertight_conforming": True,
        "load_nset_count": len(load_nids),
        "load_y_m": expected_y_Load,
        "fix_boundary": d["fix_bounds"],
        "monitors": d["monitors"],
        "step": int(sc["*step"]),
        "dt_s": float(ts_cols[7]),
        "mon_freq": int(sc["*updatemonitordatafrequency"]),
        "vtk_freq": int(sc["*outresultfilefrequency"]),
        "out_stress_vtk_freq": int(sc["*outcontinuumstresfilefrequency"]),
        "damp_node": sc["*dampnode"],
        "damp_strain_rate": sc["*dampstrainrate"],
        "dem": dem_report,
    }
    return report, p_coords


def main() -> None:
    BENCH_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Build meshes & frozen master HCP lattice
    nodes_a, elems_a, _ = build_symmetric_tet_rod(-0.400, 0.000)
    nodes_b_cap, elems_b_cap, _ = build_symmetric_tet_rod(0.000, +0.120)
    nodes_c_fem, elems_c_fem, _ = build_symmetric_tet_rod(-0.200, 0.000)
    pts_b, pts_c, hcp_meta = build_frozen_master_hcp()

    mon_a = {
        "load": 0.000,
        "M1a": -0.060,
        "M1": -0.100,
        "M1b": -0.140,
        "M2m": -0.194,
        "M3a": -0.260,
        "M3": -0.300,
        "M3b": -0.340,
    }
    mon_b = {
        "load": +0.120,
        "CapMid": +0.060,
        "CapIface": 0.000,
    }
    mon_c = {
        "load": 0.000,
        "M1a": -0.060,
        "M1": -0.100,
        "M1b": -0.140,
        "M2m": -0.194,
        "IfaceFEM": -0.200,
    }

    tiers = [
        ("formal_46000", FORMAL_DIR, STEPS_FORMAL, 5, 50, ("P0_A_pure_fem.inp", "P0_B_raw_dem.inp", "P0_C_raw_coupled.inp")),
        ("gate_200", GATE200_DIR, STEPS_GATE200, 1, 100, ("P0_A_gate200.inp", "P0_B_raw_gate200.inp", "P0_C_raw_gate200.inp")),
        ("gate_10005", GATE10005_DIR, STEPS_GATE10005, 1, 2500, ("P0_A_pulse10005.inp", "P0_B_raw_pulse10005.inp", "P0_C_raw_pulse10005.inp")),
    ]

    all_reports: dict[str, dict] = {"hcp_master_meta": hcp_meta, "tiers": {}}

    for tier_name, tdir, n_steps, mon_f, vtk_f, fnames in tiers:
        fa = tdir / fnames[0]
        fb = tdir / fnames[1]
        fc = tdir / fnames[2]

        write_p0_inp(fa, f"{tier_name}:A", nodes_a, elems_a, "rod_fem", mon_a, None, n_steps, mon_f, vtk_f)
        write_p0_inp(fb, f"{tier_name}:B-raw", nodes_b_cap, elems_b_cap, "cap_fem", mon_b, pts_b, n_steps, mon_f, vtk_f)
        write_p0_inp(fc, f"{tier_name}:C-raw", nodes_c_fem, elems_c_fem, "rod_fem", mon_c, pts_c, n_steps, mon_f, vtk_f)

        rep_a, _ = audit_single_deck(fa, expected_y_Load=0.000, expected_y_iface=None, expected_len_fem=0.400, expected_len_dem=0.0)
        rep_b, coords_b = audit_single_deck(fb, expected_y_Load=+0.120, expected_y_iface=0.000, expected_len_fem=0.120, expected_len_dem=0.400)
        rep_c, coords_c = audit_single_deck(fc, expected_y_Load=0.000, expected_y_iface=-0.200, expected_len_fem=0.200, expected_len_dem=0.200)

        # Cross-deck lattice coordinate & phase bit-identity assertion (B-raw downstream subset == C-raw!)
        b_downstream = coords_b[coords_b[:, 1] <= -0.200]
        max_coord_diff = float(np.max(np.abs(b_downstream - coords_c)))
        assert b_downstream.shape == coords_c.shape and max_coord_diff < 1e-15, f"Lattice mismatch: {max_coord_diff}"

        all_reports["tiers"][tier_name] = {
            "A": rep_a,
            "B_raw": rep_b,
            "C_raw": rep_c,
            "cross_deck_B_vs_C_max_coord_diff_m": max_coord_diff,
        }

    AUDIT_JSON.write_text(json.dumps(all_reports, indent=2, ensure_ascii=False), encoding="utf-8")
    print("=== P0 T1 BUILD & INDEPENDENT STATIC AUDIT PASSED ===")
    for tname, tdata in all_reports["tiers"].items():
        print(f"[{tname}] max_coord_diff(B_downstream, C) = {tdata['cross_deck_B_vs_C_max_coord_diff_m']:.3e} m")
        for k in ("A", "B_raw", "C_raw"):
            r = tdata[k]
            dem_str = (
                f", Np={r['dem']['N_particles']}, Nb={r['dem']['N_pp_bonds']}, gap={r['dem']['interface_min_gap_um']:.3f}um"
                if r["dem"]
                else ", pure FEM"
            )
            print(f"   {k:5s}: {Path(r['file']).name:24s} nodes={r['n_nodes']:5d}, elems={r['n_elems']:5d}, step={r['step']:5d}{dem_str}")


if __name__ == "__main__":
    main()
