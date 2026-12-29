# -*- coding: utf-8 -*-
"""
Parametric 3D Pre-Partitioned FEM-DEM Model Builder for §5.3 Mode-I Dynamic Cracked Plate
& §5.4 Computational Efficiency Benchmark (Zhou et al., 2022, FFEMS, 45:3546-3558).

Geometry (exact Zhou et al. 2022):
  - Plate: L = 220 mm (x in [-110, +110] mm), H = 50 mm (y in [0, 50] mm), B = 5.0 mm (z in [-2.5, +2.5] mm)
  - Supports: 3-point bending span S = 180 mm (support_L at x=-90 mm, support_R at x=+90 mm, y in [-4, 0] mm)
  - Impact head: load_head at x=0 mm, y in [50, 54] mm, width 6 mm, downward impact velocity v_imp (1.5/2.0/2.5 m/s)
  - Pre-notch: vertical Mode-I notch at bottom center x=0, y in [0, 5.0] mm (sharp cutoff |x| <= 1.02*r)
  - Partitioning:
      * Symbiotic (W_DEM = 40 / 60 / 80 mm): Left FEM wing [-110, -W/2] + Center HCP DEM [-W/2, +W/2] + Right FEM wing [+W/2, +110]
      * Full DEM (W_DEM = 220 mm): Entire plate filled with HCP DEM (efficiency reference for §5.4)
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\ModeI_layered_plate")

# Specimen geometry (SI: meters)
L_PLATE = 0.220
H_PLATE = 0.050
B_PLATE = 0.005
SPAN_S = 0.180
NOTCH_LEN = 0.005

# PMMA material (Zhou et al. 2022 Table 1)
E_PMMA = 6.1e9
NU_PMMA = 0.31
RHO_PMMA = 1180.0
SIGT_PMMA = 38.0e6
TAUS_PMMA = 114.0e6  # 3 * sigt (brittle Mode-I dominant)

# Rigid steel supports & impactor
E_STEEL = 56.0e9
NU_STEEL = 0.30
RHO_STEEL = 7800.0


def hex_to_5tets(n000, n100, n110, n010, n001, n101, n111, n011, parity: int) -> list[tuple[int, int, int, int]]:
    """Conforming 5-tetrahedra decomposition of a hexahedron with alternating parity."""
    if parity == 0:
        return [
            (n000, n100, n110, n101),
            (n000, n110, n010, n011),
            (n000, n001, n101, n011),
            (n111, n110, n101, n011),
            (n000, n110, n101, n011),
        ]
    else:
        return [
            (n100, n110, n010, n111),
            (n000, n100, n010, n001),
            (n100, n101, n001, n111),
            (n010, n001, n011, n111),
            (n100, n010, n001, n111),
        ]


def build_box_tet_mesh(
    x_coords: np.ndarray,
    y_coords: np.ndarray,
    z_coords: np.ndarray,
    node_offset: int,
    elem_offset: int,
) -> tuple[list[tuple[int, float, float, float]], list[tuple[int, int, int, int, int]], list[int], list[int]]:
    nx, ny, nz = len(x_coords), len(y_coords), len(z_coords)
    nodes = []
    nid_grid = np.zeros((nx, ny, nz), dtype=np.int64)
    cur_n = node_offset
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                cur_n += 1
                nid_grid[ix, iy, iz] = cur_n
                nodes.append((cur_n, float(x_coords[ix]), float(y_coords[iy]), float(z_coords[iz])))

    elems = []
    cur_e = elem_offset
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            for iz in range(nz - 1):
                p = (ix + iy + iz) & 1
                tets = hex_to_5tets(
                    int(nid_grid[ix, iy, iz]),
                    int(nid_grid[ix + 1, iy, iz]),
                    int(nid_grid[ix + 1, iy + 1, iz]),
                    int(nid_grid[ix, iy + 1, iz]),
                    int(nid_grid[ix, iy, iz + 1]),
                    int(nid_grid[ix + 1, iy, iz + 1]),
                    int(nid_grid[ix + 1, iy + 1, iz + 1]),
                    int(nid_grid[ix, iy + 1, iz + 1]),
                    p,
                )
                for t in tets:
                    cur_e += 1
                    elems.append((cur_e, t[0], t[1], t[2], t[3]))

    node_ids = [n[0] for n in nodes]
    elem_ids = [e[0] for e in elems]
    return nodes, elems, node_ids, elem_ids


def build_hcp_particles_for_strip(w_dem_m: float, r_nom: float = 0.000625) -> tuple[np.ndarray, float, float]:
    """
    Build zero-gap HCP sphere packing inside x in [-w_dem/2, +w_dem/2], y in [0, H_PLATE], z in [-B/2, +B/2].
    Close-packed layers stacked along X so flat A-planes face both FEM interfaces at x = +-w_dem/2 with exact 5 um gap!
    Within each (y, z) plane:
      - z spacing = 2r (4 exact rows across B = 5.0 mm -> 4 * 1.25 mm = 5.0 mm!)
      - y spacing = sqrt(3) * r
    Along x:
      - layer spacing dx = sqrt(8/3) * r
    Sharp vertical Mode-I pre-notch at bottom center: remove spheres with y <= NOTCH_LEN and |x| <= 1.02 * r.
    """
    r = r_nom
    d = 2.0 * r
    dx_layer = math.sqrt(8.0 / 3.0) * r
    dy_row = math.sqrt(3.0) * r
    gap = 5.0e-6

    # Fit exact integer number of layers between -w_dem/2 + r + gap and +w_dem/2 - r - gap
    avail_x = w_dem_m - 2.0 * (r + gap)
    n_intervals = int(math.floor(avail_x / dx_layer))
    # Make n_intervals even so layer 0 and layer n_intervals are both flat A-planes facing FEM interfaces!
    if n_intervals % 2 != 0:
        n_intervals -= 1
    # Adjust r slightly so spheres span exact w_dem_m with 5 um gap on both FEM faces!
    # Or keep exact r = 0.000625 and center layers symmetrically (and place FEM interface right at x_min - r - gap)
    actual_span_x = n_intervals * dx_layer
    x_start = -0.5 * actual_span_x
    actual_w_dem = actual_span_x + 2.0 * (r + gap)

    # Standard 3D HCP close-packing with flat A-planes facing x = +-actual_w_dem/2:
    # Even/odd y-rows stagger by r in z so in-plane nearest-neighbor distance is sqrt((sqrt(3)*r)^2 + r^2) = 2r.
    # B-layer shifts by (dx=sqrt(8/3)*r, dy=r/sqrt(3), dz=+r) so interlayer distance is sqrt(8/3 + 1/3 + 1)*r = 2r.
    z_4 = np.array([-1.5 * d, -0.5 * d, 0.5 * d, 1.5 * d], dtype=np.float64)
    z_3 = np.array([-1.0 * d, 0.0, 1.0 * d], dtype=np.float64)

    pts = []
    for ix in range(n_intervals + 1):
        xv = x_start + ix * dx_layer
        is_A = (ix % 2 == 0)
        y0 = r + gap if is_A else (r + gap + r / math.sqrt(3.0))
        iy = 0
        while True:
            yv = y0 + iy * dy_row
            if yv > H_PLATE - r - gap + 1e-9:
                break
            # Sharp Mode-I vertical pre-notch at bottom center (y <= 5 mm, |x| <= 1.02 * r)
            if yv <= NOTCH_LEN + 1e-9 and abs(xv) <= 1.02 * r:
                iy += 1
                continue
            if is_A:
                zs = z_4 if (iy % 2 == 0) else z_3
            else:
                zs = z_3 if (iy % 2 == 0) else z_4
            for zv in zs:
                pts.append((xv, yv, float(zv)))
            iy += 1

    arr = np.array(pts, dtype=np.float64)
    # Hard zero-overlap verification
    from scipy.spatial import cKDTree
    dists, _ = cKDTree(arr).query(arr, k=2)
    d_min = float(dists[:, 1].min())
    if d_min < d * (1.0 - 1e-6):
        raise ValueError(f"HCP overlap detected: d_min={d_min:.9f} < 2r={d:.9f}")
    # Compute exact interior volume fraction phi_int (excluding notch region y > 0.010 m)
    mask_int = (arr[:, 1] >= 0.010) & (arr[:, 1] <= 0.040)
    n_int = int(np.sum(mask_int))
    v_spheres_int = n_int * (4.0 / 3.0) * math.pi * (r ** 3)
    v_box_int = actual_w_dem * 0.030 * B_PLATE
    phi_int = v_spheres_int / v_box_int
    return arr, actual_w_dem, phi_int


def material_fem_block(name: str, rho: float, E: float, nu: float, sigt: float, rigid_like: bool = False) -> str:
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


def format_id_list(ids: list[int], per_line: int = 10) -> str:
    lines = []
    for i in range(0, len(ids), per_line):
        lines.append(", ".join(str(x) for x in ids[i : i + per_line]) + ",")
    return "\n".join(lines) + "\n"


def generate_mode1_case(
    case_name: str,
    out_inp: Path,
    w_dem_mm: float = 60.0,
    v_imp_m_s: float = 2.0,
    n_steps: int = 12000,
    dt_s: float = 2.0e-8,
    vtk_freq: int = 250,
    mon_freq: int = 25,
    sigt_pa: float = SIGT_PMMA,
    taus_pa: float = TAUS_PMMA,
) -> dict:
    r = 0.000625
    is_full_dem = (w_dem_mm >= 219.0)
    w_dem_target = L_PLATE if is_full_dem else (w_dem_mm * 1e-3)
    pts_dem, actual_w_dem, phi_int = build_hcp_particles_for_strip(w_dem_target, r_nom=r)
    half_w = 0.5 * actual_w_dem

    # P0-calibrated PMMA DEM parameters:
    # rho0_dem = RHO_PMMA / phi_int
    # kn scaled from P0 B-match (E=28 GPa, r=0.7468 mm -> kn=1.2990729e7 N/m):
    # kn_PMMA = 1.2990729e7 * (6.1 / 28.0) * (r / 0.0007467955)
    rho0_dem = RHO_PMMA / phi_int
    kn_dem = 1.2990729e7 * (E_PMMA / 28.0e9) * (r / 0.0007467955)
    kt_dem = 0.4 * kn_dem

    all_nodes: list[tuple[int, float, float, float]] = []
    parts: dict[str, tuple[list[tuple[int, int, int, int, int]], list[int], list[int]]] = {}
    n_off, e_off = 0, 0

    # Left & Right FEM wings (for symbiotic cases)
    if not is_full_dem:
        x_left_end = -0.5 * L_PLATE
        x_right_end = +0.5 * L_PLATE
        nx_wing = max(6, int(round((abs(x_left_end) - half_w) / 0.004)) + 1)
        ny_wing = 13  # ~4 mm vertical element size
        nz_wing = 3   # 2 hex layers across 5 mm thickness (2.5 mm)
        ys = np.linspace(0.0, H_PLATE, ny_wing)
        zs = np.linspace(-0.5 * B_PLATE, 0.5 * B_PLATE, nz_wing)

        # Left wing
        xs_L = np.linspace(x_left_end, -half_w, nx_wing)
        nd, el, nids, eids = build_box_tet_mesh(xs_L, ys, zs, n_off, e_off)
        all_nodes.extend(nd); parts["fem_left"] = (el, nids, eids)
        n_off += len(nd); e_off += len(el)

        # Right wing
        xs_R = np.linspace(half_w, x_right_end, nx_wing)
        nd, el, nids, eids = build_box_tet_mesh(xs_R, ys, zs, n_off, e_off)
        all_nodes.extend(nd); parts["fem_right"] = (el, nids, eids)
        n_off += len(nd); e_off += len(el)

    # Rigid steel supports (span = 180 mm -> x = -90 mm, +90 mm) and impact head (x = 0, y in [50, 54] mm)
    sup_w = 0.006
    sup_h = 0.004
    zs_rig = np.linspace(-0.5 * B_PLATE - 0.0005, 0.5 * B_PLATE + 0.0005, 3)

    sup_y_gap = 8.0e-5 if is_full_dem else 0.0
    for sname, xc, y0, y1 in [
        ("support_l", -0.5 * SPAN_S, -sup_h - sup_y_gap, -sup_y_gap),
        ("support_r", +0.5 * SPAN_S, -sup_h - sup_y_gap, -sup_y_gap),
        ("load_head", 0.0, H_PLATE, H_PLATE + sup_h),
    ]:
        xs_r = np.linspace(xc - 0.5 * sup_w, xc + 0.5 * sup_w, 3)
        ys_r = np.linspace(y0, y1, 3)
        nd, el, nids, eids = build_box_tet_mesh(xs_r, ys_r, zs_rig, n_off, e_off)
        all_nodes.extend(nd); parts[sname] = (el, nids, eids)
        n_off += len(nd); e_off += len(el)

    # Assemble INP text
    out = []
    out.append(f"// Mode-I Dynamic Cracked Plate ({case_name}) - Zhou et al. (2022) FFEMS")
    out.append(f"// Plate: 220x50x5 mm, W_DEM={actual_w_dem*1e3:.3f} mm, v_imp={v_imp_m_s} m/s, steps={n_steps}, dt={dt_s:.1e} s")
    out.append(f"// PMMA calibrated DEM: phi_int={phi_int:.6f}, rho0={rho0_dem:.4f}, kn={kn_dem:.6e}, kt={kt_dem:.6e}, sigt={sigt_pa:.3e}")
    out.append("*NODE")
    for nid, x, y, z in all_nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")

    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for pname, (el, nids, eids) in parts.items():
        for eid, a, b, c, d_ in el:
            out.append(f"{eid}, {a}, {b}, {c}, {d_}")

    for pname, (el, nids, eids) in parts.items():
        out.append(f"*ELSET,ELSET={pname}")
        out.append(format_id_list(eids).rstrip())
        out.append(f"*NSET,NSET={pname}")
        out.append(format_id_list(nids).rstrip())

    for pname in parts:
        if pname in ("fem_left", "fem_right"):
            out.append(material_fem_block(pname, RHO_PMMA, E_PMMA, NU_PMMA, SIGT_PMMA * 10.0, rigid_like=False).rstrip())
        else:
            out.append(material_fem_block(pname, RHO_STEEL, E_STEEL, NU_STEEL, 2.8e9, rigid_like=True).rstrip())

    out.append("*MaterialParticle")
    out.append(
        f"3,{rho0_dem:.6f},2.2,-3,{2.0*r:.9f},{kn_dem:.6e},-6,{kt_dem:.6e},0.4,-9,0.0,{sigt_pa:.6e},0.2,{taus_pa:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
    )
    out.append("*ParticleElement")
    for x, y, z in pts_dem:
        out.append(f"{x:.9f},{y:.9f},{z:.9f},{r:.9f},0,0,0,0,0,-9")

    out.append("*GravitAcc\n0,0,0,")
    out.append("*AdaptConvertCriterion\n0")
    out.append("*DamageCriticalValue\n0.99")
    out.append("*FixBoundary=support_l\n1,0,-1,-2,-3,-4,-5,")
    out.append("*FixBoundary=support_l\n2,0,-1,-2,-3,-4,-5,")
    out.append("*FixBoundary=support_l\n3,0,-1,-2,-3,-4,-5,")
    out.append("*FixBoundary=support_r\n2,0,-1,-2,-3,-4,-5,")
    out.append("*FixBoundary=support_r\n3,0,-1,-2,-3,-4,-5,")
    out.append("*FixBoundary=load_head\n1,0,-1,-2,-3,-4,-5,")
    out.append(f"*FixBoundary=load_head\n2,{-abs(v_imp_m_s):.6g},-1,-2,-3,-4,-5,")
    out.append("*FixBoundary=load_head\n3,0,-1,-2,-3,-4,-5,")
    out.append("*MonitorNode=load_head\n1,-1,-2,-3,-4,-5,-6,-7,")
    out.append("*MonitorNode=support_l\n1,-1,-2,-3,-4,-5,-6,-7,")
    out.append("*MonitorNode=support_r\n1,-1,-2,-3,-4,-5,-6,-7,")
    out.append(f"*UpdateMonitorDataFrequency\n{mon_freq}")
    out.append("*DampNode\n2,0,0.0,")
    out.append("*DampStrainRate\n0,0,-2,-3,-4,-5,-6,")
    out.append("*CalulationType\n1")
    out.append("*TotalOrIncrementMethod\n1")
    out.append("*NumTHMpStep\n0,0,1")
    out.append("*DectionContactForce\n1")
    out.append("*ContactDetectionAlgorithm\n24")
    out.append("*FullContact\n1")
    out.append("*MaxContactNumber1Elem\n0,300,-2,-3,-4,-5,-6,")
    out.append("*MaxCellNum\n0,50000000,-2,-3,-4,-5,-6,")
    out.append("*OutRestoreFileFrequency\n100000000")
    out.append(f"*OutResultFileFrequency\n{vtk_freq}")
    out.append("*OutPostFormat\nvtk")
    out.append("*OutContinuumStresFileFrequency\n100000000")
    out.append("*UpdateConsoleResultFrequency\n500")
    out.append(f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{dt_s:.6e},-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{dt_s:.6e},-17,")
    out.append("*setAccuracy\n1e-15")
    out.append("*Begin")
    out.append(f"*step {n_steps}")
    out.append("*End\n")

    out_inp.parent.mkdir(parents=True, exist_ok=True)
    out_inp.write_text("\n".join(out), encoding="utf-8")

    meta = {
        "case": case_name,
        "inp_path": str(out_inp),
        "w_dem_target_mm": w_dem_mm,
        "w_dem_actual_mm": round(actual_w_dem * 1e3, 4),
        "is_full_dem": is_full_dem,
        "v_imp_m_s": v_imp_m_s,
        "n_steps": n_steps,
        "dt_s": dt_s,
        "total_time_us": round(n_steps * dt_s * 1e6, 2),
        "n_fem_nodes": len(all_nodes),
        "n_fem_elems": sum(len(v[0]) for v in parts.values()),
        "n_dem_particles": int(len(pts_dem)),
        "phi_int": round(phi_int, 6),
        "rho0_dem": round(rho0_dem, 4),
        "kn_dem": round(kn_dem, 2),
        "kt_dem": round(kt_dem, 2),
        "sigt_MPa": sigt_pa * 1e-6,
    }
    return meta


if __name__ == "__main__":
    # Generate Stage 1 200-step gate + full 12,000-step (240 us) cases
    s1_dir = BENCH_DIR / "stage1_gate"
    m_gate = generate_mode1_case("M1_W60_v2p0_gate200", s1_dir / "M1_W60_v2p0_gate200.inp", w_dem_mm=60.0, v_imp_m_s=2.0, n_steps=200, dt_s=2.0e-8, vtk_freq=100, mon_freq=10)
    print("GATE:", json.dumps(m_gate, ensure_ascii=False))
