"""
Parametric 3D FEM-DEM Symbiotic Model Builder for SENDB Sandstone Mixed-Mode Fracture
Benchmark: Sun et al. (2017), Chinese J. Rock Mech. Eng. 36(12): 2884-2894.

Exact 1:1 3D Specimen Geometry:
  - Length L = 180 mm (x in [-90, +90] mm)
  - Height W = 90 mm  (y in [0, 90] mm)
  - Thickness B = 72 mm (z in [-36, +36] mm)
  - Span 2d = 90 mm (supports at x = -45 mm and x = +45 mm, under FEM wings)
  - Pre-notch length a = 0.4 W = 36 mm starting at (0, 0), inclined by beta deg from +Y axis
  - Symbiotic partition:
      Left FEM wing [-90, -W_DEM/2] + Center HCP DEM [-W_DEM/2, +W_DEM/2] + Right FEM wing [+W_DEM/2, +90]
      W_DEM ~ 76 mm (interfaces at x ~ +-38 mm, cleanly inside supports at +-45 mm!)
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

SENDB_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\SENDB_multimode")

# Exact Sun et al. (2017) geometry (meters)
L_BEAM = 0.180
W_BEAM = 0.090
B_BEAM = 0.072
HALF_SPAN = 0.045
NOTCH_A = 0.036

# Sandstone macro properties (Sun et al. 2017 §2.3)
E_ROCK = 3.9e9
NU_ROCK = 0.261
RHO_ROCK = 2400.0

# Rigid steel supports / loading head
E_STEEL = 5.6e10
NU_STEEL = 0.30
RHO_STEEL = 7800.0


def hex_to_5tets(n000, n100, n110, n010, n001, n101, n111, n011, parity):
    if parity == 0:
        return [
            (n000, n100, n110, n101),
            (n000, n110, n010, n011),
            (n000, n001, n101, n011),
            (n110, n101, n111, n011),
            (n000, n110, n101, n011),
        ]
    return [
        (n100, n110, n010, n111),
        (n000, n100, n010, n001),
        (n100, n101, n001, n111),
        (n010, n001, n011, n111),
        (n100, n010, n001, n111),
    ]


def build_box_tet_mesh(xs, ys, zs, n_off, e_off):
    nx, ny, nz = len(xs), len(ys), len(zs)
    nodes = []
    nid_grid = np.zeros((nx, ny, nz), dtype=np.int64)
    cn = n_off
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                cn += 1
                nid_grid[ix, iy, iz] = cn
                nodes.append((cn, float(xs[ix]), float(ys[iy]), float(zs[iz])))
    elems = []
    ce = e_off
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            for iz in range(nz - 1):
                p = (ix + iy + iz) & 1
                for t in hex_to_5tets(
                    int(nid_grid[ix, iy, iz]),
                    int(nid_grid[ix + 1, iy, iz]),
                    int(nid_grid[ix + 1, iy + 1, iz]),
                    int(nid_grid[ix, iy + 1, iz]),
                    int(nid_grid[ix, iy, iz + 1]),
                    int(nid_grid[ix + 1, iy, iz + 1]),
                    int(nid_grid[ix + 1, iy + 1, iz + 1]),
                    int(nid_grid[ix, iy + 1, iz + 1]),
                    p,
                ):
                    ce += 1
                    elems.append((ce, t[0], t[1], t[2], t[3]))
    return nodes, elems, [n[0] for n in nodes], [e[0] for e in elems]


def build_hcp_sendb_core(w_dem_target: float = 0.076, r_nom: float = 0.0020, beta_deg: float = 0.0):
    """
    Zero-overlap 3D HCP packing with flat A-planes facing x = +-actual_w/2 (5 um gap).
    Inclined pre-notch of length a = 36 mm starting at (0, 0) rotated clockwise by beta_deg from +Y.
    """
    r = r_nom
    d = 2.0 * r
    dx_layer = math.sqrt(8.0 / 3.0) * r
    dy_row = math.sqrt(3.0) * r
    gap = 5.0e-6

    avail_x = w_dem_target - 2.0 * (r + gap)
    n_int = int(math.floor(avail_x / dx_layer))
    if n_int % 2 != 0:
        n_int -= 1
    actual_span_x = n_int * dx_layer
    x_start = -0.5 * actual_span_x
    actual_w = actual_span_x + 2.0 * (r + gap)

    # Fit z rows cleanly inside [-B/2, +B/2] = [-0.036, +0.036]
    # d = 0.004 -> 18 spheres across 0.072 m: centers at -0.034, -0.030, ..., +0.034 (18 even rows)
    nz_even = int(round(B_BEAM / d))
    z_even = np.linspace(-0.5 * (nz_even - 1) * d, 0.5 * (nz_even - 1) * d, nz_even)
    z_odd = z_even[:-1] + r  # staggered by +r (17 odd rows)

    beta_rad = math.radians(beta_deg)
    ux, uy = math.sin(beta_rad), math.cos(beta_rad)
    nx_n, ny_n = math.cos(beta_rad), -math.sin(beta_rad)

    pts = []
    for ix in range(n_int + 1):
        xv = x_start + ix * dx_layer
        is_A = (ix % 2 == 0)
        y0 = r + gap if is_A else (r + gap + r / math.sqrt(3.0))
        iy = 0
        while True:
            yv = y0 + iy * dy_row
            if yv > W_BEAM - r - gap + 1e-9:
                break
            # Check sharp inclined pre-notch: 0 <= s_par <= NOTCH_A and |s_perp| <= 1.02*r
            s_par = xv * ux + yv * uy
            s_perp = xv * nx_n + yv * ny_n
            if -1e-9 <= s_par <= NOTCH_A + 1e-9 and abs(s_perp) <= 1.02 * r:
                iy += 1
                continue
            zs = (z_even if (iy % 2 == 0) else z_odd) if is_A else (z_odd if (iy % 2 == 0) else z_even)
            for zv in zs:
                pts.append((xv, yv, float(zv)))
            iy += 1

    arr = np.array(pts, dtype=np.float64)
    dists, _ = cKDTree(arr).query(arr, k=2)
    d_min = float(dists[:, 1].min())
    if d_min < d * (1.0 - 1e-6):
        raise ValueError(f"HCP overlap: d_min={d_min:.9f} < 2r={d:.9f}")

    # Interior volume fraction away from notch (y in [0.050, 0.080])
    mask_int = (arr[:, 1] >= 0.050) & (arr[:, 1] <= 0.080)
    phi_int = (int(np.sum(mask_int)) * (4.0 / 3.0) * math.pi * (r ** 3)) / (actual_w * 0.030 * B_BEAM)
    return arr, actual_w, phi_int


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
    return "\n".join(", ".join(str(x) for x in ids[i : i + per_line]) + "," for i in range(0, len(ids), per_line))


def generate_sendb_case(
    case_name: str,
    out_inp: Path,
    beta_deg: float = 0.0,
    sigt_pa: float = 3.5e6,
    v_load_m_s: float = 0.25,
    n_steps: int = 16000,
    dt_s: float = 1.5e-7,
    vtk_freq: int = 400,
    mon_freq: int = 20,
    damp_local: float = 0.30,
) -> dict:
    r = 0.0020
    pts_dem, actual_w, phi_int = build_hcp_sendb_core(w_dem_target=0.076, r_nom=r, beta_deg=beta_deg)
    half_w = 0.5 * actual_w

    # P0-calibrated sandstone DEM parameters
    rho0_dem = RHO_ROCK / phi_int
    kn_dem = 1.2990729e7 * (E_ROCK / 28.0e9) * (r / 0.0007467955)
    kt_dem = 0.4 * kn_dem
    taus_pa = 3.0 * sigt_pa

    all_nodes, parts = [], {}
    n_off, e_off = 0, 0

    # Left & Right FEM wings: [-0.090, -half_w] and [+half_w, +0.090], y in [0, 0.090], z in [-0.036, +0.036]
    ys = np.linspace(0.0, W_BEAM, 10)
    zs = np.linspace(-0.5 * B_BEAM, 0.5 * B_BEAM, 8)
    xs_L = np.linspace(-0.5 * L_BEAM, -half_w, 7)
    xs_R = np.linspace(half_w, 0.5 * L_BEAM, 7)

    nd, el, nids, eids = build_box_tet_mesh(xs_L, ys, zs, n_off, e_off)
    all_nodes.extend(nd); parts["fem_left"] = (el, nids, eids)
    n_off += len(nd); e_off += len(el)

    nd, el, nids, eids = build_box_tet_mesh(xs_R, ys, zs, n_off, e_off)
    all_nodes.extend(nd); parts["fem_right"] = (el, nids, eids)
    n_off += len(nd); e_off += len(el)

    # Place load_head 0.25 mm above ACTUAL top DEM sphere surface (y_max + r) so contact engages smoothly with zero false face-bonding
    y_top_dem = float(pts_dem[:, 1].max() + r)
    sup_w = 0.008
    sup_h = 0.008
    zs_rig = np.linspace(-0.5 * B_BEAM - 0.002, 0.5 * B_BEAM + 0.002, 4)
    head_gap = 0.00025  # 0.25 mm > 0.1*r = 0.20 mm -> zero false bonding

    for sname, xc, y0, y1 in [
        ("support_l", -HALF_SPAN, -sup_h, 0.0),
        ("support_r", +HALF_SPAN, -sup_h, 0.0),
        ("load_head", 0.0, y_top_dem + head_gap, y_top_dem + head_gap + sup_h),
    ]:
        xs_r = np.linspace(xc - 0.5 * sup_w, xc + 0.5 * sup_w, 3)
        ys_r = np.linspace(y0, y1, 3)
        nd, el, nids, eids = build_box_tet_mesh(xs_r, ys_r, zs_rig, n_off, e_off)
        all_nodes.extend(nd); parts[sname] = (el, nids, eids)
        n_off += len(nd); e_off += len(el)

    out = [
        f"// SENDB 3D Sandstone Mixed-Mode Fracture ({case_name}) - Sun et al. (2017)",
        f"// L=180mm, W=90mm, B=72mm, 2d=90mm, a=36mm, beta={beta_deg} deg, W_DEM={actual_w*1e3:.2f}mm",
        f"// Sandstone calibrated DEM: phi_int={phi_int:.5f}, rho0={rho0_dem:.2f}, kn={kn_dem:.6e}, sigt={sigt_pa*1e-6:.3f}MPa",
        "*NODE",
    ]
    for nid, x, y, z in all_nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")

    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for _, (el, _, _) in parts.items():
        for eid, a, b, c, d_ in el:
            out.append(f"{eid}, {a}, {b}, {c}, {d_}")

    for pname, (_, nids, eids) in parts.items():
        out.append(f"*ELSET,ELSET={pname}")
        out.append(format_id_list(eids))
        out.append(f"*NSET,NSET={pname}")
        out.append(format_id_list(nids))

    for pname in parts:
        if pname in ("fem_left", "fem_right"):
            out.append(material_fem_block(pname, RHO_ROCK, E_ROCK, NU_ROCK, 5.0e7, rigid_like=False).rstrip())
        else:
            out.append(material_fem_block(pname, RHO_STEEL, E_STEEL, NU_STEEL, 2.8e9, rigid_like=True).rstrip())

    out.append("*MaterialParticle")
    out.append(
        f"3,{rho0_dem:.6f},2.2,-3,{2.0*r:.9f},{kn_dem:.6e},-6,{kt_dem:.6e},0.4,-9,{damp_local:.3f},{sigt_pa:.6e},0.2,{taus_pa:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
    )
    out.append("*ParticleElement")
    for x, y, z in pts_dem:
        out.append(f"{x:.9f},{y:.9f},{z:.9f},{r:.9f},0,0,0,0,0,-9")

    out.extend([
        "*GravitAcc\n0,0,0,",
        "*AdaptConvertCriterion\n0",
        "*DamageCriticalValue\n0.99",
        "*FixBoundary=support_l\n1,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=support_l\n2,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=support_l\n3,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=support_r\n2,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=support_r\n3,0,-1,-2,-3,-4,-5,",
        "*FixBoundary=load_head\n1,0,-1,-2,-3,-4,-5,",
        f"*FixBoundary=load_head\n2,{-abs(v_load_m_s):.6g},-1,-2,-3,-4,-5,",
        "*FixBoundary=load_head\n3,0,-1,-2,-3,-4,-5,",
        "*MonitorNode=load_head\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=support_l\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=support_r\n1,-1,-2,-3,-4,-5,-6,-7,",
        f"*UpdateMonitorDataFrequency\n{mon_freq}",
        "*DampNode\n2,0,0.05,",
        "*DampStrainRate\n0,0,-2,-3,-4,-5,-6,",
        "*CalulationType\n1",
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
        "*End\n",
    ])

    out_inp.parent.mkdir(parents=True, exist_ok=True)
    out_inp.write_text("\n".join(out), encoding="utf-8")
    return {
        "case": case_name,
        "beta_deg": beta_deg,
        "w_dem_mm": round(actual_w * 1e3, 3),
        "n_fem_elems": sum(len(v[0]) for v in parts.values()),
        "n_dem_particles": int(len(pts_dem)),
        "phi_int": round(phi_int, 5),
        "rho0_dem": round(rho0_dem, 2),
        "kn_dem": round(kn_dem, 1),
        "sigt_MPa": round(sigt_pa * 1e-6, 4),
        "v_load_m_s": v_load_m_s,
        "n_steps": n_steps,
        "dt_s": dt_s,
        "disp_total_mm": round(v_load_m_s * n_steps * dt_s * 1e3, 4),
    }


if __name__ == "__main__":
    m = generate_sendb_case("SENDB_b0_cal", SENDB_DIR / "calib" / "SENDB_b0_cal.inp", beta_deg=0.0, sigt_pa=3.5e6)
    print(json.dumps(m, indent=2))
