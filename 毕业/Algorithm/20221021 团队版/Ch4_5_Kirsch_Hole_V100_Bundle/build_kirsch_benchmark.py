# -*- coding: utf-8 -*-
r"""
Chapter 4.5 Classic Analytical Benchmark:
Kirsch (1898) Circular Hole Stress Concentration in a Biaxially Compressed Elastic Plate
(K0 = 0.5, Pure FEM vs. Symbiotic Raw vs. Symbiotic Calibrated, V100 ctype=11).

Classic Reference:
  - Kirsch, G. (1898). Die Theorie der Elastizitaet und die Beduerfnisse der Festigkeitslehre.
    Zeitschrift des Vereines deutscher Ingenieure, 42, 797-807.
  - Timoshenko, S. P., & Goodier, J. N. (1970). Theory of Elasticity (3rd ed.), Ch. 4.
  - Brady, B. H. G., & Brown, E. T. (2004). Rock Mechanics for Underground Mining, Ch. 6.

Geometry & Physics:
  - Plate: 240 x 240 x 10.68 mm^3 (2L = 240 mm, L/a = 8.0, plane stress)
  - Central circular hole: radius a = 15.0 mm
  - Inner DEM core (symbiotic): square [-40, +40]^2 \ {r < 15 mm} (D = 40 mm = 2.67a)
    with 4 flat vertical FEM-DEM coupling interfaces at x = +-40 mm, y = +-40 mm.
  - HCP stacking along Z ([0001] || Z) -> isotropic (0001) basal plane in X-Y!
  - Far-field biaxial compression (K0 = 0.5):
      sigma_y_inf = -20.0 MPa, sigma_x_inf = -10.0 MPa
    At hole boundary r = a:
      Springline (theta=0 deg, x=+-a, y=0): sigma_theta = -(3 - K0)*p = -50.0 MPa (SCF = 2.5)
      Crown      (theta=90 deg, x=0, y=+-a): sigma_theta = -(3*K0 - 1)*p = -10.0 MPa (SCF = 0.5)
    Every point in the domain stays strictly in compression -> avoids zero-gap HCP
    tension-compression bimodular pollution while exercising full 5:1 circumferential
    stress gradient and non-zero shear stress tau_{r,theta}!
"""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(BASE / "Ch4_4_Itasca_Settlement"))
import build_settlement_benchmark as bset

BUNDLE = BASE / "Ch4_5_Kirsch_Hole_V100_Bundle"
BUNDLE.mkdir(parents=True, exist_ok=True)

# Geometry (meters)
L_HALF = 0.120      # 240 mm plate -> L/a = 8.0
A_HOLE = 0.015      # 15 mm circular hole radius
R_SPHERE = 0.00125  # 1.25 mm sphere radius (d = 2.5 mm, a/r = 12)
GAP_WALL = 0.000025 # 25 um clearance on ALL 4 vertical FEM-DEM walls (< 0.1*r = 125 um)
DX_HCP = 2.0 * R_SPHERE
DY_HCP = math.sqrt(3.0) * R_SPHERE
DZ_HCP = 2.0 * math.sqrt(2.0 / 3.0) * R_SPHERE
N_Z_LAYERS = 5
T_PLATE = round(2.0 * R_SPHERE + (N_Z_LAYERS - 1) * DZ_HCP + 0.00003, 6)  # ~0.010695 m

# Snap inner FEM cavity walls [-DX_HALF, +DX_HALF] x [-DY_HALF, +DY_HALF] to EXACT symmetric
# HCP sphere envelope + 25 um gap on ALL 4 sides (eliminating +X / +Y remainder gaps!):
# - X: 32 spheres on even rows at x = (-31/2 + ix)*2r -> outer surface at +-32*r = +-40.000 mm
# - Y: 37 rows symmetric around y=0 (iy = -18..+18) -> outer surface at +-(18*dy + r) = +-40.22114 mm
# Wait: odd Z layers shift by y_shift = r/sqrt(3) = 0.7217 mm; to keep BOTH even and odd Z layers
# strictly inside [-DY_HALF, +DY_HALF] while even Z layers touch BOTH -DY_HALF and +DY_HALF at 25 um:
DX_HALF = round(32.0 * R_SPHERE + GAP_WALL, 6)          # 0.040025 m
DY_HALF = round(18.0 * DY_HCP + R_SPHERE + GAP_WALL, 6) # 0.040246 m
D_HALF = DX_HALF  # nominal reference for O-grid compatibility

# Material (same rock elastic constants as Ch4.1 / Ch4.4)
E_MAT = 28.0e9
NU_MAT = 0.25
RHO_MAT = 2400.0
G_MAT = E_MAT / (2.0 * (1.0 + NU_MAT))

# Far-field biaxial compression (K0 = 0.5, plane stress)
P_VERT = 20.0e6     # |sigma_y^inf| = 20 MPa
K0_LAT = 0.5        # |sigma_x^inf| = 10 MPa
SIG_Y_INF = -P_VERT
SIG_X_INF = -K0_LAT * P_VERT
EPS_Y_INF = (SIG_Y_INF - NU_MAT * SIG_X_INF) / E_MAT   # -625.00e-6
EPS_X_INF = (SIG_X_INF - NU_MAT * SIG_Y_INF) / E_MAT   # -178.57e-6
UX_BOUND = abs(EPS_X_INF) * L_HALF                     # 21.4286 um inward on x=+-L
UY_BOUND = abs(EPS_Y_INF) * L_HALF                     # 75.0000 um inward on y=+-L


def kirsch_analytical_plane_stress(r, theta_from_x):
    """
    Exact Kirsch (1898) plane-stress solution for far-field sigma_x = -K0*p, sigma_y = -p.
    theta_from_x = 0 at springline (x=+r, y=0), pi/2 at crown (x=0, y=+r).
    Returns (sigma_r, sigma_theta, tau_rtheta, u_r, u_theta) in Pa and m.
    """
    p = P_VERT
    k0 = K0_LAT
    a2 = (A_HOLE / r) ** 2
    a4 = a2 * a2
    c2 = np.cos(2.0 * theta_from_x)
    s2 = np.sin(2.0 * theta_from_x)
    # Note: major compression is along Y (theta=pi/2), minor along X (theta=0),
    # so cos(2*(theta - pi/2)) = -cos(2*theta), sin(2*(theta - pi/2)) = -sin(2*theta).
    sig_r = -0.5 * p * (1.0 + k0) * (1.0 - a2) + 0.5 * p * (1.0 - k0) * (1.0 - 4.0 * a2 + 3.0 * a4) * c2
    sig_t = -0.5 * p * (1.0 + k0) * (1.0 + a2) - 0.5 * p * (1.0 - k0) * (1.0 + 3.0 * a4) * c2
    tau_rt = -0.5 * p * (1.0 - k0) * (1.0 + 2.0 * a2 - 3.0 * a4) * s2
    # Plane stress Kolosov constant kappa = (3 - nu) / (1 + nu)
    kappa = (3.0 - NU_MAT) / (1.0 + NU_MAT)
    # u_r, u_theta (verified via strain-displacement & Hooke's law)
    ur_iso = -(p * (1.0 + k0) / (4.0 * G_MAT)) * (0.5 * (kappa - 1.0) * r + (A_HOLE ** 2) / r)
    ur_dev = +(p * (1.0 - k0) / (4.0 * G_MAT)) * (r + (kappa + 1.0) * (A_HOLE ** 2) / r - (A_HOLE ** 4) / (r ** 3)) * c2
    ut_dev = -(p * (1.0 - k0) / (4.0 * G_MAT)) * (r + (kappa - 1.0) * (A_HOLE ** 2) / r + (A_HOLE ** 4) / (r ** 3)) * s2
    return sig_r, sig_t, tau_rt, ur_iso + ur_dev, ut_dev


def verify_kirsch_formulas():
    """Finite-difference check of Kirsch plane-stress displacement -> strain -> stress consistency."""
    r0, th0 = 0.025, 0.6
    dr, dth = 1e-6, 1e-6
    sr, st, trt, ur, ut = kirsch_analytical_plane_stress(r0, th0)
    _, _, _, ur_rp, ut_rp = kirsch_analytical_plane_stress(r0 + dr, th0)
    _, _, _, ur_rm, ut_rm = kirsch_analytical_plane_stress(r0 - dr, th0)
    _, _, _, ur_tp, ut_tp = kirsch_analytical_plane_stress(r0, th0 + dth)
    _, _, _, ur_tm, ut_tm = kirsch_analytical_plane_stress(r0, th0 - dth)
    eps_r = (ur_rp - ur_rm) / (2 * dr)
    eps_t = ur / r0 + (ut_tp - ut_tm) / (2 * dth * r0)
    gam_rt = (ur_tp - ur_tm) / (2 * dth * r0) + (ut_rp - ut_rm) / (2 * dr) - ut / r0
    sr_chk = E_MAT / (1 - NU_MAT ** 2) * (eps_r + NU_MAT * eps_t)
    st_chk = E_MAT / (1 - NU_MAT ** 2) * (eps_t + NU_MAT * eps_r)
    trt_chk = G_MAT * gam_rt
    err = max(abs(sr - sr_chk), abs(st - st_chk), abs(trt - trt_chk)) / P_VERT
    assert err < 1e-5, f"Kirsch analytical self-check failed: rel err = {err}"
    # Check boundary traction-free at r = a
    sr_a0, st_a0, trt_a0, _, _ = kirsch_analytical_plane_stress(A_HOLE, 0.0)
    sr_a90, st_a90, trt_a90, _, _ = kirsch_analytical_plane_stress(A_HOLE, math.pi / 2.0)
    assert abs(sr_a0) < 1e-3 and abs(sr_a90) < 1e-3
    assert abs(st_a0 - (-50.0e6)) < 1.0 and abs(st_a90 - (-10.0e6)) < 1.0


def _split_hex_to_5tets(n000, n100, n010, n110, n001, n101, n011, n111, parity, coord):
    if parity % 2 == 0:
        tets = [
            (n000, n100, n110, n101),
            (n000, n110, n010, n011),
            (n000, n001, n101, n011),
            (n111, n110, n101, n011),
            (n000, n110, n101, n011),
        ]
    else:
        tets = [
            (n100, n110, n010, n111),
            (n000, n100, n010, n001),
            (n100, n101, n001, n111),
            (n010, n001, n011, n111),
            (n100, n010, n001, n111),
        ]
    out = []
    for a, b, c, d in tets:
        v = np.linalg.det(np.vstack([coord[b] - coord[a], coord[c] - coord[a], coord[d] - coord[a]]))
        assert abs(v) > 1e-18, "Degenerate tetrahedron!"
        out.append((a, b, d, c) if v < 0 else (a, b, c, d))
    return out


def build_outer_and_optional_ogrid_fem(include_ogrid: bool):
    r"""
    Build conforming C3D4 mesh:
      - Outer graded frame: [-0.120, +0.120]^2 \ [-0.040, +0.040]^2 x [0, T_PLATE]
      - If include_ogrid=True (Pure FEM), fills [-0.040, +0.040]^2 \ {r < 0.015}
        with a 4-quadrant structured O-grid whose boundary nodes and face diagonals
        conform 100% identically to the outer frame!
    """
    # 1D grid coordinates: indices 5..13 span [-DX_HALF, +DX_HALF] (X) and [-DY_HALF, +DY_HALF] (Y)
    def make_axis(d_half):
        inner = np.linspace(-d_half, +d_half, 9)
        outer_pos = np.array([0.052, 0.066, 0.082, 0.100, 0.120], dtype=np.float64)
        return np.concatenate([-outer_pos[::-1], inner, outer_pos])

    cx = make_axis(DX_HALF)
    cy = make_axis(DY_HALF)
    zs = np.array([0.0, 0.5 * T_PLATE, T_PLATE], dtype=np.float64)
    i_lo, i_hi = 5, 13  # cx[5] = -DX_HALF, cx[13] = +DX_HALF

    node_dict = {}  # rounded key -> nid
    nodes = []
    coord = {}

    def get_nid(x, y, z):
        key = (round(float(x), 8), round(float(y), 8), round(float(z), 8))
        if key not in node_dict:
            nid = len(nodes) + 1
            node_dict[key] = nid
            nodes.append((nid, float(x), float(y), float(z)))
            coord[nid] = np.array([float(x), float(y), float(z)], dtype=np.float64)
        return node_dict[key]

    elems = []
    # 1) Outer FEM frame
    for ix in range(len(cx) - 1):
        for iy in range(len(cy) - 1):
            if (i_lo <= ix < i_hi) and (i_lo <= iy < i_hi):
                continue  # inner square cutout
            for iz in range(len(zs) - 1):
                n000 = get_nid(cx[ix],     cy[iy],     zs[iz])
                n100 = get_nid(cx[ix + 1], cy[iy],     zs[iz])
                n010 = get_nid(cx[ix],     cy[iy + 1], zs[iz])
                n110 = get_nid(cx[ix + 1], cy[iy + 1], zs[iz])
                n001 = get_nid(cx[ix],     cy[iy],     zs[iz + 1])
                n101 = get_nid(cx[ix + 1], cy[iy],     zs[iz + 1])
                n011 = get_nid(cx[ix],     cy[iy + 1], zs[iz + 1])
                n111 = get_nid(cx[ix + 1], cy[iy + 1], zs[iz + 1])
                for t in _split_hex_to_5tets(n000, n100, n010, n110, n001, n101, n011, n111, ix + iy + iz, coord):
                    elems.append((len(elems) + 1, *t))

    # 2) Inner O-grid (for Pure FEM)
    if include_ogrid:
        # Radial weights s in [0, 1] (graded finer near hole r=a)
        s_vals = np.array([0.0, 0.12, 0.26, 0.42, 0.60, 0.80, 1.0], dtype=np.float64)
        n_r = len(s_vals) - 1
        n_t = i_hi - i_lo  # 8 segments per side

        quads = [
            (-0.25 * math.pi, +0.25 * math.pi, lambda it: (+DX_HALF, cy[i_lo + it]), 0),
            (+0.25 * math.pi, +0.75 * math.pi, lambda it: (cx[i_hi - it], +DY_HALF), 0),
            (+0.75 * math.pi, +1.25 * math.pi, lambda it: (-DX_HALF, cy[i_hi - it]), 0),
            (-0.75 * math.pi, -0.25 * math.pi, lambda it: (cx[i_lo + it], -DY_HALF), 0),
        ]

        # Outer boundary face diagonal parity check:
        # In outer grid, cell (ix=13, iy=i_lo+it, iz) has left face at x=+D with parity (13 + 5 + it + iz) = (it + iz) mod 2.
        # In Q0, at ir = n_r-1 = 5 (outermost O-grid ring), right face is at x=+D;
        # Wait: in _split_hex_to_5tets, the 2 opposite X-faces have opposite diagonals when parity flips,
        # so let's directly check & verify face conformity across ALL faces after building!
        for q_idx, (th0, th1, outer_fn, _) in enumerate(quads):
            # Build grid of (ir, it, iz) -> nid
            qgrid = np.zeros((n_r + 1, n_t + 1, len(zs)), dtype=np.int64)
            for it in range(n_t + 1):
                ox, oy = outer_fn(it)
                th = th0 + (th1 - th0) * (it / n_t)
                ix_c, iy_c = A_HOLE * math.cos(th), A_HOLE * math.sin(th)
                for ir, s in enumerate(s_vals):
                    x = ix_c + s * (ox - ix_c)
                    y = iy_c + s * (oy - iy_c)
                    for iz, z in enumerate(zs):
                        qgrid[ir, it, iz] = get_nid(x, y, z)
            # Determine parity offset so outermost ring matches outer FEM face diagonals!
            # Test parity_shift in (0, 1) against outer grid face diagonals on the shared wall (ir = n_r - 1):
            # Outer grid existing faces:
            if q_idx == 0:
                existing_faces = set()
                for _, a, b, c, d in elems:
                    for f in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
                        existing_faces.add(tuple(sorted(f)))
            # Pick parity_shift that maximizes matched faces with existing_faces
            best_shift = 0
            best_match = -1
            for p_shift in (0, 1):
                matches = 0
                for it in range(n_t):
                    for iz in range(len(zs) - 1):
                        ir = n_r - 1
                        tets = _split_hex_to_5tets(
                            qgrid[ir, it, iz], qgrid[ir + 1, it, iz], qgrid[ir, it + 1, iz], qgrid[ir + 1, it + 1, iz],
                            qgrid[ir, it, iz + 1], qgrid[ir + 1, it, iz + 1], qgrid[ir, it + 1, iz + 1], qgrid[ir + 1, it + 1, iz + 1],
                            ir + it + iz + p_shift, coord
                        )
                        for a, b, c, d in tets:
                            for f in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
                                if tuple(sorted(f)) in existing_faces:
                                    matches += 1
                if matches > best_match:
                    best_match = matches
                    best_shift = p_shift

            for ir in range(n_r):
                for it in range(n_t):
                    for iz in range(len(zs) - 1):
                        tets = _split_hex_to_5tets(
                            qgrid[ir, it, iz], qgrid[ir + 1, it, iz], qgrid[ir, it + 1, iz], qgrid[ir + 1, it + 1, iz],
                            qgrid[ir, it, iz + 1], qgrid[ir + 1, it, iz + 1], qgrid[ir, it + 1, iz + 1], qgrid[ir + 1, it + 1, iz + 1],
                            ir + it + iz + best_shift, coord
                        )
                        for t in tets:
                            elems.append((len(elems) + 1, *t))
                            a, b, c, d = t
                            for f in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
                                existing_faces.add(tuple(sorted(f)))

    # Strict topological conformity check: every face shared by 1 (boundary) or 2 (interior) tets,
    # and all boundary faces lie strictly on known physical boundaries (outer box, z=0/T, or hole/interface)!
    face_count = {}
    for _, a, b, c, d in elems:
        for f in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            k = tuple(sorted(f))
            face_count[k] = face_count.get(k, 0) + 1
    assert max(face_count.values()) == 2, "Non-manifold face detected!"
    bad_bdy = 0
    for f, cnt in face_count.items():
        if cnt == 1:
            pts = np.array([coord[nid] for nid in f])
            on_outer = (
                np.all(np.abs(pts[:, 0] - L_HALF) < 1e-6) or np.all(np.abs(pts[:, 0] + L_HALF) < 1e-6) or
                np.all(np.abs(pts[:, 1] - L_HALF) < 1e-6) or np.all(np.abs(pts[:, 1] + L_HALF) < 1e-6) or
                np.all(np.abs(pts[:, 2] - 0.0) < 1e-6) or np.all(np.abs(pts[:, 2] - T_PLATE) < 1e-6)
            )
            on_inner_wall = (
                np.all(np.abs(pts[:, 0] - DX_HALF) < 1e-6) or np.all(np.abs(pts[:, 0] + DX_HALF) < 1e-6) or
                np.all(np.abs(pts[:, 1] - DY_HALF) < 1e-6) or np.all(np.abs(pts[:, 1] + DY_HALF) < 1e-6)
            )
            on_hole = np.all(np.abs(np.hypot(pts[:, 0], pts[:, 1]) - A_HOLE) < 1e-5)
            ok = on_outer or (on_hole if include_ogrid else on_inner_wall)
            if not ok:
                bad_bdy += 1
    assert bad_bdy == 0, f"Found {bad_bdy} non-conforming interior seam faces!"
    return nodes, elems


def build_hcp_kirsch_core(r=R_SPHERE):
    r"""
    Build zero-overlap HCP core strictly inside [-DX_HALF, +DX_HALF] x [-DY_HALF, +DY_HALF] \ {r < A_HOLE},
    centered symmetrically around (0, 0) so ALL FOUR vertical FEM walls have EXACT 25 um clearance!
    """
    dx = 2.0 * r
    dy = math.sqrt(3.0) * r
    dz = 2.0 * math.sqrt(2.0 / 3.0) * r
    z_margin = 0.5 * (T_PLATE - (2.0 * r + (N_Z_LAYERS - 1) * dz))

    pts = []
    for iz in range(N_Z_LAYERS):
        z = z_margin + r + iz * dz
        x_shift = r if (iz % 2 == 1) else 0.0
        y_shift = (r / math.sqrt(3.0)) if (iz % 2 == 1) else 0.0
        for iy in range(-18, 19):
            y = iy * dy + y_shift
            if abs(y) + r + 0.5 * GAP_WALL > DY_HALF:
                continue
            row_x_off = r if ((iy + 18) % 2 == 1) else 0.0
            for ix in range(-17, 18):
                x = (ix + 0.5) * dx + ((x_shift + row_x_off) % dx)
                if abs(x) + r + 0.5 * GAP_WALL > DX_HALF:
                    continue
                if math.hypot(x, y) >= A_HOLE + r:
                    pts.append((x, y, z))

    pts = np.array(pts, dtype=np.float64)
    pairs = cKDTree(pts).query_pairs(r=2.0 * r * 0.999)
    assert len(pairs) == 0, f"HCP overlap detected: {len(pairs)} pairs!"

    # HARD 4-WALL CLEARANCE ASSERTION (< 35 um on ALL 4 vertical walls -> guaranteed 4-wall bond_fem!)
    g_xm = (pts[:, 0].min() - r) - (-DX_HALF)
    g_xp = (+DX_HALF) - (pts[:, 0].max() + r)
    g_ym = (pts[:, 1].min() - r) - (-DY_HALF)
    g_yp = (+DY_HALF) - (pts[:, 1].max() + r)
    print(f"  [4-WALL CLEARANCE] -X={g_xm*1e6:.1f} um, +X={g_xp*1e6:.1f} um, -Y={g_ym*1e6:.1f} um, +Y={g_yp*1e6:.1f} um")
    assert all(5e-6 <= g <= 40e-6 for g in (g_xm, g_xp, g_ym, g_yp)), f"Wall clearance out of [5, 40] um: {(g_xm, g_xp, g_ym, g_yp)}"

    vol_core = ((2.0 * DX_HALF) * (2.0 * DY_HALF) - math.pi * A_HOLE ** 2) * T_PLATE
    phi = len(pts) * (4.0 / 3.0 * math.pi * r ** 3) / vol_core
    return pts, phi


def build_kirsch_case(case_name: str, out_inp: Path, mode: str) -> dict:
    is_pure_fem = (mode == "pure_fem")
    nodes, elems = build_outer_and_optional_ogrid_fem(include_ogrid=is_pure_fem)
    pts_dem, phi = (np.zeros((0, 3)), 0.74) if is_pure_fem else build_hcp_kirsch_core(R_SPHERE)

    # Outer boundary node sets
    x_pos = [nid for nid, x, y, z in nodes if abs(x - L_HALF) < 1e-6]
    x_neg = [nid for nid, x, y, z in nodes if abs(x + L_HALF) < 1e-6]
    y_pos = [nid for nid, x, y, z in nodes if abs(y - L_HALF) < 1e-6]
    y_neg = [nid for nid, x, y, z in nodes if abs(y + L_HALF) < 1e-6]
    # Anti-rigid-body Z constraint on outer perimeter midplane only (preserves plane stress!)
    z_mid_outer = [
        nid for nid, x, y, z in nodes
        if abs(z - 0.5 * T_PLATE) < 1e-6 and (abs(abs(x) - L_HALF) < 1e-6 or abs(abs(y) - L_HALF) < 1e-6)
    ]

    n_steps = 25000
    dt_s = 1.0e-7
    t_total = n_steps * dt_s  # 2.5 ms
    vx_load = UX_BOUND / t_total  # ~0.00857 m/s
    vy_load = UY_BOUND / t_total  # ~0.03000 m/s

    # P1/S2 compression-calibrated stiffness (zero per-case ad-hoc tuning!)
    kn_match = 1.2990729e7 * (E_MAT / 28.0e9) * (R_SPHERE / 0.0007467955)
    kn_raw = 3.2846e7 * (E_MAT / 28.0e9) * (R_SPHERE / 0.0007467955)
    kn_use = kn_match if mode == "sym_match" else kn_raw
    kt_use = 0.40 * kn_use
    rho0_dem = RHO_MAT / max(phi, 0.5)
    sigt_high = 5.0e8  # Elastic benchmark: zero bond breakage

    all_nids = [n[0] for n in nodes]
    all_eids = [e[0] for e in elems]

    out = [
        f"// Ch4.5 Classic Kirsch (1898) Circular Hole Stress Concentration Benchmark ({case_name}, mode={mode})",
        f"// Plate: 240x240x{T_PLATE*1e3:.2f}mm, Hole a=15mm (L/a=8), DEM [-40,+40]mm, K0=0.5 (sig_y=-20MPa, sig_x=-10MPa)",
        "*NODE",
    ]
    for nid, x, y, z in nodes:
        out.append(f"{nid}, {x:.9g}, {y:.9g}, {z:.9g}")
    out.append("*ELEMENT, type=C3D4, ELSET=Volume1")
    for eid, a, b, c, d in elems:
        out.append(f"{eid}, {a}, {b}, {c}, {d}")

    out.append("*ELSET,ELSET=fem_plate\n" + bset.format_id_list(all_eids))
    out.append("*NSET,NSET=fem_plate\n" + bset.format_id_list(all_nids))
    for name, id_list in [
        ("x_pos", x_pos), ("x_neg", x_neg),
        ("y_pos", y_pos), ("y_neg", y_neg),
        ("z_mid_outer", z_mid_outer),
    ]:
        out.append(f"*NSET,NSET={name}\n" + bset.format_id_list(id_list))

    out.append(bset.material_fem_block("fem_plate", RHO_MAT, E_MAT, NU_MAT, sigt_high, rigid_like=False).rstrip())

    if len(pts_dem) > 0:
        out.append("*MaterialParticle")
        out.append(
            f"3,{rho0_dem:.6f},2.2,-3,{2.0*R_SPHERE:.9f},{kn_use:.6e},-6,{kt_use:.6e},0.4,-9,0.400,{sigt_high:.6e},0.2,{sigt_high*3:.6e},0.0,0.0,0,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
        )
        out.append("*ParticleElement")
        for x, y, z in pts_dem:
            out.append(f"{x:.9f},{y:.9f},{z:.9f},{R_SPHERE:.9f},0,0,0,0,0,-9")

    out.extend([
        "*GravitAcc\n0,0,0,",
        "*AdaptConvertCriterion\n0",
        "*DamageCriticalValue\n0.99",
        f"*FixBoundary=x_pos\n1,{-vx_load:.8g},-1,-2,-3,-4,-5,",
        f"*FixBoundary=x_neg\n1,{+vx_load:.8g},-1,-2,-3,-4,-5,",
        f"*FixBoundary=y_pos\n2,{-vy_load:.8g},-1,-2,-3,-4,-5,",
        f"*FixBoundary=y_neg\n2,{+vy_load:.8g},-1,-2,-3,-4,-5,",
        "*FixBoundary=z_mid_outer\n3,0,-1,-2,-3,-4,-5,",
        "*MonitorNode=y_pos\n2,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=y_neg\n2,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=x_pos\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*MonitorNode=x_neg\n1,-1,-2,-3,-4,-5,-6,-7,",
        "*UpdateMonitorDataFrequency\n100",
        "*DampNode\n2,0,0.25,",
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
        "*OutResultFileFrequency\n2500",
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
        "case": case_name,
        "mode": mode,
        "n_fem_nodes": len(nodes),
        "n_fem_elems": len(elems),
        "n_dem": len(pts_dem),
        "phi": round(phi, 5),
        "T_plate_mm": round(T_PLATE * 1e3, 3),
        "kn_use": round(kn_use, 1),
        "kt_use": round(kt_use, 1),
        "ux_bound_um": round(UX_BOUND * 1e6, 3),
        "uy_bound_um": round(UY_BOUND * 1e6, 3),
        "sig_theta_springline_MPa": -50.0,
        "sig_theta_crown_MPa": -10.0,
        "F_y_farfield_kN": round(P_VERT * (2 * L_HALF) * T_PLATE / 1e3, 3),
        "F_x_farfield_kN": round(K0_LAT * P_VERT * (2 * L_HALF) * T_PLATE / 1e3, 3),
        "sha256_12": hashlib.sha256(out_inp.read_bytes()).hexdigest()[:12],
    }


if __name__ == "__main__":
    verify_kirsch_formulas()
    print("[OK] Kirsch (1898) plane-stress analytical formulas verified via FD check!")
    metas = []
    for cname, m in [
        ("K0_PureFEM_ct11", "pure_fem"),
        ("K1_Sym_Raw_ct11", "sym_raw"),
        ("K2_Sym_Match_ct11", "sym_match"),
    ]:
        meta = build_kirsch_case(cname, BUNDLE / f"{cname}.inp", m)
        metas.append(meta)
        print("[GENERATED]", meta)

    bat = [
        "@echo off",
        "REM Ch4.5 Classic Kirsch (1898) Circular Hole Stress Concentration Benchmark - V100 (ctype=11)",
        "",
    ]
    for m in metas:
        bat.append(f"echo === Running {m['case']} on V100 ===")
        bat.append(f"FemDem.exe {m['case']}.inp")
    bat.append("echo ALL 3 KIRSCH BENCHMARK CASES COMPLETED!")
    bat.append("pause")
    (BUNDLE / "RUN_CH4_5_KIRSCH_V100.bat").write_text("\n".join(bat) + "\n", encoding="utf-8")
    (BUNDLE / "manifest_kirsch.json").write_text(json.dumps(metas, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[DONE] Bundle ready in {BUNDLE}")
