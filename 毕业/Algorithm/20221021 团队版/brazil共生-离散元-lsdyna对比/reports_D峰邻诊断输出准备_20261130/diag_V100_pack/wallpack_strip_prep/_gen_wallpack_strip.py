# -*- coding: utf-8 -*-
"""
生成与正式 D (D_d50pack_symbiotic_v2p2_ctype11.inp) 严格同颗粒数 (N=6626)、同粒径 (r=0.0007621092733 m)、
同球心域体积分数 (phi_dom=0.6201) 的平壁约束条带无序密实堆积（Lubachevsky-Stillinger 集体重排）。
唯一机制改变：在堆积弛豫阶段施加 x = ±(9.75mm - r - 2um) 平直界面壁约束，消除“从全圆盘事后一刀切删球”留下的界面空隙沟。
"""
import os, json, math, time, hashlib
import numpy as np
from scipy.spatial import cKDTree

t0 = time.time()
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比"
FORMAL_INP = os.path.join(BASE_DIR, r"共生\D_d50pack_symbiotic_v2p2_ctype11.inp")

# Exact benchmark constants from Formal D
N_PARTICLES = 6626
R_DECK = 0.0007621092733       # exact Formal D particle radius (m)
R_DISC = 0.025                 # disc radius 25 mm
T_DISC = 0.025                 # disc thickness 25 mm
X_WALL = 0.00975               # symbiotic FEM-DEM flat interface x = ±9.75 mm
WALL_CLEARANCE = 2.0e-6        # 2.0 um clearance (>0 so ZERO initial FEM penalty overlap; << 38.1 um so inside 1.05*r_p!)

# Slightly inflate target radius during LS relaxation by 1e-6 so that at exact R_DECK, particle-particle overlap is strictly 0.0!
R_RELAX = R_DECK * (1.0 + 2.0e-6)
RC_LIM = R_DISC - R_DECK - 5.0e-7          # ensure y_surf <= 25mm - 0.5um (zero platen overlap at t=0)
X_LIM  = X_WALL - R_DECK - WALL_CLEARANCE  # exact center limit so surface gap to x=±9.75mm is >= 2.0 um
Z_LO   = R_DECK
Z_HI   = T_DISC - R_DECK

def project_bounds(pos, xlim, rc_lim, zlo, zhi):
    pos[:, 0] = np.clip(pos[:, 0], -xlim, xlim)
    pos[:, 2] = np.clip(pos[:, 2], zlo, zhi)
    rho = np.hypot(pos[:, 0], pos[:, 1])
    mask = rho > rc_lim
    if np.any(mask):
        scale = rc_lim / rho[mask]
        pos[mask, 0] *= scale
        pos[mask, 1] *= scale
        pos[:, 0] = np.clip(pos[:, 0], -xlim, xlim)

def generate_wallpack_strip(seed=20261202):
    rng = np.random.default_rng(seed)
    pos = []
    while len(pos) < N_PARTICLES:
        x = rng.uniform(-X_LIM, X_LIM, size=4000)
        y = rng.uniform(-RC_LIM, RC_LIM, size=4000)
        z = rng.uniform(Z_LO, Z_HI, size=4000)
        ok = (x * x + y * y) <= (RC_LIM * RC_LIM)
        pts = np.column_stack([x[ok], y[ok], z[ok]])
        pos.extend(pts.tolist())
    pos = np.array(pos[:N_PARTICLES], dtype=np.float64)

    stages = 150
    r0frac = 0.38
    for s in range(stages):
        frac = r0frac + (1.0 - r0frac) * (s + 1) / stages
        rc = R_RELAX * frac
        target = 2.0 * rc
        skin = 2.18 * rc
        n_iters = 25 if s < int(stages * 0.8) else 50
        pairs = None
        for it in range(n_iters):
            if it % 5 == 0 or pairs is None:
                tree = cKDTree(pos)
                pairs = tree.query_pairs(skin, output_type='ndarray')
            if len(pairs) > 0:
                dvec = pos[pairs[:, 0]] - pos[pairs[:, 1]]
                dist = np.linalg.norm(dvec, axis=1)
                ov_mask = (dist < target) & (dist > 1e-15)
                if np.any(ov_mask):
                    p_act = pairs[ov_mask]
                    dv = dvec[ov_mask]
                    dl = dist[ov_mask]
                    corr = (0.42 * (target - dl) / dl)[:, None] * dv
                    np.add.at(pos, p_act[:, 0], corr)
                    np.add.at(pos, p_act[:, 1], -corr)
            project_bounds(pos, X_LIM, RC_LIM, Z_LO, Z_HI)

    # Final high-precision polish at R_RELAX so overlap at R_DECK becomes strictly 0.0!
    target = 2.0 * R_RELAX
    skin = 2.12 * R_RELAX
    for pol in range(200):
        tree = cKDTree(pos)
        pairs = tree.query_pairs(skin, output_type='ndarray')
        if len(pairs) == 0:
            break
        for _ in range(10):
            dvec = pos[pairs[:, 0]] - pos[pairs[:, 1]]
            dist = np.linalg.norm(dvec, axis=1)
            ov_mask = (dist < target) & (dist > 1e-15)
            if not np.any(ov_mask):
                break
            p_act = pairs[ov_mask]
            dv = dvec[ov_mask]
            dl = dist[ov_mask]
            corr = (0.35 * (target - dl) / dl)[:, None] * dv
            np.add.at(pos, p_act[:, 0], corr)
            np.add.at(pos, p_act[:, 1], -corr)
            project_bounds(pos, X_LIM, RC_LIM, Z_LO, Z_HI)
        # Check overlap at exact R_DECK
        tree_chk = cKDTree(pos)
        p_chk = tree_chk.query_pairs(2.0 * R_DECK, output_type='ndarray')
        if len(p_chk) == 0:
            print(f"Polished to STRICT ZERO overlap at R_DECK in polish iter {pol+1}!")
            break
        else:
            d_chk = np.linalg.norm(pos[p_chk[:,0]] - pos[p_chk[:,1]], axis=1)
            mx = float(np.max((2.0 * R_DECK - d_chk) / (2.0 * R_DECK)))
            if pol % 25 == 0:
                print(f"  polish {pol}: n_ov={len(p_chk)}, max_rel_ov={mx:.3e}")
    return pos

pos = generate_wallpack_strip(seed=20261202)
tree = cKDTree(pos)
ov_pairs = tree.query_pairs(2.0 * R_DECK, output_type='ndarray')
n_ov = len(ov_pairs)
max_rel_ov = 0.0
if n_ov > 0:
    d_ov = np.linalg.norm(pos[ov_pairs[:,0]] - pos[ov_pairs[:,1]], axis=1)
    max_rel_ov = float(np.max((2.0 * R_DECK - d_ov) / (2.0 * R_DECK)))

# Exact DEM-DEM bonds under gpu_User_solver.dll rule: d <= 1.05 * (2 * R_DECK)
bond_pairs = tree.query_pairs(1.05 * 2.0 * R_DECK, output_type='ndarray')
n_dem_bonds = len(bond_pairs)
coord_mean = 2.0 * n_dem_bonds / N_PARTICLES

# Check wall gaps to x = ±9.75 mm and y = ±25.0 mm
gap_left  = (pos[:, 0] - R_DECK) - (-X_WALL)  # >0 means no penetration into fem_left
gap_right = X_WALL - (pos[:, 0] + R_DECK)     # >0 means no penetration into fem_right
gap_top   = R_DISC - (pos[:, 1] + R_DECK)     # >0 means no penetration into plate_top
gap_bot   = (pos[:, 1] - R_DECK) - (-R_DISC)  # >0 means no penetration into plate_bot

n_left_within_105  = int(np.sum((gap_left >= 0.0) & (gap_left <= 0.05 * R_DECK)))
n_right_within_105 = int(np.sum((gap_right >= 0.0) & (gap_right <= 0.05 * R_DECK)))

# Measure internal vertical plane bond equivalence across x0 in [-7..+7] mm!
p0 = pos[bond_pairs[:, 0]]
p1 = pos[bond_pairs[:, 1]]
A_iface = 2.0 * math.sqrt(R_DISC**2 - X_WALL**2) * T_DISC
nx_eq_list = []
nx2_eq_list = []
for x0_mm in [-6.0, -4.0, -2.0, 0.0, 2.0, 4.0, 6.0]:
    x0 = x0_mm * 1e-3
    cr = ((p0[:,0] - x0) * (p1[:,0] - x0) < 0)
    vec = p1[cr] - p0[cr]
    dl = np.linalg.norm(vec, axis=1)
    cx = np.abs(vec[:,0]) / dl
    Ap = 2.0 * math.sqrt(R_DISC**2 - x0**2) * T_DISC
    nx_eq_list.append(float(np.sum(cx)) * (A_iface / Ap))
    nx2_eq_list.append(float(np.sum(cx**2)) * (A_iface / Ap))

stats = {
    "elapsed_s": round(time.time() - t0, 2),
    "N_particles": N_PARTICLES,
    "r_deck_m": R_DECK,
    "n_particle_overlaps": int(n_ov),
    "max_rel_overlap_pct": max_rel_ov * 100.0,
    "n_dem_bonds_1p05": int(n_dem_bonds),
    "coord_mean": round(coord_mean, 4),
    "min_gap_left_um": float(np.min(gap_left) * 1e6),
    "min_gap_right_um": float(np.min(gap_right) * 1e6),
    "min_gap_top_platen_um": float(np.min(gap_top) * 1e6),
    "min_gap_bot_platen_um": float(np.min(gap_bot) * 1e6),
    "n_left_grains_within_0p05rp": n_left_within_105,
    "n_right_grains_within_0p05rp": n_right_within_105,
    "internal_plane_equiv_sum_nx": round(float(np.mean(nx_eq_list)), 1),
    "internal_plane_equiv_sum_nx2": round(float(np.mean(nx2_eq_list)), 1),
}
print(json.dumps(stats, indent=2))
np.save(os.path.join(OUT_DIR, "wallpack_pos.npy"), pos)
with open(os.path.join(OUT_DIR, "01_平壁条带堆积质量核验.json"), "w", encoding="utf-8") as f:
    json.dump(stats, f, indent=2, ensure_ascii=False)
