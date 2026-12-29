# -*- coding: utf-8 -*-
"""
将平壁约束条带堆积 (wallpack_pos.npy) 装配进正式 D (D_d50pack_symbiotic_v2p2_ctype11.inp) 模板，
保持除 *ParticleElement 坐标外的每一行（*NODE, *ELEMENT, *ELSET, *NSET, *Material*, *FixBoundary, 控制参数）100% 字节级一致；
随后用逆向核实的 gpu_User_solver.dll (dem_bond_build + dem_fembond_build @ gap_factor=1.05) 算法
精确复算新 INP 的 DEM-DEM 键数、各 ELSET 上的 FEM-DEM 面键数、最小初始间隙与单因素差异审计报告。
"""
import os, json, hashlib, math
import numpy as np
from scipy.spatial import cKDTree

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比"
FORMAL_INP = os.path.join(BASE_DIR, r"共生\D_d50pack_symbiotic_v2p2_ctype11.inp")
TRIAL_NAME = "D_trial_WP1_wallpack_sigt2p55e6_tau765_ctype11"
TRIAL_INP  = os.path.join(OUT_DIR, TRIAL_NAME + ".inp")
DIAG_NAME  = "D_trial_WP1_diag_orf20k_stop200k_ctype11"
DIAG_INP   = os.path.join(OUT_DIR, DIAG_NAME + ".inp")

pos = np.load(os.path.join(OUT_DIR, "wallpack_pos.npy"))
R_DECK = 0.0007621092733
assert pos.shape == (6626, 3), f"Unexpected shape {pos.shape}"

with open(FORMAL_INP, "r", encoding="utf-8", errors="replace") as f:
    src_lines = [line.rstrip("\r\n") for line in f]

# Locate *ParticleElement block in Formal D
i_start = None
i_end = None
for idx, line in enumerate(src_lines):
    s = line.strip()
    if s.lower().startswith("*particleelement"):
        i_start = idx
        continue
    if i_start is not None and i_end is None and s.startswith("*"):
        i_end = idx
        break

assert i_start is not None and i_end is not None
orig_particle_lines = [l for l in src_lines[i_start+1:i_end] if l.strip() and not l.strip().startswith("//")]
assert len(orig_particle_lines) == 6626, f"Expected 6626 lines, got {len(orig_particle_lines)}"

# Inspect exact format of Formal D particle lines: e.g. "-0.008987215606,-0.004864926969,0.02019889397,0.0007621092733,0,0,0,0,0,-9,"
sample_line = orig_particle_lines[0]
has_trailing_comma = sample_line.strip().endswith(",")
suffix = f",{R_DECK:.10g},0,0,0,0,0,-9" + ("," if has_trailing_comma else "")

new_particle_lines = [
    f"{x:.10g},{y:.10g},{z:.10g}{suffix}"
    for x, y, z in pos
]

# Re-parse rounded strings to ensure 10-sig-fig text representation STILL has STRICTLY ZERO overlap & exact face-bond counts!
pos_parsed = np.array([[float(t) for t in ln.rstrip(",").split(",")[:3]] for ln in new_particle_lines], dtype=np.float64)
r_parsed = float(new_particle_lines[0].rstrip(",").split(",")[3])

# Check if text rounding introduced any microscopic (<1e-11) overlap at 2*r_parsed
tree_p = cKDTree(pos_parsed)
ov_p = tree_p.query_pairs(2.0 * r_parsed, output_type='ndarray')
if len(ov_p) > 0:
    print(f"Note: 10g rounding had {len(ov_p)} micro-pairs; switching to .12g for exact zero text overlap!")
    new_particle_lines = [
        f"{x:.12g},{y:.12g},{z:.12g}{suffix}"
        for x, y, z in pos
    ]
    pos_parsed = np.array([[float(t) for t in ln.rstrip(",").split(",")[:3]] for ln in new_particle_lines], dtype=np.float64)
    tree_p = cKDTree(pos_parsed)
    ov_p = tree_p.query_pairs(2.0 * r_parsed, output_type='ndarray')

assert len(ov_p) == 0, f"Still {len(ov_p)} overlaps after formatting!"

trial_lines = src_lines[:i_start+1] + new_particle_lines + src_lines[i_end:]
assert len(trial_lines) == len(src_lines), f"Line count mismatch: {len(trial_lines)} vs {len(src_lines)}"

with open(TRIAL_INP, "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(trial_lines) + "\n")

# Also create optional peak-window diagnostic companion deck (ONLY differs from TRIAL_INP in *OutResultFileFrequency=20000 and *step 240000)
diag_lines = list(trial_lines)
for idx, ln in enumerate(diag_lines):
    s = ln.strip().lower()
    if s == "*outresultfilefrequency":
        diag_lines[idx + 1] = "20000"
    elif s.startswith("*step "):
        diag_lines[idx] = "*step 240000"
with open(DIAG_INP, "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(diag_lines) + "\n")

# Line-by-line non-ParticleElement diff audit between FORMAL_INP and TRIAL_INP
non_particle_diffs = []
for idx in range(len(src_lines)):
    if i_start < idx < i_end:
        continue
    if src_lines[idx] != trial_lines[idx]:
        non_particle_diffs.append({"line_1based": idx + 1, "formal": src_lines[idx], "trial": trial_lines[idx]})

assert len(non_particle_diffs) == 0, f"Unexpected diffs outside *ParticleElement: {non_particle_diffs}"

# Exact solver reproduction of DEM-DEM bonds and FEM-DEM face bonds (gap_factor = 1.05) on TRIAL_INP!
nodes = {}
elems = {}
elsets = {}
sec = None
cur_elset = None
for line in trial_lines:
    s = line.strip()
    if not s or s.startswith("//"): continue
    if s.startswith("*"):
        low = s.lower()
        if low.startswith("*node"): sec = "node"
        elif low.startswith("*element"):
            sec = "elem"
            cur_elset = s.split("ELSET=")[1].strip() if "ELSET=" in s else None
        elif low.startswith("*elset"):
            sec = "elset"
            cur_elset = s.split("ELSET=")[1].strip()
            elsets.setdefault(cur_elset, set())
        else:
            sec = None
        continue
    vals = [x.strip() for x in s.rstrip(",").split(",") if x.strip()]
    if sec == "node":
        nodes[int(vals[0])] = np.array([float(vals[1]), float(vals[2]), float(vals[3])])
    elif sec == "elem":
        eid = int(vals[0])
        elems[eid] = [int(vals[1]), int(vals[2]), int(vals[3]), int(vals[4])]
        if cur_elset: elsets.setdefault(cur_elset, set()).add(eid)
    elif sec == "elset":
        for v in vals: elsets[cur_elset].add(int(v))

def closest_pt_tri_batch(p, a, b, c):
    ab = b - a; ac = c - a; ap = p - a
    d1 = np.einsum('ij,ij->i', ab, ap); d2 = np.einsum('ij,ij->i', ac, ap)
    res = np.empty_like(a)
    m1 = (d1 <= 0) & (d2 <= 0); res[m1] = a[m1]
    bp = p - b; d3 = np.einsum('ij,ij->i', ab, bp); d4 = np.einsum('ij,ij->i', ac, bp)
    m2 = (~m1) & (d3 >= 0) & (d4 <= d3); res[m2] = b[m2]
    vc = d1*d4 - d3*d2
    m3 = (~m1) & (~m2) & (vc <= 0) & (d1 >= 0) & (d3 <= 0)
    v3 = d1[m3] / (d1[m3] - d3[m3]); res[m3] = a[m3] + v3[:,None]*ab[m3]
    cp = p - c; d5 = np.einsum('ij,ij->i', ab, cp); d6 = np.einsum('ij,ij->i', ac, cp)
    m4 = (~m1) & (~m2) & (~m3) & (d6 >= 0) & (d5 <= d6); res[m4] = c[m4]
    vb = d5*d2 - d1*d6
    m5 = (~m1) & (~m2) & (~m3) & (~m4) & (vb <= 0) & (d2 >= 0) & (d6 <= 0)
    w5 = d2[m5] / (d2[m5] - d6[m5]); res[m5] = a[m5] + w5[:,None]*ac[m5]
    va = d3*d6 - d5*d4
    m6 = (~m1) & (~m2) & (~m3) & (~m4) & (~m5) & (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0)
    w6 = (d4[m6] - d3[m6]) / ((d4[m6] - d3[m6]) + (d5[m6] - d6[m6]))
    res[m6] = b[m6] + w6[:,None]*(c[m6] - b[m6])
    m7 = ~(m1 | m2 | m3 | m4 | m5 | m6)
    denom = 1.0 / (va[m7] + vb[m7] + vc[m7])
    v7 = vb[m7] * denom; w7 = vc[m7] * denom
    res[m7] = a[m7] + ab[m7]*v7[:,None] + ac[m7]*w7[:,None]
    return res

faces_idx = [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]
eids = sorted(elems.keys())
tet_coords = np.array([[nodes[nid] for nid in elems[eid]] for eid in eids])
tet_min = tet_coords.min(axis=1); tet_max = tet_coords.max(axis=1)
eid_to_set = {}
for sname, sids in elsets.items():
    for eid in sids: eid_to_set[eid] = sname

thresh = 1.05 * r_parsed + 1e-12
fembonds_by_set = {"fem_left": 0, "fem_right": 0, "plate_top": 0, "plate_bot": 0}
unique_p_by_set = {"fem_left": set(), "fem_right": set(), "plate_top": set(), "plate_bot": set()}
n_fem_penetrations = 0
min_surf_gap_m = 1e30

for pi in range(len(pos_parsed)):
    px = pos_parsed[pi]
    mask = np.all((px >= tet_min - thresh) & (px <= tet_max + thresh), axis=1)
    cand = np.where(mask)[0]
    if len(cand) == 0: continue
    tc = tet_coords[cand]
    p_rep = np.broadcast_to(px, (len(cand), 3))
    d2_min = np.full(len(cand), 1e30)
    for f0,f1,f2 in faces_idx:
        q = closest_pt_tri_batch(p_rep, tc[:,f0], tc[:,f1], tc[:,f2])
        d2 = np.sum((p_rep - q)**2, axis=1)
        d2_min = np.minimum(d2_min, d2)
    for idx_c, d2v in zip(cand, d2_min):
        d = math.sqrt(float(d2v))
        gap = d - r_parsed
        if gap < min_surf_gap_m:
            min_surf_gap_m = gap
        if d < r_parsed - 1e-12:
            n_fem_penetrations += 1
        if d <= thresh:
            sn = eid_to_set[eids[idx_c]]
            fembonds_by_set[sn] += 1
            unique_p_by_set[sn].add(pi)

dem_bonds = tree_p.query_pairs(1.05 * 2.0 * r_parsed, output_type='ndarray')
sha_trial = hashlib.sha256(open(TRIAL_INP, "rb").read()).hexdigest()
sha_diag  = hashlib.sha256(open(DIAG_INP, "rb").read()).hexdigest()

Ab = math.pi * r_parsed * r_parsed
audit = {
    "trial_inp": TRIAL_NAME + ".inp",
    "trial_sha256": sha_trial,
    "diag_companion_inp": DIAG_NAME + ".inp",
    "diag_sha256": sha_diag,
    "non_particle_line_diffs_vs_formal_D": len(non_particle_diffs),
    "N_particles": len(pos_parsed),
    "r_particle_m": r_parsed,
    "n_particle_particle_overlaps": int(len(ov_p)),
    "n_particle_fem_penetrations": int(n_fem_penetrations),
    "min_particle_fem_gap_um": round(min_surf_gap_m * 1e6, 4),
    "dem_bonds_total_1p05": int(len(dem_bonds)),
    "dem_coord_mean": round(2.0 * len(dem_bonds) / len(pos_parsed), 4),
    "fembonds_total_1p05": int(sum(fembonds_by_set.values())),
    "fembonds_by_elset": fembonds_by_set,
    "fembond_unique_particles_by_elset": {k: len(v) for k, v in unique_p_by_set.items()},
    "lateral_fembonds_left_plus_right": int(fembonds_by_set["fem_left"] + fembonds_by_set["fem_right"]),
    "lateral_bonded_area_pct_left": round(len(unique_p_by_set["fem_left"]) * Ab / (2*math.sqrt(0.025**2 - 0.00975**2)*0.025) * 100.0, 2),
    "lateral_bonded_area_pct_right": round(len(unique_p_by_set["fem_right"]) * Ab / (2*math.sqrt(0.025**2 - 0.00975**2)*0.025) * 100.0, 2),
    "vs_formal_D_fembonds": {
        "formal_D_total": 67,
        "formal_D_fem_left": "25 bonds (14 grains, 2.22% area)",
        "formal_D_fem_right": "21 bonds (14 grains, 2.22% area)",
        "formal_D_platens": "21 bonds (10 top + 11 bot)"
    }
}
print(json.dumps(audit, indent=2, ensure_ascii=False))
with open(os.path.join(OUT_DIR, "03_INP单因素差异与面键精算审计.json"), "w", encoding="utf-8") as f:
    json.dump(audit, f, indent=2, ensure_ascii=False)
