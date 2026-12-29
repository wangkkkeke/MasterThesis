import os, time, numpy as np
from scipy.spatial import cKDTree

ROOT = r'D:\WK\毕业\Algorithm\20221021 团队版'
SRC_CUTTER_INP = os.path.join(ROOT, 'b2_beige_marble_cutter', 'b2_v100_p3_d56.inp')
OUT_DIR = os.path.join(ROOT, 'b3_beige_marble_d36')
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Packing parameters (matching B1 bm_d36_frozen: d=3.6mm, phi_s=0.5650, Z<=1.05d ~ 6.55)
d_val = 0.0036
r_val = d_val / 2.0
Lx, Ly, Lz = 0.260, 0.080, 0.140  # 260 x 80 x 140 mm
V_box = Lx * Ly * Lz
V_p = (4.0 / 3.0) * np.pi * (r_val ** 3)
phi_target = 2700.0 / 4779.0  # 0.56497175
N = int(round(phi_target * V_box / V_p))
print(f'Target B3 packing: {Lx*1e3:.0f}x{Ly*1e3:.0f}x{Lz*1e3:.0f} mm, d={d_val*1e3:.1f} mm, phi_s={phi_target:.4f}, N={N}')

lo = np.array([r_val, r_val, -Lz / 2.0 + r_val])
hi = np.array([Lx - r_val, Ly - r_val, Lz / 2.0 - r_val])

# Initialize with uniform random positions (seeded for reproducibility)
rng = np.random.default_rng(20261207)
pts = rng.uniform(lo, hi, size=(N, 3))

# Phase 1: fast soft-push to untangle large overlaps (80 iters)
t0 = time.time()
for it in range(1, 81):
    tree = cKDTree(pts)
    pairs = tree.query_pairs(r=d_val, output_type='ndarray')
    if len(pairs) == 0:
        break
    i_idx, j_idx = pairs[:, 0], pairs[:, 1]
    diff = pts[j_idx] - pts[i_idx]
    dist = np.linalg.norm(diff, axis=1)
    ov = d_val - dist
    safe_dist = np.maximum(dist, 1e-12)
    unit = diff / safe_dist[:, None]
    shift = (0.5 * ov)[:, None] * unit
    delta = np.zeros_like(pts)
    np.add.at(delta, i_idx, -shift)
    np.add.at(delta, j_idx, +shift)
    deg = np.zeros(N, dtype=np.float64)
    np.add.at(deg, i_idx, 1.0)
    np.add.at(deg, j_idx, 1.0)
    scale = np.where(deg > 1.0, 1.0 / np.maximum(1.0, 0.5 * deg), 1.0)
    pts += delta * scale[:, None]
    pts = np.clip(pts, lo, hi)
    if it in (1, 20, 40, 80):
        print(f'  Phase1 it={it:3d}: n_ov={len(pairs):6d}, max_ov={ov.max()*1e3:.5f} mm ({time.time()-t0:.1f}s)')

# Phase 2: FIRE-damped relaxation to max_ov < 0.0005 mm
v = np.zeros_like(pts)
max_ov_mm = 999.0
for it in range(1, 1501):
    tree = cKDTree(pts)
    pairs = tree.query_pairs(r=d_val, output_type='ndarray')
    if len(pairs) == 0:
        max_ov_mm = 0.0
        print(f'  Phase2 it={it:4d}: ZERO overlaps! ({time.time()-t0:.1f}s)')
        break
    i_idx, j_idx = pairs[:, 0], pairs[:, 1]
    diff = pts[j_idx] - pts[i_idx]
    dist = np.linalg.norm(diff, axis=1)
    ov = d_val - dist
    max_ov_mm = ov.max() * 1e3
    if it == 1 or it % 100 == 0 or max_ov_mm < 0.0005:
        print(f'  Phase2 it={it:4d}: n_ov={len(pairs):6d}, max_ov={max_ov_mm:.6f} mm ({time.time()-t0:.1f}s)')
    if max_ov_mm < 0.0005:
        break
    safe_dist = np.maximum(dist, 1e-12)
    unit = diff / safe_dist[:, None]
    f_pair = ov[:, None] * unit
    force = np.zeros_like(pts)
    np.add.at(force, i_idx, -f_pair)
    np.add.at(force, j_idx, +f_pair)
    if np.sum(v * force) < 0:
        v *= 0.0
    v = 0.82 * v + 0.18 * force
    pts += v
    pts = np.clip(pts, lo, hi)

# Final packing audit
tree = cKDTree(pts)
pairs_ov = tree.query_pairs(r=d_val, output_type='ndarray')
max_ov_mm = (d_val - np.linalg.norm(pts[pairs_ov[:,0]] - pts[pairs_ov[:,1]], axis=1)).max() * 1e3 if len(pairs_ov) else 0.0
pairs_bond = tree.query_pairs(r=1.05 * d_val, output_type='ndarray')
Z_105 = 2.0 * len(pairs_bond) / N
phi_actual = N * V_p / V_box
print(f'FINAL PACKING AUDIT: N={N}, phi_s={phi_actual:.4f}, n_ov={len(pairs_ov)}, max_ov={max_ov_mm:.6f} mm, Z(<=1.05d)={Z_105:.3f}, bonds={len(pairs_bond)}')

# Build particle lines: fix bottom (y <= 2*d = 7.2mm), right (x >= Lx - 2*d), front/back (|z| >= Lz/2 - 2*d)
fix_thick = 2.0 * d_val
particle_lines = []
n_fix = 0
for k in range(N):
    x, y, z = pts[k]
    is_fix = (y <= fix_thick) or (x >= Lx - fix_thick) or (abs(z) >= Lz / 2.0 - fix_thick)
    if is_fix:
        n_fix += 1
        particle_lines.append(f'{x:.10f},{y:.10f},{z:.10f},{r_val:.4f},0,0,0,0,1,-9,\n')
    else:
        particle_lines.append(f'{x:.10f},{y:.10f},{z:.10f},{r_val:.4f},0,0,0,0,0,-9,\n')
print(f'Fixed boundary particles: {n_fix} ({100*n_fix/N:.1f}%), free: {N - n_fix}')

# 2. Extract steel cutter mesh & header/footer from SRC_CUTTER_INP
with open(SRC_CUTTER_INP, 'r', encoding='utf-8') as f:
    src_lines = f.readlines()

i_node_start = next(i for i, l in enumerate(src_lines) if l.startswith('*NODE')) + 1
i_elem_start = next(i for i, l in enumerate(src_lines) if l.startswith('*ELEMENT'))
i_mat_p = next(i for i, l in enumerate(src_lines) if l.startswith('*MaterialParticle'))
i_p_elem = next(i for i, l in enumerate(src_lines) if l.startswith('*ParticleElement'))
i_after_p = next(i for i in range(i_p_elem + 1, len(src_lines)) if src_lines[i].startswith('*'))

# Parse original cutter nodes (centered at x=-0.04, y=0.303, z=0)
cutter_nodes = []
for l in src_lines[i_node_start:i_elem_start]:
    sp = l.strip().split(',')
    cutter_nodes.append((int(sp[0]), float(sp[1]), float(sp[2]), float(sp[3])))
print(f'Loaded {len(cutter_nodes)} steel cutter nodes')

mat_particle_d36 = '3,4779.0,1.0,-3,0.0036,8.2000e+07,-6,2.8700e+07,0.577,-9,0.2,1.1200e+08,0.2,4.4800e+08,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n'

# 3. Write two B3 INP files: p=3.0 mm and p=5.0 mm
# Original cutter center: (-0.040, 0.303, 0.000), R=0.216 -> bottom y=0.087
# Target rock top: Ly = 0.080
# Shift cutter x by dx=-0.010 -> xc = -0.050 (safe clearance for both p=3mm and p=5mm)
# p=3mm: bottom y=0.077 -> yc=0.293 (dy = -0.010)
# p=5mm: bottom y=0.075 -> yc=0.291 (dy = -0.012)
configs = [
    ('b3_v100_p3_d36_noov.inp', 3.0, -0.010, -0.010, -0.050, 0.293),
    ('b3_v100_p5_d36_noov.inp', 5.0, -0.010, -0.012, -0.050, 0.291),
]

for fn, p_mm, dx, dy, xc, yc in configs:
    node_lines = [f'{nid},{x+dx:.10f},{y+dy:.10f},{z:.10f}\n' for nid, x, y, z in cutter_nodes]
    # Verify cutter clearance to rock x >= 0 at y <= Ly
    ys_c = np.array([y+dy for _, _, y, _ in cutter_nodes])
    xs_c = np.array([x+dx for _, x, _, _ in cutter_nodes])
    sub_y = ys_c <= Ly + 1e-4
    x_front_actual = xs_c[sub_y].max() if np.any(sub_y) else -999.0
    y_min_actual = ys_c.min()
    print(f'{fn}: y_min={y_min_actual:.6f} (p={(Ly-y_min_actual)*1e3:.3f} mm), x_front(y<=Ly)={x_front_actual*1e3:.2f} mm (clearance={-x_front_actual*1e3:.2f} mm)')

    out = []
    out.append(f'// B3 beige-marble 432x18mm steel CCS cutter, p={p_mm:.1f}mm unrelieved, d=3.6mm frozen card (bm_d36_frozen) | v=1.000m/s, ZERO-OVERLAP (max_ov={max_ov_mm:.5f}mm, N={N})\n')
    out.append('*NODE\n')
    out.extend(node_lines)
    out.extend(src_lines[i_elem_start:i_mat_p])
    out.append('*MaterialParticle\n')
    out.append(mat_particle_d36)
    out.append('*ParticleElement\n')
    out.extend(particle_lines)

    # Tail control cards: update FixBoundary, UpdateMonitorDataFrequency, OutResultFileFrequency, TimeStepSize, step
    tail = list(src_lines[i_after_p:])
    new_tail = []
    i = 0
    while i < len(tail):
        l = tail[i]
        if l.startswith('*FixBoundary=cutter'):
            new_tail.append(l)
            new_tail.append(f'4,-4.629630,{xc:.10f},{yc:.10f},0,3,-1,1.000000,\n')
            i += 2
        elif l.startswith('*UpdateMonitorDataFrequency'):
            new_tail.append(l)
            new_tail.append('1000\n')
            i += 2
        elif l.startswith('*OutRestoreFileFrequency'):
            new_tail.append(l)
            new_tail.append('1550000\n')
            i += 2
        elif l.startswith('*OutResultFileFrequency'):
            new_tail.append(l)
            new_tail.append('100000\n')
            i += 2
        elif l.startswith('*OutContinuumStresFileFrequency'):
            new_tail.append(l)
            new_tail.append('3100000\n')
            i += 2
        elif l.startswith('*UpdateConsoleResultFrequency'):
            new_tail.append(l)
            new_tail.append('1000\n')
            i += 2
        elif l.startswith('*TimeStepSize'):
            new_tail.append(l)
            new_tail.append('0,1e5,1e-2,-3,1e-2,1e-5,-6,1.1e-07,-8,1e2,-10,1e15,-12,1.1e-07,-15,1.1e-07,-17,-18,\n')
            i += 2
        elif l.startswith('*step '):
            new_tail.append('*step 1550000\n')
            i += 1
        else:
            new_tail.append(l)
            i += 1
    out.extend(new_tail)

    dst = os.path.join(OUT_DIR, fn)
    with open(dst, 'w', encoding='utf-8') as f:
        f.writelines(out)
    print(f'  Wrote {dst} ({len(out)} lines)')
