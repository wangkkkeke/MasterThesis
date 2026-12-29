import os, numpy as np
from scipy.spatial import cKDTree

ROOT = r'D:\WK\毕业\Algorithm\20221021 团队版'
SRC_P3 = os.path.join(ROOT, 'b3_beige_marble_d36', 'b3_v100_p3_d36_noov.inp')
DST_SYM = os.path.join(ROOT, 'b3_beige_marble_d36', 'b3_v100_p3_d36_sym.inp')

# 1. Read B3_p3 pure DEM INP
with open(SRC_P3, 'r', encoding='utf-8') as f:
    src_lines = f.readlines()

i_node = next(i for i, l in enumerate(src_lines) if l.startswith('*NODE')) + 1
i_elem = next(i for i, l in enumerate(src_lines) if l.startswith('*ELEMENT'))
i_elset = next(i for i, l in enumerate(src_lines) if l.startswith('*ELSET'))
i_nset = next(i for i, l in enumerate(src_lines) if l.startswith('*NSET'))
i_mat_c = next(i for i, l in enumerate(src_lines) if l.startswith('*Material=cutter'))
i_mat_p = next(i for i, l in enumerate(src_lines) if l.startswith('*MaterialParticle'))
i_p_elem = next(i for i, l in enumerate(src_lines) if l.startswith('*ParticleElement'))
i_after_p = next(i for i in range(i_p_elem + 1, len(src_lines)) if src_lines[i].startswith('*'))

n_cutter_nodes = i_elem - i_node
n_cutter_elems = i_elset - (i_elem + 1)
print(f'Cutter mesh: {n_cutter_nodes} nodes, {n_cutter_elems} C3D4 elems')

# 2. Extract exact core DEM particles from B3_p3 (100% byte-identical coordinates!)
# Full rock: x in [0, 0.260], y in [0, 0.080], z in [-0.070, +0.070]
# Core DEM cavity: x in [0, 0.210], y in [0.035, 0.080], z in [-0.036, +0.036]
r_p = 0.0018
x_cav_max = 0.210
y_cav_min = 0.035
z_cav_half = 0.036

core_p_lines = []
core_pts = []
for l in src_lines[i_p_elem + 1:i_after_p]:
    sp = l.strip().split(',')
    x, y, z = float(sp[0]), float(sp[1]), float(sp[2])
    if (x <= x_cav_max - r_p) and (y >= y_cav_min + r_p) and (abs(z) <= z_cav_half - r_p):
        # All core particles are FREE (boundary fixed via outer FEM continuum!)
        core_p_lines.append(f'{sp[0]},{sp[1]},{sp[2]},{sp[3]},0,0,0,0,0,-9,\n')
        core_pts.append([x, y, z])

core_pts = np.array(core_pts)
tree_core = cKDTree(core_pts)
core_bonds = tree_core.query_pairs(r=1.05 * 2 * r_p, output_type='ndarray')
print(f'Core DEM particles: {len(core_pts)} (reduced by {100*(1-len(core_pts)/67346):.1f}% from 67346), core bonds={len(core_bonds)}')

# 3. Build structured conformal C3D4 FEM mesh for outer rock surrounding the DEM cavity
# Grid coordinates aligned EXACTLY to cavity planes: x=0.210, y=0.035, z=-0.036, z=+0.036
xs = np.concatenate([
    np.linspace(0.000, 0.210, 22),     # 10.0 mm spacing along groove
    np.linspace(0.210, 0.260, 6)[1:]   # 10.0 mm spacing in right backplate
])
ys = np.concatenate([
    np.linspace(0.000, 0.035, 5),      # 8.75 mm spacing under cavity
    np.linspace(0.035, 0.080, 6)[1:]   # 9.0 mm spacing along cavity walls
])
zs = np.concatenate([
    np.linspace(-0.070, -0.036, 5),    # 8.5 mm spacing on -z side
    np.linspace(-0.036, 0.036, 9)[1:], # 9.0 mm spacing across cavity width
    np.linspace(0.036, 0.070, 5)[1:]   # 8.5 mm spacing on +z side
])
nx, ny, nz = len(xs), len(ys), len(zs)
print(f'FEM structured grid: {nx}x{ny}x{nz} (cells: {(nx-1)*(ny-1)*(nz-1)})')

# Identify active FEM hex cells (outside DEM cavity)
fem_hexes = []
for ix in range(nx - 1):
    xm = 0.5 * (xs[ix] + xs[ix + 1])
    for iy in range(ny - 1):
        ym = 0.5 * (ys[iy] + ys[iy + 1])
        for iz in range(nz - 1):
            zm = 0.5 * (zs[iz] + zs[iz + 1])
            in_cav = (xm < x_cav_max) and (ym > y_cav_min) and (abs(zm) < z_cav_half)
            if not in_cav:
                fem_hexes.append((ix, iy, iz))

# Assign node IDs starting after cutter nodes
node_map = {}
fem_node_lines = []
nid_cur = n_cutter_nodes

def get_nid(ix, iy, iz):
    global nid_cur
    key = (ix, iy, iz)
    if key not in node_map:
        nid_cur += 1
        node_map[key] = nid_cur
        fem_node_lines.append(f'{nid_cur},{xs[ix]:.10f},{ys[iy]:.10f},{zs[iz]:.10f}\n')
    return node_map[key]

# Split each hex into 5 conformal tetrahedra (alternating parity (ix+iy+iz)%2 for 100% face conformity!)
fem_elem_lines = []
fem_eids = []
eid_cur = n_cutter_elems
for ix, iy, iz in fem_hexes:
    n000 = get_nid(ix,   iy,   iz)
    n100 = get_nid(ix+1, iy,   iz)
    n110 = get_nid(ix+1, iy+1, iz)
    n010 = get_nid(ix,   iy+1, iz)
    n001 = get_nid(ix,   iy,   iz+1)
    n101 = get_nid(ix+1, iy,   iz+1)
    n111 = get_nid(ix+1, iy+1, iz+1)
    n011 = get_nid(ix,   iy+1, iz+1)
    if (ix + iy + iz) % 2 == 0:
        tets = [
            (n000, n100, n110, n101),
            (n000, n110, n010, n011),
            (n000, n001, n101, n011),
            (n110, n111, n101, n011),
            (n000, n110, n101, n011),
        ]
    else:
        tets = [
            (n100, n110, n010, n111),
            (n000, n100, n010, n001),
            (n100, n101, n111, n001),
            (n010, n011, n001, n111),
            (n100, n010, n001, n111),
        ]
    for a, b, c, d in tets:
        # Ensure strictly positive signed volume (right-handed C3D4)
        pa = np.array([float(fem_node_lines[a - n_cutter_nodes - 1].split(',')[1]),
                       float(fem_node_lines[a - n_cutter_nodes - 1].split(',')[2]),
                       float(fem_node_lines[a - n_cutter_nodes - 1].split(',')[3])])
        pb = np.array([float(fem_node_lines[b - n_cutter_nodes - 1].split(',')[1]),
                       float(fem_node_lines[b - n_cutter_nodes - 1].split(',')[2]),
                       float(fem_node_lines[b - n_cutter_nodes - 1].split(',')[3])])
        pc = np.array([float(fem_node_lines[c - n_cutter_nodes - 1].split(',')[1]),
                       float(fem_node_lines[c - n_cutter_nodes - 1].split(',')[2]),
                       float(fem_node_lines[c - n_cutter_nodes - 1].split(',')[3])])
        pd = np.array([float(fem_node_lines[d - n_cutter_nodes - 1].split(',')[1]),
                       float(fem_node_lines[d - n_cutter_nodes - 1].split(',')[2]),
                       float(fem_node_lines[d - n_cutter_nodes - 1].split(',')[3])])
        if np.dot(np.cross(pb - pa, pc - pa), pd - pa) < 0:
            c, d = d, c
        eid_cur += 1
        fem_elem_lines.append(f'{eid_cur},{a},{b},{c},{d}\n')
        fem_eids.append(eid_cur)

print(f'FEM rock mesh: {len(fem_node_lines)} nodes, {len(fem_elem_lines)} C3D4 elems (conformal 5-tet)')

# Collect outer boundary NSETs for FEM rock (bottom y=0, right x=0.260, front/back |z|=0.070)
nset_bot, nset_xmax, nset_zmin, nset_zmax = [], [], [], []
for (ix, iy, iz), nid in sorted(node_map.items(), key=lambda kv: kv[1]):
    if iy == 0:
        nset_bot.append(nid)
    if ix == nx - 1:
        nset_xmax.append(nid)
    if iz == 0:
        nset_zmin.append(nid)
    if iz == nz - 1:
        nset_zmax.append(nid)
print(f'FEM boundary NSETs: bot={len(nset_bot)}, xmax={len(nset_xmax)}, zmin={len(nset_zmin)}, zmax={len(nset_zmax)}')

def format_id_lines(ids, per_line=10):
    res = []
    for k in range(0, len(ids), per_line):
        chunk = ids[k:k+per_line]
        res.append(','.join(str(x) for x in chunk) + ',\n')
    return res

# 4. Assemble B3_p3 FEM-DEM symbiosis INP
# FEM rock material matched to bm_d36_frozen: rho=2700, E=22.36 GPa, nu=0.25
# K = E / (3*(1-2*nu)) = 14.906667 GPa, G = E / (2*(1+nu)) = 8.944000 GPa
# Use linear elastic continuum (model 1, matching cutter elastic continuum card)
mat_fem_rock = [
    '*Material=rock_fem\n',
    '11,2700,2.236e+10,0.25,1.5e+09,1.5e+09,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n',
    '-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n',
    '1,1.4906667e+10,8.9440000e+09,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n',
]

out = []
out.append(f'// B3_p3 FEM-DEM SYMBIOSIS (beige marble 432x18mm steel CCS cutter, p=3.0mm, d=3.6mm bm_d36_frozen) | Core DEM={len(core_pts)} (byte-identical to B3_p3), Outer FEM={len(fem_elem_lines)} C3D4 (E=22.36GPa, nu=0.25, rho=2700)\n')
out.append('*NODE\n')
out.extend(src_lines[i_node:i_elem])
out.extend(fem_node_lines)
out.append('*ELEMENT, type=C3D4, ELSET=Volume2\n')
out.extend(src_lines[i_elem + 1:i_elset])
out.append('*ELEMENT, type=C3D4, ELSET=rock_fem\n')
out.extend(fem_elem_lines)
out.extend(src_lines[i_elset:i_nset])
out.append('*ELSET,ELSET=rock_fem\n')
out.extend(format_id_lines(fem_eids, 10))
out.extend(src_lines[i_nset:i_mat_c])
out.append('*NSET,NSET=rock_bottom\n')
out.extend(format_id_lines(nset_bot, 10))
out.append('*NSET,NSET=rock_xmax\n')
out.extend(format_id_lines(nset_xmax, 10))
out.append('*NSET,NSET=rock_zmin\n')
out.extend(format_id_lines(nset_zmin, 10))
out.append('*NSET,NSET=rock_zmax\n')
out.extend(format_id_lines(nset_zmax, 10))
out.extend(src_lines[i_mat_c:i_mat_p])
out.extend(mat_fem_rock)
out.extend(src_lines[i_mat_p:i_p_elem + 1])
out.extend(core_p_lines)

# Tail cards: add FEM rock FixBoundary before cutter FixBoundary, set step=1400000 (exact match to B3_p3)
tail = list(src_lines[i_after_p:])
new_tail = []
i = 0
while i < len(tail):
    l = tail[i]
    if l.startswith('*FixBoundary=cutter'):
        # Add FEM outer boundary constraints matching pure DEM fixed sides
        for nset_name in ['rock_bottom', 'rock_xmax', 'rock_zmin', 'rock_zmax']:
            for dof in [1, 2, 3]:
                new_tail.append(f'*FixBoundary={nset_name}\n')
                new_tail.append(f'{dof},0,-1,-2,-3,-4,-5,\n')
        new_tail.append(l)
        new_tail.append(tail[i + 1])
        i += 2
    elif l.startswith('*OutRestoreFileFrequency'):
        new_tail.append(l)
        new_tail.append('1400000\n')
        i += 2
    elif l.startswith('*OutContinuumStresFileFrequency'):
        new_tail.append(l)
        new_tail.append('2800000\n')
        i += 2
    elif l.startswith('*step '):
        new_tail.append('*step 1400000\n')
        i += 1
    else:
        new_tail.append(l)
        i += 1
out.extend(new_tail)

with open(DST_SYM, 'w', encoding='utf-8') as f:
    f.writelines(out)
print(f'Wrote {DST_SYM} ({len(out)} lines)')
