import os, csv, numpy as np

ROOT = r'D:\WK\毕业\Algorithm\20221021 团队版'
D_B3 = os.path.join(ROOT, 'b3_beige_marble_d36', 'out-b3_v100_p3_d36_noov')
OUT_CSV = os.path.join(ROOT, 'audit_8797_cutter_unload', '40_B3_p3刀底承载结构统计.csv')

r_p = 0.0018
d_p = 0.0036
V_p = (4.0 / 3.0) * np.pi * (r_p ** 3)
Ly = 0.0800
R_cut = 0.2160
yc_cut = 0.2930   # bottom at 0.0770 (p=3.0mm)
xc0 = -0.0500
dt = 1.1e-7
v_cut = 1.0

def read_pts_ascii(path):
    with open(path, 'r', errors='ignore') as f:
        lines = f.readlines()
    for i, l in enumerate(lines):
        if l.startswith('POINTS '):
            n = int(l.split()[1])
            return np.fromstring(''.join(lines[i+1:i+1+n]), sep=' ', count=3*n).reshape(n, 3)

from scipy.spatial import cKDTree

def read_bonds_pts_and_broken(path):
    with open(path, 'r', errors='ignore') as f:
        txt = f.read()
    # Parse POINTS
    pi = txt.find('POINTS ')
    pi_eol = txt.find('\n', pi)
    n_pts = int(txt[pi:pi_eol].split()[1])
    li = txt.find('LINES ')
    li_eol = txt.find('\n', li)
    n_lines = int(txt[li:li_eol].split()[1])
    cd = txt.find('CELL_DATA ')
    b_pts = np.fromstring(txt[pi_eol+1:li], sep=' ', count=3*n_pts).reshape(n_pts, 3)
    line_vals = np.fromstring(txt[li_eol+1:cd], sep=' ', dtype=np.int64, count=3*n_lines).reshape(n_lines, 3)
    idx = txt.find('SCALARS broken')
    lt = txt.find('LOOKUP_TABLE', idx)
    eol = txt.find('\n', lt)
    broken = np.fromstring(txt[eol+1:], sep=' ', count=n_lines) > 0
    return b_pts, line_vals[:, 1:3], broken

print('Reading initial particles and bond topology (step 1)...')
p0 = read_pts_ascii(os.path.join(D_B3, 'b3_v100_p3_d36_noov-dem-particles-1.vtk'))
N = len(p0)
b_pts0, raw_edges, broken0 = read_bonds_pts_and_broken(os.path.join(D_B3, 'b3_v100_p3_d36_noov-dem-bonds-1.vtk'))
tree0 = cKDTree(p0)
d_map0, pid0 = tree0.query(b_pts0[raw_edges[:, 0]])
d_map1, pid1 = tree0.query(b_pts0[raw_edges[:, 1]])
print(f'Bond endpoint -> particle ID map max_err: {max(d_map0.max(), d_map1.max()):.3e} m')
edges = np.column_stack([pid0, pid1])
z_init = np.zeros(N, dtype=np.int32)
np.add.at(z_init, edges[:, 0], 1)
np.add.at(z_init, edges[:, 1], 1)
print(f'N={N}, edges={len(edges)}, mean Z_init={z_init.mean():.3f}')

def read_broken_only(path, n_lines):
    with open(path, 'r', errors='ignore') as f:
        txt = f.read()
    idx = txt.find('SCALARS broken')
    lt = txt.find('LOOKUP_TABLE', idx)
    eol = txt.find('\n', lt)
    return np.fromstring(txt[eol+1:], sep=' ', count=n_lines) > 0

# Load monitor for exact Ux(step)
mon_rows = list(csv.reader(open(os.path.join(D_B3, 'zMonitor-Node-cutter.csv'))))
mon_data = np.array([[float(x) for x in r] for r in mon_rows[1:] if len(r) == len(mon_rows[0])])
mon_step = mon_data[:, 0]
mon_ux = mon_data[:, 3]
mon_fr = -mon_data[:, 15]

def get_ux(step):
    return float(np.interp(step, mon_step, mon_ux))

# Compute window incremental SE (W1: 600k->1400k, W2: 700k->1400k)
p600 = read_pts_ascii(os.path.join(D_B3, 'b3_v100_p3_d36_noov-dem-particles-600000.vtk'))
p700 = read_pts_ascii(os.path.join(D_B3, 'b3_v100_p3_d36_noov-dem-particles-700000.vtk'))
p1400 = read_pts_ascii(os.path.join(D_B3, 'b3_v100_p3_d36_noov-dem-particles-1400000.vtk'))

d600 = np.linalg.norm(p600 - p0, axis=1)
d700 = np.linalg.norm(p700 - p0, axis=1)
d1400 = np.linalg.norm(p1400 - p0, axis=1)

for wname, s0, s1, d_a, d_b in [
    ('W1_600k_1400k', 600000, 1400000, d600, d1400),
    ('W2_700k_1400k', 700000, 1400000, d700, d1400),
    ('ALL_1_1400k', 1, 1400000, np.zeros(N), d1400),
]:
    m_st = (mon_step >= s0) & (mon_step <= s1)
    w_j = np.trapezoid(mon_fr[m_st], mon_ux[m_st])
    dL = mon_ux[m_st][-1] - mon_ux[m_st][0]
    dn2 = int(np.sum(d_b > 0.002) - np.sum(d_a > 0.002))
    dn5 = int(np.sum(d_b > 0.005) - np.sum(d_a > 0.005))
    v_bulk_2 = dn2 * V_p / 0.565
    v_solid_2 = dn2 * V_p
    se_bulk = (w_j / v_bulk_2) / 1e6
    se_solid = (w_j / v_solid_2) / 1e6
    q_bulk_cm3_m = (v_bulk_2 * 1e6) / dL
    print(f'SE [{wname}] dL={dL:.4f}m, W={w_j:.1f}J, dN(>2mm)={dn2} (>5mm={dn5}):')
    print(f'  V_bulk(phi=0.565)={v_bulk_2*1e6:.2f} cm3 (Q={q_bulk_cm3_m:.1f} cm3/m) -> SE_bulk={se_bulk:.2f} MJ/m3 ({se_bulk/3.6:.2f} kWh/m3)')
    print(f'  V_solid(no_void) ={v_solid_2*1e6:.2f} cm3 -> SE_solid={se_solid:.2f} MJ/m3 ({se_solid/3.6:.2f} kWh/m3)')

# Analyze 5 steady-state frames for under-tip / front-arc / rear-wake / intact-ref
frames = [600000, 800000, 1000000, 1200000, 1400000]
z_half = 0.0090   # |z| <= 9mm = cutter tip width 18mm
y_bot_zone = 0.0650  # top 15mm layer [0.065, 0.080]
y_top_zone = 0.0800

csv_rows = []
for st in frames:
    ux = get_ux(st)
    xc = xc0 + ux
    pk = read_pts_ascii(os.path.join(D_B3, f'b3_v100_p3_d36_noov-dem-particles-{st}.vtk'))
    brk = read_broken_only(os.path.join(D_B3, f'b3_v100_p3_d36_noov-dem-bonds-{st}.vtk'), len(edges))
    # Intact bond count per particle at this step
    z_now = np.zeros(N, dtype=np.int32)
    intact_edges = edges[~brk]
    np.add.at(z_now, intact_edges[:, 0], 1)
    np.add.at(z_now, intact_edges[:, 1], 1)
    disp = np.linalg.norm(pk - p0, axis=1)
    debonded = (z_now == 0) & (z_init > 0)
    partial_dmg = (z_now < z_init) & (z_now > 0)

    # Define spatial zones relative to xc: (name, x_lo, x_hi)
    zones = [
        ('under_tip_[-10,+10mm]', xc - 0.010, xc + 0.010),
        ('front_arc_(+10,+36mm]', xc + 0.010, xc + 0.036),
        ('rear_wake_[-50,-10mm)', max(0.0, xc - 0.050), xc - 0.010),
        ('intact_ref_[180,240mm]', 0.180, 0.240),
    ]

    for zname, xlo, xhi in zones:
        if xhi <= xlo + 1e-4:
            continue
        # Initial particles belonging to this zone box: x in [xlo, xhi], y in [0.065, 0.080], |z| <= 9mm
        m_init = (p0[:,0] >= xlo) & (p0[:,0] < xhi) & (p0[:,1] >= y_bot_zone) & (p0[:,1] <= y_top_zone) & (np.abs(p0[:,2]) <= z_half)
        # Currently PRESENT particles inside this 3D spatial box
        m_now = (pk[:,0] >= xlo) & (pk[:,0] < xhi) & (pk[:,1] >= y_bot_zone) & (pk[:,1] <= y_top_zone) & (np.abs(pk[:,2]) <= z_half)
        V_zone = (xhi - xlo) * (y_top_zone - y_bot_zone) * (2.0 * z_half)
        n_init = int(m_init.sum())
        n_present = int(m_now.sum())
        phi_init = n_init * V_p / V_zone
        phi_present = n_present * V_p / V_zone

        # Among initial particles in this zone
        n_debond_init = int(np.sum(m_init & debonded))
        n_partdmg_init = int(np.sum(m_init & partial_dmg))
        n_d2 = int(np.sum(m_init & (disp > 0.002)))
        n_d5 = int(np.sum(m_init & (disp > 0.005)))
        n_d10 = int(np.sum(m_init & (disp > 0.010)))

        # Retained vs escaped among debonded particles originally in this zone
        # Retained in groove = currently within |z|<=15mm and y in [0.062, 0.082] and x in [xlo-0.01, xhi+0.01]
        in_groove_now = (np.abs(pk[:,2]) <= 0.015) & (pk[:,1] >= 0.062) & (pk[:,1] <= 0.082) & (pk[:,0] >= xlo - 0.010) & (pk[:,0] <= xhi + 0.010)
        n_debond_retained = int(np.sum(m_init & debonded & in_groove_now))
        n_debond_escaped = n_debond_init - n_debond_retained

        # Local intact coordination number
        z_intact_init_grp = float(z_now[m_init].mean()) if n_init > 0 else np.nan
        z_intact_present_grp = float(z_now[m_now].mean()) if n_present > 0 else np.nan
        z_init_grp = float(z_init[m_init].mean()) if n_init > 0 else np.nan

        # Cavity depth & continuity along x in 2mm slices (using intact/bonded particles disp<1.5mm in |z|<=9mm)
        xs_slices = np.arange(xlo, xhi - 1e-6, 0.002)
        depths_mm = []
        gaps_mm = []
        for xs in xs_slices:
            ms = (pk[:,0] >= xs) & (pk[:,0] < xs + 0.002) & (np.abs(pk[:,2]) <= z_half) & (z_now > 0) & (disp < 0.002)
            # Local cutter arc height at xs+0.001
            xm = xs + 0.001
            dx_m = xm - xc
            if abs(dx_m) < R_cut:
                y_arc = yc_cut - np.sqrt(R_cut**2 - dx_m**2)
            else:
                y_arc = Ly
            y_ref = min(y_arc, Ly)
            if ms.sum() > 0:
                ytop = pk[ms, 1].max() + r_p
            else:
                ytop = y_bot_zone
            depths_mm.append((Ly - ytop) * 1e3)
            gaps_mm.append((y_ref - ytop) * 1e3)
        mean_depth_mm = float(np.mean(depths_mm)) if depths_mm else np.nan
        max_depth_mm = float(np.max(depths_mm)) if depths_mm else np.nan
        mean_gap_mm = float(np.mean(gaps_mm)) if gaps_mm else np.nan
        cavity_cont = float(np.mean(np.array(gaps_mm) > 1.0)) if gaps_mm else np.nan  # fraction of x-slices with >1mm air gap below cutter/surface

        # Also check top 5mm sub-layer [0.075, 0.080] actual particle density (direct cutting/under-tip contact layer!)
        m_top5_init = (p0[:,0] >= xlo) & (p0[:,0] < xhi) & (p0[:,1] >= 0.075) & (p0[:,1] <= 0.080) & (np.abs(p0[:,2]) <= z_half)
        m_top5_now = (pk[:,0] >= xlo) & (pk[:,0] < xhi) & (pk[:,1] >= 0.075) & (pk[:,1] <= 0.080) & (np.abs(pk[:,2]) <= z_half)
        V_top5 = (xhi - xlo) * 0.005 * (2.0 * z_half)
        phi_top5_init = int(m_top5_init.sum()) * V_p / V_top5
        phi_top5_now = int(m_top5_now.sum()) * V_p / V_top5

        csv_rows.append({
            'step': st, 'Ux_m': round(ux, 5), 'xc_m': round(xc, 5), 'zone': zname,
            'x_lo_m': round(xlo, 4), 'x_hi_m': round(xhi, 4),
            'N_init_15mm': n_init, 'N_present_15mm': n_present,
            'N_debonded_init': n_debond_init, 'N_partial_dmg_init': n_partdmg_init,
            'N_disp_gt2mm': n_d2, 'N_disp_gt5mm': n_d5, 'N_disp_gt10mm': n_d10,
            'Z_init_mean': round(z_init_grp, 3), 'Z_intact_initgrp': round(z_intact_init_grp, 3),
            'Z_intact_present': round(z_intact_present_grp, 3),
            'phi_init_15mm': round(phi_init, 4), 'phi_present_15mm': round(phi_present, 4),
            'phi_init_top5mm': round(phi_top5_init, 4), 'phi_present_top5mm': round(phi_top5_now, 4),
            'cavity_depth_mean_mm': round(mean_depth_mm, 2), 'cavity_depth_max_mm': round(max_depth_mm, 2),
            'gap_below_arc_mean_mm': round(mean_gap_mm, 2), 'cavity_continuity_gt1mm': round(cavity_cont, 3),
            'debond_retained_in_groove': n_debond_retained, 'debond_escaped': n_debond_escaped,
            'debris_retention_ratio': round(n_debond_retained / max(n_debond_init, 1), 3) if n_debond_init > 0 else np.nan
        })

with open(OUT_CSV, 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
    w.writeheader()
    w.writerows(csv_rows)
print(f'\nWrote {OUT_CSV} ({len(csv_rows)} rows)')

# Print 5-frame steady-state average by zone
print('\n=== 5-Frame Steady-State Mean (step 600k..1400k, Ux=0.066..0.154m) ===')
for zname in ['under_tip_[-10,+10mm]', 'front_arc_(+10,+36mm]', 'rear_wake_[-50,-10mm)', 'intact_ref_[180,240mm]']:
    sub = [r for r in csv_rows if r['zone'] == zname]
    def avg(k):
        vals = [r[k] for r in sub if r[k] == r[k]]
        return np.mean(vals) if vals else np.nan
    print(f'{zname:24s}: N_init={avg("N_init_15mm"):5.1f}, N_pres={avg("N_present_15mm"):5.1f} | debond={avg("N_debonded_init"):5.1f} (ret={avg("debris_retention_ratio")*100:4.1f}%) | d>2/5/10mm={avg("N_disp_gt2mm"):4.1f}/{avg("N_disp_gt5mm"):4.1f}/{avg("N_disp_gt10mm"):4.1f} | Z_intact(pres)={avg("Z_intact_present"):.2f} (init={avg("Z_init_mean"):.2f}) | phi_15mm={avg("phi_present_15mm"):.3f}/{avg("phi_init_15mm"):.3f} | phi_top5mm={avg("phi_present_top5mm"):.3f}/{avg("phi_init_top5mm"):.3f} | depth={avg("cavity_depth_mean_mm"):4.2f}mm, gap={avg("gap_below_arc_mean_mm"):+5.2f}mm, cont(>1mm)={avg("cavity_continuity_gt1mm"):.2f}')
