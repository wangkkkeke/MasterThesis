# -*- coding: utf-8 -*-
"""
make_irregular_decks.py
=======================
生成两份「圆盘=DEM 不规则单粒径颗粒 / 加载板=FEM」的分区耦合 deck：

  deck A  v2kn_irreg.inp   —— 以【原有模型 brazil_ext_tangent_v2kn.inp】为底，
                              仅替换 *ParticleElement 块（规则双粒径点阵 → 不规则单粒径），
                              其余逐行不动（*MaterialParticle 的 dx=0.00152422 天然对应）。
  deck B  d50_irreg.inp    —— 以【1.inp】的加载板 FEM 网格为底（圆盘 Volume1 实体单元丢弃，
                              改由 DEM 颗粒填充 D50×T25 圆盘），参数行从 v2kn 原样搬运。

参数一律「参数对应」，不新造：材料/阻尼/时间步/接触/输出控制行全部逐字节沿用 v2kn。
"""
import os, sys, math, re, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_irregular_packing import generate, report, particle_lines, fmt

HERE = os.path.dirname(os.path.abspath(__file__))
V2KN = os.path.join(HERE, 'brazil_ext_tangent_v2kn.inp')
TEAM = r'D:\团队版-2026-10-13\团队版-2026-10-13'
INP1 = os.path.join(TEAM, '1.inp')

D_GRAIN = 1.52422e-3
R_GRAIN = D_GRAIN / 2
PHI = 0.620
STEP = 520000


def read(p):
    return open(p, 'rb').read().decode('utf-8-sig', errors='replace').replace('\r', '')


def sections(txt):
    out, cur = [], None
    for ln in txt.split('\n'):
        s = ln.strip()
        if s.startswith('*'):
            cur = [s, []]
            out.append(cur)
        elif cur is not None and s:
            cur[1].append(s)
    return out


def v2kn_parts():
    """从 v2kn 取出要原样沿用的参数行。"""
    secs = sections(read(V2KN))
    keep = {}
    for h, ls in secs:
        raw = h.split(',')[0].strip()
        key = raw.split('=')[0].strip()
        if h.startswith('*Material=plate_top'):
            keep['mat_top'] = ls
        elif h.startswith('*Material=plate_bot'):
            keep['mat_bot'] = ls
        elif key == '*MaterialParticle':
            keep['mat_particle'] = ls
        elif raw in ('*FixBoundary=plate_bot', '*FixBoundary=plate_top'):
            keep.setdefault(raw, []).append(ls)
        elif key in ('*GravitAcc', '*DampNode', '*Damp', '*CalulationType',
                     '*TotalOrIncrementMethod', '*NumTHMpStep', '*DetectionContactForce',
                     '*FullContact', '*MaxCellNum', '*MaxContactNumberTotal',
                     '*MaxElemNum1Cell', '*OutRestoreFileFrequency', '*OutResultFileFrequency',
                     '*OutPostFormat', '*OutContinuumStresFileFrequency',
                     '*UpdateConsoleResultFrequency', '*TimeStepSize', '*setAccuracy',
                     '*UpdateMonitorDataFrequency', '*UpdateBasicTestMointorFrequency'):
            keep.setdefault(key, []).append(ls)
    return keep


# ============================================================== 颗粒堆积（带缓存）
def get_packing(tag, N, Rc, zlo, zhi, seed):
    xyz = os.path.join(HERE, 'pack_irregular_%s.xyz' % tag)
    js = os.path.join(HERE, 'pack_irregular_%s.json' % tag)
    if os.path.exists(xyz) and os.path.exists(js):
        pos = np.loadtxt(xyz)
        rep = json.load(open(js, encoding='utf-8'))
        r = rep['r_achieved_m']
        print('  [cache] %s: N=%d r=%.9f m phi=%.4f z_bar=%.2f'
              % (tag, len(pos), r, rep['phi_domain'], rep['coord_mean']))
        return pos, r, rep
    print('  生成堆积 %s: N=%d' % (tag, N))
    pos, info = generate(N, R_GRAIN, Rc, zhi if False else (zhi - zlo) / 2.0,
                         seed=seed, zlo=zlo, zhi=zhi, stages=150, r0frac=0.38, iters=30)
    r = info[0]
    rep, _ = report(pos, r, Rc, Rc, zlo=zlo, zhi=zhi, npairs_tol=1.02)
    rep['r_target_m'] = R_GRAIN
    rep['r_achieved_m'] = r
    rep['phi_at_target_d'] = float(N * (4/3*math.pi*R_GRAIN**3) / (math.pi*Rc**2*(zhi-zlo)))
    np.savetxt(xyz, pos, fmt='%.9e')
    json.dump(rep, open(js, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    return pos, r, rep


# ============================================================== deck A
def build_A(posA, rA, repA):
    txt = read(V2KN)
    lines = txt.split('\n')
    i = next(k for k, l in enumerate(lines) if l.strip().startswith('*ParticleElement'))
    j = next(k for k in range(i + 1, len(lines)) if lines[k].lstrip().startswith('*'))
    # 更新 *Heading 说明行
    h0 = next(k for k, l in enumerate(lines) if l.strip().startswith('*Heading'))
    h1 = next(k for k in range(h0 + 1, len(lines)) if lines[k].lstrip().startswith('*'))
    head = [
        ' Brazil splitting 3D | platens = FEM (C3D4), disk = DEM particles (*ParticleElement, EXTERNAL packing, v=1.0)',
        ' IRREGULAR MONODISPERSE PACKING -- grains generated OUTSIDE the solver',
        ' Lubachevsky-Stillinger collective rearrangement -> RCP-like random packing (NOT a regular lattice).',
        ' N = %d  d = %.5f mm (single size)  phi = %.4f  z_bar = %.2f  max overlap = %.5f%%'
        % (repA['N'], repA['d_mm'], repA['phi_domain'], repA['coord_mean'], repA['overlap_rel_max_pct']),
        ' envelope: rho+r = %.4f mm (plate face %.4f mm), |z|+r = %.4f mm ; specimen D=63.4 t=31.7 mm'
        % (repA['surface_r_max_mm'], 31.5945, repA['surface_z_max_mm']),
        ' parameters UNCHANGED from brazil_ext_tangent_v2kn.inp (kn=1.99e9, kt=7.95e8, mu=0.5, sig_t=175MPa, dt=3e-8)',
        ' only the *ParticleElement block was replaced; every other line is byte-identical to v2kn',
    ]
    out = lines[:h0 + 1] + head + lines[h1:i] + ['*ParticleElement'] + particle_lines(posA, rA) + lines[j:]
    path = os.path.join(TEAM, 'v2kn_irreg.inp')
    if os.path.exists(path):
        print('  [skip] 已存在，不覆盖: %s' % path)
        return path
    open(path, 'w', encoding='utf-8', newline='\n').write('\n'.join(out))
    return path


# ============================================================== deck B
def build_B(posB, rB, repB, keep):
    secs = sections(read(INP1))
    nd = {}
    for h, ls in secs:
        if h.upper().startswith('*NODE'):
            for ln in ls:
                f = [x.strip() for x in ln.split(',')]
                if len(f) >= 4:
                    try: nd[int(f[0])] = (float(f[1]), float(f[2]), float(f[3]))
                    except ValueError: pass
    plates = []          # [(elset, [(eid, n1,n2,n3,n4)])]
    for h, ls in secs:
        if h.upper().startswith('*ELEMENT') and 'Volume' in h:
            name = re.search(r'ELSET=(\w+)', h).group(1)
            els = []
            for ln in ls:
                f = [x.strip() for x in ln.split(',')]
                if len(f) >= 5 and re.match(r'^-?\d+$', f[0]):
                    els.append(tuple(int(x) for x in f[:5]))
            if not els:
                continue
            # 只保留「加载板」体：单元形心全部落在圆盘(|y|<=25mm)之外；圆盘体改为 DEM，丢弃
            cy = np.array([np.mean([nd[q][1] for q in e[1:] if q in nd]) for e in els])
            if np.abs(cy).min() <= 0.0249:
                print('  [drop] %s: %d 个单元属于圆盘实体域(改为 DEM)，丢弃' % (name, len(els)))
                continue
            tag = 'plate_top' if cy.mean() > 0 else 'plate_bot'
            print('  [keep] %s -> %s: %d 个单元' % (name, tag, len(els)))
            plates.append((name, els, tag))
    used = sorted({q for _, els, _ in plates for e in els for q in e[1:]})
    remap = {q: k + 1 for k, q in enumerate(used)}
    SCALE_X = 26.0 / 15.0          # 1.inp 的板仅 30 mm 宽(D50 盘的 60%)→ 加宽到 ±26 mm 覆盖全盘
    W = ['*Heading',
         ' deck B : Brazil split D=50mm T=25mm | 1.inp platen FEM mesh (x widened %0.3fx) + DEM disk (irregular monodisperse)' % SCALE_X,
         ' DEM/plate parameters copied VERBATIM from brazil_ext_tangent_v2kn.inp (parameter correspondence)',
         ' disk: N=%d grains, d=%.5f mm single size, phi=%.4f, z_bar=%.2f, max overlap=%.5f%%; envelope rho+r=%.4f mm'
         % (repB['N'], repB['d_mm'], repB['phi_domain'], repB['coord_mean'], repB['overlap_rel_max_pct'], repB['surface_r_max_mm']),
         ' NOTE 1.inp original platen width was 30 mm (only 60%% of D=50 mm); widened in x so the load spans the full diameter.',
         '*NODE']
    for q in used:
        x, y, z = nd[q]
        W.append('%d, %s, %s, %s' % (remap[q], fmt(x * SCALE_X, 10), fmt(y, 10), fmt(z, 10)))
    tops, bots = [], []
    for name, els, tag in plates:
        W.append('*ELEMENT, type=C3D4, ELSET=%s' % name)
        for e in els:
            W.append('%d, %d, %d, %d, %d' % (e[0], remap[e[1]], remap[e[2]], remap[e[3]], remap[e[4]]))
        (tops if tag == 'plate_top' else bots).append(els)
    # ELSET / NSET
    for tagname, groups in (('plate_top', tops), ('plate_bot', bots)):
        allids = [e[0] for g in groups for e in g]
        W.append('*ELSET,ELSET=%s' % tagname)
        for k in range(0, len(allids), 10):
            W.append(', '.join(str(x) for x in allids[k:k + 10]) + ',')
        ns = sorted({q for g in groups for e in g for q in e[1:]})
        W.append('*NSET,NSET=%s' % tagname)
        for k in range(0, len(ns), 10):
            W.append(', '.join(str(remap[q]) for q in ns[k:k + 10]) + ',')
    for key in ('mat_bot', 'mat_top', 'mat_particle'):
        hdr = {'mat_bot': '*Material=plate_bot', 'mat_top': '*Material=plate_top',
               'mat_particle': '*MaterialParticle'}[key]
        W.append(hdr)
        W.extend(keep[key])
    W.append('*ParticleElement')
    W.extend(particle_lines(posB, rB))
    # 控制段：严格按 v2kn 的关键字顺序
    order = ['*GravitAcc',
             '*FixBoundary=plate_bot', '*FixBoundary=plate_top',
             '*MonitorNode=plate_top', '*UpdateMonitorDataFrequency', '*IFlagTestBD',
             '*UpdateBasicTestMointorFrequency', '*DampNode', '*Damp',
             '*CalulationType', '*TotalOrIncrementMethod', '*NumTHMpStep',
             '*DetectionContactForce', '*FullContact', '*MaxCellNum',
             '*MaxContactNumberTotal', '*MaxElemNum1Cell',
             '*OutRestoreFileFrequency', '*OutResultFileFrequency', '*OutPostFormat',
             '*OutContinuumStresFileFrequency', '*UpdateConsoleResultFrequency',
             '*TimeStepSize', '*setAccuracy']
    for key in order:
        if key == '*MonitorNode=plate_top':
            W.append(key); W.append('1,-1,-2,-3,-4,-5,-6,-7,')
            continue
        if key == '*IFlagTestBD':
            W.append(key); W.append('1,0,0,0.025,0.025,-1,-2,-3,-4,-5,')
            continue
        for ls in keep[key]:
            W.append(key)
            W.extend(ls)
    W.append('*Begin'); W.append('*step %d' % STEP); W.append('*End')
    path = os.path.join(TEAM, 'd50_irreg.inp')
    if os.path.exists(path):
        print('  [skip] 已存在，不覆盖: %s' % path)
        return path, len(used), sum(len(e) for _, e, _ in plates)
    open(path, 'w', encoding='utf-8', newline='\n').write('\n'.join(W) + '\n')
    return path, len(used), sum(len(e) for _, e, _ in plates)


# ============================================================== main
if __name__ == '__main__':
    t0 = time.time()
    keep = v2kn_parts()

    # ---- A: 原有模型几何 ----
    R_PLATE = 31.5945e-3
    RcA = R_PLATE - R_GRAIN
    zA = 15.529e-3 - R_GRAIN
    VA = math.pi * RcA ** 2 * 2 * zA
    NA = int(round(PHI * VA / (4/3*math.pi*R_GRAIN**3)))
    print('=== A: 原有模型 (D63.4 x t31.7) ===')
    print('  Rc=%.4f mm  z=±%.4f mm  N=%d' % (RcA*1e3, zA*1e3, NA))
    posA, rA, repA = get_packing('A', NA, RcA, -zA, zA, 20261015)
    pA = build_A(posA, rA, repA)
    print('  -> %s' % pA)

    # ---- B: 1.inp 几何 D50 x T25 ----
    R_DISK = 25.0e-3
    RcB = R_DISK - R_GRAIN
    VB = math.pi * RcB ** 2 * (25.0e-3 - 2 * R_GRAIN)
    NB = int(round(PHI * VB / (4/3*math.pi*R_GRAIN**3)))
    print('=== B: 1.inp 几何 (D50 x T25) ===')
    print('  Rc=%.4f mm  z=[%.4f, %.4f] mm  N=%d' % (RcB*1e3, R_GRAIN*1e3, (25e-3-R_GRAIN)*1e3, NB))
    posB, rB, repB = get_packing('B', NB, RcB, R_GRAIN, 25.0e-3 - R_GRAIN, 777001)
    pB, nn, ne = build_B(posB, rB, repB, keep)
    print('  -> %s  (板节点 %d, 板单元 %d)' % (pB, nn, ne))
    print('总用时 %.0fs' % (time.time() - t0))
