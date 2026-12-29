# -*- coding: utf-8 -*-
"""
gen_irregular_packing.py
========================
为 MultiFracS 巴西劈裂算例生成「不规则排列 + 单一粒径」的三维球堆积，
直接输出 *ParticleElement 可用的颗粒表。

算法：Lubachevsky–Stillinger 型集体重排（collective rearrangement）
  1. 在圆柱域内随机撒点（位置完全随机 → 非晶/无序）
  2. 令半径从 r0 逐步增大到目标半径 r，每步做若干次重叠松弛
     （重叠对沿连线对推半量，再把球心投影回圆柱域内）
  3. 终态：所有接触都满足 d ≈ 2r（无残余重叠），得到 RCP 附近的
     无序单粒径堆积

关键点：固相分数由 N 与域体积**显式给定**（φ = N·V_sph/V_dom），
剩余的 2r 关系由半径增长自动满足 → 无需软件内置的半径扩大法。

无 scipy 依赖（自写 cell-list 邻域搜索）。
"""
import os, json, math, time
import numpy as np

# ----------------------------------------------------------------------------- 邻域
def cell_pairs(pos, rcut):
    """返回所有中心距 < rcut 的无序对 (i<j)。cell-list，O(N)。"""
    N = len(pos)
    cidx = np.floor(pos / rcut).astype(np.int64)
    cidx -= cidx.min(axis=0)
    NX, NY, NZ = (cidx.max(axis=0) + 1).tolist()
    key = (cidx[:, 0] * NY + cidx[:, 1]) * NZ + cidx[:, 2]
    order = np.argsort(key, kind='stable')
    ks = key[order]
    II, JJ = [], []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                nk = ((cidx[:, 0] + dx) * NY + (cidx[:, 1] + dy)) * NZ + (cidx[:, 2] + dz)
                nks = nk[order]
                lo = np.searchsorted(ks, nks, 'left')
                hi = np.searchsorted(ks, nks, 'right')
                cnt = hi - lo
                tot = int(cnt.sum())
                if tot == 0:
                    continue
                src = np.repeat(np.arange(N), cnt)
                starts = np.repeat(lo, cnt)
                offs = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
                dst = starts + offs
                I = order[src]; J = order[dst]
                m = I < J
                II.append(I[m]); JJ.append(J[m])
    if not II:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    return np.concatenate(II), np.concatenate(JJ)


def _project(pos, Rc, Zc, zlo=None, zhi=None):
    """把球心投影回圆柱域：半径 <= Rc, z ∈ [zlo,zhi]"""
    rho = np.hypot(pos[:, 0], pos[:, 1])
    over = rho > Rc
    if over.any():
        s = np.where(over, Rc / np.maximum(rho, 1e-30), 1.0)
        pos[:, 0] *= s; pos[:, 1] *= s
    if zlo is None: zlo = -Zc
    if zhi is None: zhi = Zc
    np.clip(pos[:, 2], zlo, zhi, out=pos[:, 2])


def _project_strip(pos, x_lock, y_lock, rad_lim, zlo, zhi):
    """球心投影回竖直条带：|x|<=x_lock, |y|<=y_lock, hypot<=rad_lim, z∈[zlo,zhi]。

    对 brazil_vstrip.geo 的 dem_strip（圆盘 ∩ |x|<=xin ∩ |y|<=ypl）在凸集意义下，
    球心落在 Disk(Rd-r)∩|x|<=xin-r∩|y|<=ypl-r 即保证球面不穿出。
    肩部 |x|>xc 时由圆约束形成顶底圆弧；中段 |x|<=xc 贴压板平直。
    """
    np.clip(pos[:, 0], -x_lock, x_lock, out=pos[:, 0])
    np.clip(pos[:, 1], -y_lock, y_lock, out=pos[:, 1])
    rho = np.hypot(pos[:, 0], pos[:, 1])
    over = rho > rad_lim
    if over.any():
        s = rad_lim / np.maximum(rho[over], 1e-30)
        pos[over, 0] *= s
        pos[over, 1] *= s
        np.clip(pos[:, 0], -x_lock, x_lock, out=pos[:, 0])
        np.clip(pos[:, 1], -y_lock, y_lock, out=pos[:, 1])
    # 再收一次圆，避免先 clip 矩形后再出圆
    rho = np.hypot(pos[:, 0], pos[:, 1])
    over = rho > rad_lim
    if over.any():
        s = rad_lim / np.maximum(rho[over], 1e-30)
        pos[over, 0] *= s
        pos[over, 1] *= s
    np.clip(pos[:, 2], zlo, zhi, out=pos[:, 2])


def seed_arc_rim(n_rim, r, x_lock, y_lock, rad_lim, zlo, zhi, rng):
    """在顶底圆弧肩（圆约束段）上预布一圈球心，强化 arc 轮廓。"""
    # 圆与压板线交点的 |x|：xc = sqrt(rad_lim^2 - y_lock^2)
    disc = rad_lim * rad_lim - y_lock * y_lock
    if disc <= 0 or n_rim <= 0:
        return np.zeros((0, 3), dtype=float)
    xc = float(np.sqrt(disc))
    # 肩部角度：从 (xc, y_lock) 到 (x_lock, sqrt(rad_lim^2-x_lock^2))
    y_at_xlock = float(np.sqrt(max(rad_lim * rad_lim - x_lock * x_lock, 0.0)))
    th1 = math.atan2(y_lock, xc)
    th2 = math.atan2(y_at_xlock, x_lock)
    if th2 < th1:
        th1, th2 = th2, th1
    # 四个象限肩
    pts = []
    per = max(1, n_rim // 4)
    zs = np.linspace(zlo, zhi, max(2, int(round((zhi - zlo) / (2.0 * r)))), endpoint=True)
    for sgn_x, sgn_y in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        ths = np.linspace(th1, th2, per)
        for th in ths:
            for z in zs:
                pts.append([sgn_x * rad_lim * math.cos(th), sgn_y * rad_lim * math.sin(th), float(z)])
    P = np.asarray(pts, dtype=float)
    # 去重过密：按格子
    if len(P) == 0:
        return P
    keys = np.round(P / (1.7 * r)).astype(np.int64)
    _, idx = np.unique(keys, axis=0, return_index=True)
    return P[np.sort(idx)]


def seed_disk_strip_rim(n_rim, r, x_lock, rad_lim, zlo, zhi):
    """圆盘∩条带：顶/底整段试样圆弧上预布球心（中高、侧低到界面）。"""
    if n_rim <= 0 or x_lock >= rad_lim:
        return np.zeros((0, 3), dtype=float)
    phi_max = math.asin(max(min(x_lock / rad_lim, 1.0), 0.0))
    n_phi = max(8, n_rim // 2)
    zs = np.linspace(zlo, zhi, max(2, int(round((zhi - zlo) / (2.0 * r)))), endpoint=True)
    phis = np.linspace(-phi_max, phi_max, n_phi)
    pts = []
    for sgn_y in (1.0, -1.0):
        for phi in phis:
            # 顶弧：x=R sinφ, y=R cosφ；底弧 y 取负
            x = rad_lim * math.sin(phi)
            y = sgn_y * rad_lim * math.cos(phi)
            for z in zs:
                pts.append([x, y, float(z)])
    P = np.asarray(pts, dtype=float)
    keys = np.round(P / (1.7 * r)).astype(np.int64)
    _, idx = np.unique(keys, axis=0, return_index=True)
    return P[np.sort(idx)]


def _relax_core(pos, r, iters, rcut, project_fn, omega=0.8, pair_every=3):
    """重叠松弛核心。返回最终最大相对重叠。"""
    N = len(pos)
    i = j = None
    maxov = 0.0
    for it in range(iters):
        if it % pair_every == 0 or i is None:
            i, j = cell_pairs(pos, rcut)
        if len(i) == 0:
            maxov = 0.0
            break
        d = pos[i] - pos[j]
        L = np.linalg.norm(d, axis=1)
        ok = L > 1e-12
        ov = np.where(ok, 2.0 * r - L, 0.0)
        m = ov > 1e-6 * r
        maxov = float(ov.max() / (2.0 * r)) if len(ov) else 0.0
        if not m.any():
            break
        ii, jj = i[m], j[m]
        Ll = L[m]
        corr = d[m] * (omega * ov[m] / (2.0 * Ll))[:, None]
        acc = np.zeros((N, 3))
        for k in range(3):
            acc[:, k] = (np.bincount(ii, weights=corr[:, k], minlength=N)
                         - np.bincount(jj, weights=corr[:, k], minlength=N))
        pos += acc
        project_fn(pos)
    return maxov


def relax(pos, r, Rc, Zc, iters, rcut, omega=0.8, zlo=None, zhi=None, pair_every=3, tol=1e-4):
    """圆柱域重叠松弛（兼容旧接口）。"""
    if zlo is None:
        zlo = -Zc
    if zhi is None:
        zhi = Zc

    def project_fn(p):
        _project(p, Rc, Zc, zlo, zhi)

    return _relax_core(pos, r, iters, rcut, project_fn, omega=omega, pair_every=pair_every)


def relax_strip(pos, r, x_lock, y_lock, rad_lim, zlo, zhi, iters, rcut,
                omega=0.8, pair_every=3, tol=1e-4):
    """条带域重叠松弛。"""

    def project_fn(p):
        _project_strip(p, x_lock, y_lock, rad_lim, zlo, zhi)

    return _relax_core(pos, r, iters, rcut, project_fn, omega=omega, pair_every=pair_every)


def measure_overlap(pos, r, rcut):
    """返回当前构型的最大/平均相对重叠（相对 2r）。"""
    i, j = cell_pairs(pos, rcut)
    if len(i) == 0:
        return 0.0, 0.0, 0
    d = np.linalg.norm(pos[i] - pos[j], axis=1)
    ov = 2.0 * r - d
    ov = ov[ov > 0]
    if len(ov) == 0:
        return 0.0, 0.0, 0
    return float(ov.max() / (2 * r)), float(ov.mean() / (2 * r)), int(len(ov))


def generate(N, r, Rc, Zc, seed=20261015, zlo=None, zhi=None,
             stages=150, r0frac=0.38, iters=30, verbose=True):
    """LS 集体重排。返回 (pos, (r_ach, maxov, meanov, npairs))"""
    rng = np.random.default_rng(seed)
    if zlo is None: zlo = -Zc
    if zhi is None: zhi = Zc
    # 1) 随机撒点（面积均匀：rho = Rc*sqrt(u)）
    rho = Rc * np.sqrt(rng.random(N))
    th = 2 * np.pi * rng.random(N)
    pos = np.column_stack([rho * np.cos(th), rho * np.sin(th),
                           zlo + (zhi - zlo) * rng.random(N)])
    rcut = 2.05 * r
    t0 = time.time()
    # 2) 半径增长 + 松弛（末段放慢、加密）
    for s in range(stages):
        frac = r0frac + (1.0 - r0frac) * (s / (stages - 1.0)) ** 1.6   # 末段更慢
        rc = r * frac
        it = iters if frac < 0.85 else int(iters * (1 + 4 * (frac - 0.85) / 0.15))
        mx = relax(pos, rc, Rc, Zc, it, max(rcut, 2.05 * rc), omega=0.85,
                   zlo=zlo, zhi=zhi, tol=1e-4)
        if verbose and (s % 25 == 0 or s == stages - 1):
            print('   stage %3d/%d  r=%.4f·r  maxRelOverlap=%.4f%%  (%.0fs)'
                  % (s + 1, stages, frac, 100 * mx, time.time() - t0))
    # 3) 长时间松弛：把所有接触压到「恰好接触 d = 2r」，消除残余重叠
    mx = 1.0
    for k, om in enumerate(np.linspace(0.90, 0.50, 7)):
        relax(pos, r, Rc, Zc, 600, rcut, omega=float(om), zlo=zlo, zhi=zhi,
              pair_every=2, tol=1e-7)
        mx, mo, np_ = measure_overlap(pos, r, rcut)
        if verbose:
            print('   polish %d/7  omega=%.2f  maxov=%.5f%%  mean=%.5f%%  重叠对=%d'
                  % (k + 1, om, 100 * mx, 100 * mo, np_))
        if mx < 1e-6:
            break
    # 4) 粒径取 r_deck = r·(1-eps)：保证全局零重叠，只留 ≤eps 的均匀小间隙
    #    （与原有模型 0.38% 均匀间隙的初始状态同构）
    r_deck = r * (1.0 - mx)
    if verbose:
        print('   → 收敛: maxRelOverlap=%.5f%%  →  r_deck/r = %.6f  (phi_deck = %.4f)  用时 %.0fs'
              % (100 * mx, r_deck / r, r_deck ** 3 / r ** 3, time.time() - t0))
    return pos, (r_deck, mx, mo, np_)


def _sample_strip(N, rng, x_lock, y_lock, rad_lim, zlo, zhi):
    """条带∩圆内均匀撒点。"""
    pos = np.empty((N, 3), dtype=float)
    filled = 0
    while filled < N:
        need = N - filled
        m = max(need * 3, 64)
        x = rng.uniform(-x_lock, x_lock, size=m)
        y = rng.uniform(-y_lock, y_lock, size=m)
        z = rng.uniform(zlo, zhi, size=m)
        ok = (x * x + y * y) <= rad_lim * rad_lim
        take = np.column_stack([x[ok], y[ok], z[ok]])
        n_take = min(len(take), need)
        if n_take == 0:
            continue
        pos[filled:filled + n_take] = take[:n_take]
        filled += n_take
    return pos


def generate_strip(N, r, x_lock, y_lock, rad_lim, zlo, zhi,
                   seed=20261015, stages=150, r0frac=0.38, iters=30, verbose=True,
                   arc_rim=False, n_rim=None, disk_strip_rim=False):
    """条带域 LS 集体重排。返回 (pos, (r_ach, maxov, meanov, npairs))。

    arc_rim=True：顶底圆弧肩预布（贴板平直+肩弧，vstrip.geo）。
    disk_strip_rim=True：顶底整段试样圆弧预布（圆盘∩|x|<=xin，中高侧低）。
    """
    rng = np.random.default_rng(seed)
    if disk_strip_rim:
        if n_rim is None:
            n_rim = max(128, N // 10)
        rim = seed_disk_strip_rim(n_rim, r, x_lock, rad_lim, zlo, zhi)
        _project_strip(rim, x_lock, y_lock, rad_lim, zlo, zhi)
        n_rest = max(0, N - len(rim))
        rest = _sample_strip(n_rest, rng, x_lock, y_lock, rad_lim, zlo, zhi) if n_rest else np.zeros((0, 3))
        pos = np.vstack([rim, rest]) if len(rim) else rest
        if verbose:
            print('   disk_strip_rim seeds %d + random %d = %d' % (len(rim), len(rest), len(pos)))
    elif arc_rim:
        if n_rim is None:
            n_rim = max(64, N // 12)
        rim = seed_arc_rim(n_rim, r, x_lock, y_lock, rad_lim, zlo, zhi, rng)
        _project_strip(rim, x_lock, y_lock, rad_lim, zlo, zhi)
        n_rest = max(0, N - len(rim))
        rest = _sample_strip(n_rest, rng, x_lock, y_lock, rad_lim, zlo, zhi) if n_rest else np.zeros((0, 3))
        pos = np.vstack([rim, rest]) if len(rim) else rest
        if verbose:
            print('   arc_rim seeds %d + random %d = %d' % (len(rim), len(rest), len(pos)))
    else:
        pos = _sample_strip(N, rng, x_lock, y_lock, rad_lim, zlo, zhi)
    # 固定为 N（rim 去重后可能略少/略多）
    if len(pos) > N:
        pos = pos[:N]
    elif len(pos) < N:
        extra = _sample_strip(N - len(pos), rng, x_lock, y_lock, rad_lim, zlo, zhi)
        pos = np.vstack([pos, extra])
    rcut = 2.05 * r
    t0 = time.time()
    for s in range(stages):
        frac = r0frac + (1.0 - r0frac) * (s / (stages - 1.0)) ** 1.6
        rc = r * frac
        it = iters if frac < 0.85 else int(iters * (1 + 4 * (frac - 0.85) / 0.15))
        mx = relax_strip(pos, rc, x_lock, y_lock, rad_lim, zlo, zhi, it,
                         max(rcut, 2.05 * rc), omega=0.85)
        if verbose and (s % 25 == 0 or s == stages - 1):
            print('   stage %3d/%d  r=%.4f·r  maxRelOverlap=%.4f%%  (%.0fs)'
                  % (s + 1, stages, frac, 100 * mx, time.time() - t0))
    mx = 1.0
    mo = 0.0
    np_ = 0
    for k, om in enumerate(np.linspace(0.90, 0.50, 7)):
        relax_strip(pos, r, x_lock, y_lock, rad_lim, zlo, zhi, 600, rcut,
                    omega=float(om), pair_every=2)
        mx, mo, np_ = measure_overlap(pos, r, rcut)
        if verbose:
            print('   polish %d/7  omega=%.2f  maxov=%.5f%%  mean=%.5f%%  重叠对=%d'
                  % (k + 1, om, 100 * mx, 100 * mo, np_))
        if mx < 1e-6:
            break
    r_deck = r * (1.0 - mx)
    _project_strip(pos, x_lock, y_lock, rad_lim, zlo, zhi)
    if verbose:
        print('   → 收敛: maxRelOverlap=%.5f%%  →  r_deck/r = %.6f  用时 %.0fs'
              % (100 * mx, r_deck / r, time.time() - t0))
    return pos, (r_deck, mx, mo, np_)


def strip_domain_volume(x_lock, y_lock, zlo, zhi):
    """窄条带在圆内时可用矩形球心域体积。"""
    return (2.0 * x_lock) * (2.0 * y_lock) * (zhi - zlo)


def report_strip(pos, r, x_lock, y_lock, rad_lim, zlo, zhi, npairs_tol=1.005):
    """条带堆积质量报告（phi 按球心域体积）。"""
    N = len(pos)
    Vs = 4.0 / 3.0 * math.pi * r ** 3
    Vdom = strip_domain_volume(x_lock, y_lock, zlo, zhi)
    i, j = cell_pairs(pos, 2.4 * r)
    d = np.linalg.norm(pos[i] - pos[j], axis=1) if len(i) else np.zeros(0)
    close = d < 2.0 * r * npairs_tol if len(d) else np.zeros(0, dtype=bool)
    coord = np.bincount(np.concatenate([i[close], j[close]]), minlength=N) if len(i) else np.zeros(N)
    ov = np.clip(2.0 * r - d, 0, None) if len(d) else np.zeros(0)
    ov = ov[ov > 0]
    nn = np.full(N, np.inf)
    if len(i):
        np.minimum.at(nn, i, d)
        np.minimum.at(nn, j, d)
    nn = nn[np.isfinite(nn)]
    return dict(
        N=N, r_m=float(r), d_mm=float(2 * r * 1e3),
        x_lock_mm=float(x_lock * 1e3), y_lock_mm=float(y_lock * 1e3),
        rad_lim_mm=float(rad_lim * 1e3),
        z_lo_mm=float(zlo * 1e3), z_hi_mm=float(zhi * 1e3),
        phi_domain=float(N * Vs / Vdom),
        Vdom_m3=float(Vdom),
        n_contact_pairs=int(close.sum()) if len(close) else 0,
        coord_mean=float(coord.mean()),
        coord_rattler_frac=float((coord == 0).mean()),
        overlap_rel_max_pct=float(100 * ov.max() / (2 * r)) if len(ov) else 0.0,
        nn_over_d_mean=float((nn / (2 * r)).mean()) if len(nn) else None,
        nn_over_d_min=float((nn / (2 * r)).min()) if len(nn) else None,
        x_surface_max_mm=float((np.abs(pos[:, 0]) + r).max() * 1e3),
        y_surface_max_mm=float((np.abs(pos[:, 1]) + r).max() * 1e3),
    )


# ----------------------------------------------------------------------------- 质量评估
def report(pos, r, Rc, Zc, zlo=None, zhi=None, npairs_tol=1.005):
    if zlo is None: zlo = -Zc
    if zhi is None: zhi = Zc
    N = len(pos)
    x, y, z = pos[:, 0], pos[:, 1], pos[:, 2]
    rho = np.hypot(x, y)
    Vs = 4.0 / 3.0 * math.pi * r ** 3
    Vdom = math.pi * Rc ** 2 * (zhi - zlo)
    i, j = cell_pairs(pos, 2.4 * r)
    d = np.linalg.norm(pos[i] - pos[j], axis=1)
    close = d < 2.0 * r * npairs_tol
    dclose = d[close]
    coord = np.bincount(np.concatenate([i[close], j[close]]), minlength=N)
    ok = d > 1e-12
    ov = np.clip(2.0 * r - d[ok], 0, None)
    # 最近邻
    nn = np.full(N, np.inf)
    if len(i):
        np.minimum.at(nn, i, d); np.minimum.at(nn, j, d)
    nn = nn[np.isfinite(nn)]
    rep = dict(
        N=N, r_m=float(r), d_mm=float(2 * r * 1e3),
        Rc_mm=float(Rc * 1e3), z_lo_mm=float(zlo * 1e3), z_hi_mm=float(zhi * 1e3),
        phi_domain=float(N * Vs / Vdom),
        Vdom_m3=float(Vdom), Vsolid_m3=float(N * Vs),
        n_contact_pairs=int(close.sum()),
        coord_mean=float(coord.mean()), coord_median=float(np.median(coord)),
        coord_rattler_frac=float((coord == 0).mean()),
        coord_hist={int(k): int(v) for k, v in zip(*np.unique(coord, return_counts=True))},
        overlap_rel_max_pct=float(100 * ov.max() / (2 * r)) if len(ov) else 0.0,
        overlap_rel_mean_pct=float(100 * ov.mean() / (2 * r)) if len(ov) else 0.0,
        nn_over_d_mean=float((nn / (2 * r)).mean()) if len(nn) else None,
        nn_over_d_std=float((nn / (2 * r)).std()) if len(nn) else None,
        nn_over_d_min=float((nn / (2 * r)).min()) if len(nn) else None,
        nn_over_d_max=float((nn / (2 * r)).max()) if len(nn) else None,
        nn_over_d_pct={str(p): float(np.percentile(nn / (2 * r), p))
                       for p in (0, 1, 5, 25, 50, 75, 95, 99, 100)} if len(nn) else None,
        contact_tol_used=npairs_tol,
        rho_center_max_mm=float(rho.max() * 1e3),
        surface_r_max_mm=float((rho + r).max() * 1e3),
        z_center_max_mm=float(np.abs(z).max() * 1e3),
        surface_z_max_mm=float((np.abs(z) + r).max() * 1e3),
        y_surface_max_mm=float((y + r).max() * 1e3),
        y_surface_min_mm=float((y - r).min() * 1e3),
    )
    return rep, (i, j, d)


def fmt(v, sig=10):
    s = '%.*g' % (sig, v)
    return '0' if s in ('-0', '0') else s


def particle_lines(pos, r, matid=0, ifix=0):
    """返回 *ParticleElement 的数据行（不含关键字行）。"""
    o = np.argsort(pos[:, 0] * 1e6 + pos[:, 1] * 1e3 + pos[:, 2], kind='stable')
    P = pos[o]
    return ['%s,%s,%s,%s,%d,%d,%d,%d,%d,-9'
            % (fmt(p[0]), fmt(p[1]), fmt(p[2]), fmt(r), matid, 0, 0, 0, ifix) for p in P]


def write_particle_element(path, pos, r, matid=0, ifix=0, header=None):
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        if header:
            for h in header:
                f.write('// %s\n' % h)
        f.write('*ParticleElement\n')
        for ln in particle_lines(pos, r, matid, ifix):
            f.write(ln + '\n')
    return len(pos)
