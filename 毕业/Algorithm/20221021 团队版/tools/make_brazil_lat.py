# -*- coding: utf-8 -*-
"""
巴西劈裂「预分区共生」—— 准规则点阵（quasi-lattice）显式颗粒模型。

为什么不继续用「随机排布」：
    求解器的键捕获间隙实测 = 0.1 r = 75 um。随机排布里相邻对的间隙远大于这个尺度，
    结果 57% 的键无接触支撑，只能走 k_bond(1.41e5) 而不是 kn(5e7) —— 宏观刚度掉到
    旧规则点阵基准的 1/13，压到 20 mm 位移也不会劈裂。
    v1 其实也是点阵起步，但它把抖动开到了 ±0.10g(=±0.2r)，远超捕获间隙，等价于自己
    把接触全抖没了。

本模型的做法：
    1. 自己生成**简单立方点阵，间距恰为 2r**（所有相邻球精确相切 -> 走 kn -> 硬）。
       之所以能这么做，是因为用的是 `*ParticleElement` 显式颗粒：最外一列由我们摆到
       ±(BAND-r)，求解器自带的「整球入域」布点够不到界面的问题不再存在。
    2. 点阵**锚在边界上**：x 列从 ±X_SKIN 向内每 2r 一列，y 行从 ±Y_SKIN 向内每 2r 一行，
       z 从 r 起步。这样不需要单独的「皮肤层」，相邻关系在全场是连续的。
    3. 只加**远小于捕获间隙**的抖动去打破周期性（默认 ±0.02*2r = 30 um < 75 um），
       相邻对即使在最坏情况下也仍在捕获范围内。
    4. 边界球锁定：|x|=X_SKIN 的球 x 不动、|y|=Y_SKIN 的球 y 不动 —— 保证与 FEM 界面、
       压板内表面的相切关系不被松弛破坏（这是侧向 FEM 面粘结能建立的前提）。

用法: python tools/make_brazil_lat.py [seed] [nstep] [jitter_frac]
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_symbiotic.inp"

RD = 0.0255
T = 0.026
BAND = 0.00976      # FEM/DEM 界面 x（与源网格一致，实测节点在 ±0.00976）
R = 0.00075
RAD_LIM = RD - R
X_SKIN = BAND - R           # 外表面正好落在 FEM 界面
Y_SKIN = (RD - R) - R       # 外表面正好落在压板内表面 24.75mm
G = 2 * R                   # 点阵间距 = 直径 -> 相邻精确相切


def region_ok(p):
    return (np.hypot(p[:, 0], p[:, 1]) <= RAD_LIM + 1e-12) & \
           (np.abs(p[:, 0]) <= X_SKIN + 1e-12) & \
           (np.abs(p[:, 1]) <= Y_SKIN + 1e-12) & \
           (p[:, 2] >= R - 1e-12) & (p[:, 2] <= T - R + 1e-12)


def _axis_from_skin(skin):
    """从一侧边界向内每 2r 一格。走到中心不足半格时只放一颗在 0，不再整列丢掉。"""
    vals = []
    k = 0
    while True:
        v = skin - k * G
        if v > 0.5 * G:
            vals.append(v)
            k += 1
            continue
        vals.append(0.0)
        break
    return sorted({round(v, 12) for v in vals + [-v for v in vals]})


def anchored_grid():
    """从边界向内锚定的点阵：保证最外层恰好相切，且层间距恒为 2r。"""
    xs = _axis_from_skin(X_SKIN)
    ys = _axis_from_skin(Y_SKIN)
    zs = list(np.arange(R, T - R + 1e-12, G))
    A = np.array([[x, y, z] for x in xs for y in ys for z in zs])
    return A[region_ok(A)]


def make_proj(lockx, locky, xval, yval):
    def proj(P):
        X = P[:, 0].copy()
        Y = P[:, 1].copy()
        rho = np.hypot(X, Y)
        bad = rho > RAD_LIM
        if bad.any():
            both = bad & ~lockx & ~locky
            if both.any():
                s = RAD_LIM / rho[both]
                X[both] *= s
                Y[both] *= s
            lx = bad & lockx & ~locky
            if lx.any():
                lim = np.sqrt(np.maximum(RAD_LIM ** 2 - X[lx] ** 2, 0.0))
                Y[lx] = np.sign(Y[lx]) * np.minimum(np.abs(Y[lx]), lim)
            ly = bad & ~lockx & locky
            if ly.any():
                lim = np.sqrt(np.maximum(RAD_LIM ** 2 - Y[ly] ** 2, 0.0))
                X[ly] = np.sign(X[ly]) * np.minimum(np.abs(X[ly]), lim)
        f = ~lockx
        X[f] = np.clip(X[f], -X_SKIN, X_SKIN)
        f = ~locky
        Y[f] = np.clip(Y[f], -Y_SKIN, Y_SKIN)
        P[:, 0], P[:, 1] = X, Y
        np.clip(P[:, 2], R, T - R, out=P[:, 2])
        P[lockx, 0] = xval[lockx]     # 锁定方向原样还原，保证相切
        P[locky, 1] = yval[locky]
        return P
    return proj


def push_apart(P, proj, tol, itmax, rb=6, verbose=False):
    search = 2 * R * 1.10
    tree = None
    pr = None
    for it in range(itmax):
        if tree is None or it % rb == 0:
            tree = cKDTree(P)
            pr = tree.query_pairs(search, output_type="ndarray")
        if len(pr) == 0:
            return it, 0.0
        d = P[pr[:, 1]] - P[pr[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        ov = 2 * R - dist
        m = ov > 0
        if not m.any():
            return it, 0.0
        if ov.max() < tol:
            return it, ov.max()
        pr2, d, dist, ov = pr[m], d[m], dist[m], ov[m]
        disp = (0.5 * 1.02 * ov / dist)[:, None] * d
        np.add.at(P, pr2[:, 0], -disp)
        np.add.at(P, pr2[:, 1], disp)
        proj(P)
        if verbose and it % 400 == 0:
            print(f"    it={it} ov={ov.max()*1e6:.4f} um", flush=True)
    pr = cKDTree(P).query_pairs(2 * R, output_type="ndarray")
    if len(pr) == 0:
        return itmax, 0.0
    return itmax, float((2 * R - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)).max())


def metrics(P, tag=""):
    n = len(P)
    pr = cKDTree(P).query_pairs(2 * R * 1.1, output_type="ndarray")
    d = P[pr[:, 1]] - P[pr[:, 0]]
    dist = np.linalg.norm(d, axis=1)
    gap = dist - 2 * R
    cn = np.zeros(n, int); np.add.at(cn, pr[:, 0], 1); np.add.at(cn, pr[:, 1], 1)
    out = []
    for thr, nm in [(1e-9, "<=1nm"), (1e-6, "<=1um"), (0.1 * R, "<=0.1r(建键)")]:
        m = gap <= thr
        c = np.zeros(n, int); np.add.at(c, pr[m, 0], 1); np.add.at(c, pr[m, 1], 1)
        out.append((nm, int(m.sum()), c.mean(), int((c == 0).sum())))
    print(f"  [{tag}] n={n} 网络配位数={cn.mean():.2f}")
    for nm, cnt, mean, iso in out:
        print(f"       gap {nm}: {cnt} 对, 配位数={mean:.3f}, 孤立={iso}")
    print(f"       最大重叠={(2*R-dist).max()*1e6:.4f} um, 最大间隙(gap<=1.1r 内)={gap[gap<=0.1*R].max()*1e6:.3f} um")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    nstep = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    jit = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02

    A = anchored_grid()
    print(f"anchored lattice: {len(A)} 颗 (x列=%d y行=%d z层=%d)"
          % (len(np.unique(np.round(A[:, 0], 9))), len(np.unique(np.round(A[:, 1], 9))),
             len(np.unique(np.round(A[:, 2], 9)))), flush=True)

    lockx = np.abs(np.abs(A[:, 0]) - X_SKIN) < 1e-12
    locky = np.abs(np.abs(A[:, 1]) - Y_SKIN) < 1e-12
    print(f"锁定: x 列 {int(lockx.sum())} 颗, y 行 {int(locky.sum())} 颗", flush=True)
    xval, yval = A[:, 0].copy(), A[:, 1].copy()
    proj = make_proj(lockx, locky, xval, yval)

    rng = np.random.default_rng(seed)
    P = A.copy()
    amp = jit * G
    print(f"jitter = ±{amp*1e6:.1f} um  (建键捕获间隙 = {0.1*R*1e6:.1f} um)", flush=True)
    P[:, 0][~lockx] += rng.uniform(-amp, amp, size=int((~lockx).sum()))
    P[:, 1][~locky] += rng.uniform(-amp, amp, size=int((~locky).sum()))
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    proj(P)

    it, ov = push_apart(P, proj, 1e-9 * R, 6000, rb=6, verbose=True)
    print(f"  push it={it} ov={ov*1e6:.4f} um", flush=True)
    for _ in range(6):
        proj(P)
        it2, ov = push_apart(P, proj, 1e-9 * R, 800, rb=2)
        if region_ok(P).all() and ov <= 1e-9 * R:
            break
    print(f"  收尾 it={it2} ov={ov*1e6:.4f} um, 越界={int((~region_ok(P)).sum())}", flush=True)
    if ov > 1e-9 * R:
        raise SystemExit(f"仍有重叠 {ov*1e6:.4f} um")
    if not region_ok(P).all():
        raise SystemExit("有球越界")

    metrics(P, "最终")
    vp = 4.0 / 3.0 * math.pi * R ** 3
    mc = rng.uniform(-1, 1, size=(400000, 3)) * np.array([X_SKIN, Y_SKIN, T / 2 - R])
    mc[:, 2] += T / 2
    vol = np.mean(region_ok(mc)) * (2 * X_SKIN) * (2 * Y_SKIN) * (T - 2 * R)
    print(f"  phi = {len(P)*vp/vol:.4f}", flush=True)

    np.save(ROOT / "geo" / f"brazil_lat_s{seed}.npy", P)
    write_inp(P, seed, nstep, jit)


def write_inp(pts, seed, nstep, jit):
    lines = SRC.read_text(encoding="utf-8").split("\n")

    i = next(k for k, L in enumerate(lines)
             if L.startswith("*ELEMENT") and "dem_strip" in L)
    j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
    del lines[i:j]
    for name in ("*ELSET,ELSET=dem_strip", "*NSET,NSET=dem_strip", "*Material=dem_strip"):
        i = next(k for k, L in enumerate(lines) if L.startswith(name))
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]

    i = next(k for k, L in enumerate(lines) if L.startswith("*MaterialSph"))
    lines[i] = "*MaterialParticle"
    v = lines[i + 1].rstrip(",").split(",")
    if len(v) >= 11:
        print(f"  zeta: {v[10]} -> 0.8 (与对照基准 Case C 一致)", flush=True)
        v[10] = "0.8"
        lines[i + 1] = ",".join(v) + ","

    i = next(k for k, L in enumerate(lines) if L.startswith("*excavate"))
    del lines[i]
    j = next(k for k, L in enumerate(lines) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,0,-9," for p in pts]
    lines[j + 2:j + 2] = ["*ParticleElement"] + body

    k = next(k for k, L in enumerate(lines) if L.startswith("*step"))
    lines[k] = f"*step {nstep}"

    head = (f"// 巴西劈裂预分区共生 · 准规则点阵 seed={seed} r={R*1e3:.2f}mm n={len(pts)} "
            f"jitter=±{jit:g}*2r\n"
            f"// 点阵间距恰为 2r(相邻精确相切->走 kn 而非软键)；最外列锚在 |x|={X_SKIN*1e3:.2f}mm、"
            f"最外行锚在 |y|={Y_SKIN*1e3:.2f}mm 并锁定\n")
    lines[0] = head + lines[0]

    dst = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / f"brazil_lat_s{seed}.inp"
    dst.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(f"written {dst.name}: particles {len(pts)} step {nstep}", flush=True)


if __name__ == "__main__":
    main()
