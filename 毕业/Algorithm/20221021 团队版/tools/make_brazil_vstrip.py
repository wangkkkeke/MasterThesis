# -*- coding: utf-8 -*-
"""竖直颗粒带巴西劈裂。不覆盖 brazil_i_edge.inp / brazil_i_yf12.inp / brazil_lat_s11.inp。

颗粒带 |x| <= 9.0 mm（表面贴在界面 x=±9.75 mm），|y| <= 24.0 mm（表面贴在压板 y=±24.75 mm），
球心不出半径 24.75 mm。左右 FEM 用网格里的帽区。材料沿用 brazil_i_edge.inp。
顶板速度 -0.05 m/s，步数 10000000。vtk 每 50000 步一帧，避免一千万步写出上千帧。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
MESH = ROOT / "geo" / "brazil_vstrip_mesh.inp"
KW = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_i_edge.inp"
DST = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_vstrip.inp"

RD = 0.0255
T = 0.026
R = 0.00075
G = 2 * R
RAD_LIM = RD - R
XIN = 0.00975
X_LOCK = XIN - R          # 0.009，球表面贴住界面
Y_PLATE = 0.02475
Y_LOCK = Y_PLATE - R      # 0.024，球表面贴住压板
CAPTURE = 0.1 * R


def in_strip(x, y):
    return (
        (np.hypot(x, y) <= RAD_LIM + 1e-12)
        & (np.abs(x) <= X_LOCK + 1e-12)
        & (np.abs(y) <= Y_LOCK + 1e-12)
    )


def lattice():
    n = int(np.floor(RAD_LIM / G + 1e-9))
    ax = np.array([k * G for k in range(-n, n + 1)])
    zs = np.arange(R, T - R + 1e-12, G)
    A = np.array([[x, y, z] for x in ax for y in ax for z in zs], dtype=float)
    return A[in_strip(A[:, 0], A[:, 1])]


def skin_masks(A):
    ax = np.abs(A[:, 0])
    ay = np.abs(A[:, 1])
    lock_ix = np.abs(ax - X_LOCK) < 1e-9
    lock_crown = np.abs(ay - Y_LOCK) < 1e-9
    lock_arc = np.hypot(A[:, 0], A[:, 1]) >= RAD_LIM - 0.5 * G - 1e-9
    return lock_ix, lock_crown, lock_arc


def project(P, lock_ix, lock_crown, lock_arc, x0, y0):
    x, y = P[:, 0].copy(), P[:, 1].copy()
    free = ~(lock_ix | lock_crown | lock_arc)

    rho = np.hypot(x, y)
    bad = (rho > RAD_LIM) & free
    if bad.any():
        s = RAD_LIM / rho[bad]
        x[bad] *= s
        y[bad] *= s

    over_x = (np.abs(x) > X_LOCK) & free
    x[over_x] = np.sign(x[over_x]) * X_LOCK
    over_y = (np.abs(y) > Y_LOCK) & free
    y[over_y] = np.sign(y[over_y]) * Y_LOCK

    rho = np.hypot(x, y)
    bad = (rho > RAD_LIM) & free
    if bad.any():
        s = RAD_LIM / rho[bad]
        x[bad] *= s
        y[bad] *= s
        over_y = np.abs(y) > Y_LOCK
        y[over_y] = np.sign(y[over_y]) * Y_LOCK

    P[:, 0], P[:, 1] = x, y
    np.clip(P[:, 2], R, T - R, out=P[:, 2])
    P[lock_ix, 0] = x0[lock_ix]
    P[lock_crown, 1] = y0[lock_crown]
    P[lock_arc, 0] = x0[lock_arc]
    P[lock_arc, 1] = y0[lock_arc]
    return P


def push_apart(P, proj, tol, itmax, rb=6):
    search = 2 * R * 1.10
    tree = None
    pr = None
    ovmax = 0.0
    it = 0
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
        ovmax = float(ov.max())
        if ovmax < tol:
            return it, ovmax
        pr2, d, dist, ov = pr[m], d[m], dist[m], ov[m]
        disp = (0.5 * 1.02 * ov / np.maximum(dist, 1e-15))[:, None] * d
        np.add.at(P, pr2[:, 0], -disp)
        np.add.at(P, pr2[:, 1], disp)
        proj(P)
        if it % 400 == 0:
            print(f"    it={it} ov={ovmax*1e6:.3f} um", flush=True)
    pr = cKDTree(P).query_pairs(2 * R, output_type="ndarray")
    if len(pr) == 0:
        return itmax, 0.0
    return itmax, float((2 * R - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)).max())


def nudge_interface(P, lock_ix):
    moved = 0
    for i in np.where(lock_ix)[0]:
        c = P[i, 0]
        s = np.sign(c) if c != 0 else 1.0
        gap = XIN - (abs(c) + R)
        if 1e-12 < gap <= CAPTURE + 1e-12:
            P[i, 0] = s * X_LOCK
            moved += 1
    return moved


def report(P):
    print(f"n={len(P)}")
    print(f"  x [{P[:,0].min()*1e3:.3f}, {P[:,0].max()*1e3:.3f}] mm")
    print(f"  y [{P[:,1].min()*1e3:.3f}, {P[:,1].max()*1e3:.3f}] mm")
    print(f"  z [{P[:,2].min()*1e3:.3f}, {P[:,2].max()*1e3:.3f}] mm")
    print(f"  越过界面 {int((np.abs(P[:,0]) > X_LOCK + 1e-9).sum())}")
    print(f"  进入压板 {int((np.abs(P[:,1]) + R > Y_PLATE + 1e-9).sum())}")
    print(f"  出圆 {int((np.hypot(P[:,0], P[:,1]) > RAD_LIM + 1e-9).sum())}")
    pr = cKDTree(P).query_pairs(2 * R * 1.01, output_type="ndarray")
    if len(pr):
        dist = np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)
        ov = 2 * R - dist
        print(f"  最近对 {len(pr)}  最大重叠 {ov.max()*1e6:.3f} um")
    crown = np.abs(np.abs(P[:, 1]) + R - Y_PLATE) < 1e-6
    if crown.any():
        print(f"  贴住压板 {int(crown.sum())}  |x|max={np.abs(P[crown, 0]).max()*1e3:.2f} mm")
    else:
        print("  没有球贴住压板")


def drop_block(lines, prefix):
    idxs = [k for k, L in enumerate(lines) if L.startswith(prefix)]
    for i in reversed(idxs):
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]


def keywords_from_edge():
    lines = KW.read_text(encoding="utf-8").split("\n")
    i = next(k for k, L in enumerate(lines) if L.startswith("*Material="))
    lines = lines[i:]
    drop_block(lines, "*ParticleElement")
    return lines


def write_inp(P):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()

    kw = keywords_from_edge()
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,0,-9," for p in P]
    kw[j + 2:j + 2] = ["*ParticleElement"] + body

    for k, L in enumerate(kw):
        if L.startswith("*step"):
            kw[k] = "*step 10000000"
        if L.startswith("*OutResultFileFrequency") or L.startswith("*OutContinuumStresFileFrequency"):
            kw[k + 1] = "50000"
        if L.startswith("*FixBoundary=plate_top") and kw[k + 1].startswith("2,"):
            kw[k + 1] = "2,-0.05,-1,-2,-3,-4,-5,"

    head = (
        f"// 巴西劈裂竖直颗粒带 xin=9.75mm 冠部切在压板面 n={len(P)}\n"
        "// 材料同 brazil_i_edge：kn=kt=5e7 v=2.2 sig_t=5e6 zeta=0.8；顶板 -0.05 m/s\n"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    DST.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {DST}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    A = lattice()
    print(f"lattice {len(A)}", flush=True)
    lock_ix, lock_crown, lock_arc = skin_masks(A)
    print(
        f"锁定 界面 {int(lock_ix.sum())} 冠部 {int(lock_crown.sum())} 圆弧 {int(lock_arc.sum())}",
        flush=True,
    )
    x0, y0 = A[:, 0].copy(), A[:, 1].copy()

    def proj(P):
        return project(P, lock_ix, lock_crown, lock_arc, x0, y0)

    rng = np.random.default_rng(seed)
    P = A.copy()
    amp = 0.02 * G
    free_x = ~(lock_ix | lock_arc)
    free_y = ~(lock_crown | lock_arc)
    P[free_x, 0] += rng.uniform(-amp, amp, size=int(free_x.sum()))
    P[free_y, 1] += rng.uniform(-amp, amp, size=int(free_y.sum()))
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    proj(P)

    it, ov = push_apart(P, proj, 1e-9 * R, 6000)
    print(f"push it={it} ov={ov*1e6:.4f} um", flush=True)
    print(f"nudge {nudge_interface(P, lock_ix)}", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, 2000, rb=2)
    print(f"push2 it={it} ov={ov*1e6:.4f} um", flush=True)
    if ov > 1e-6 * R:
        raise SystemExit(f"仍有重叠 {ov*1e6:.3f} um")
    if not in_strip(P[:, 0], P[:, 1]).all():
        raise SystemExit("有球离开颗粒带")
    report(P)
    write_inp(P)


if __name__ == "__main__":
    main()
