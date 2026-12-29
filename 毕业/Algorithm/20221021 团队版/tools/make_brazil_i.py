# -*- coding: utf-8 -*-
"""工字型巴西劈裂：显式颗粒。不覆盖 brazil_lat_s11.inp，也不覆盖正在算的 brazil_i_yf12.inp。

左右 FEM 从腹板界面一直铺到圆盘外缘：
    |x| >= 9.75 mm，|y| <= 12.75 mm，并且在圆内
肩部向外直到圆弧。上下翼缘仍是颗粒。
压板：半宽 12 mm，内表面 y = ±24.75 mm
点阵：间距 1.50 mm，原点有球。丢掉落在 FEM 里的球心，丢掉半径 > 24.75 mm 的球心。
贴着腹板竖边和肩部的那一层锁定；内部抖动 ±30 μm。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "geo" / "brazil_i_edge_mesh.inp"
DST = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_i_edge.inp"

RD = 0.0255
T = 0.026
R = 0.00075
G = 2 * R
RAD_LIM = RD - R          # 0.02475，球表面落在圆盘边界上
XIN = 0.00975             # 腹板一侧的 FEM 面；向外直到圆盘边界
YF = 0.01275              # 肩部（12 mm 收进一个半径）
CAPTURE = 0.1 * R         # 75 μm
Y_PLATE = 0.02475


def in_fem(x, y):
    return (np.abs(x) >= XIN - 1e-12) & (np.abs(y) <= YF + 1e-12)


def in_disc(x, y):
    return np.hypot(x, y) <= RAD_LIM + 1e-12


def lattice():
    n = int(np.floor(RAD_LIM / G + 1e-9))
    ax = np.array([k * G for k in range(-n, n + 1)])
    zs = np.arange(R, T - R + 1e-12, G)
    A = np.array([[x, y, z] for x in ax for y in ax for z in zs], dtype=float)
    keep = in_disc(A[:, 0], A[:, 1]) & ~in_fem(A[:, 0], A[:, 1])
    return A[keep]


def skin_masks(A):
    ax = np.abs(A[:, 0])
    ay = np.abs(A[:, 1])
    # 球心恰在界面外侧一个半径处，表面贴住 FEM
    lock_ix = np.abs(ax - (XIN - R)) < 1e-9
    lock_sh = (np.abs(ay - (YF + R)) < 1e-9) & (ax >= XIN - 1e-9)
    # 靠圆弧：再往外一格就出圆。整颗锁定，避免抖进压板或抖出圆。
    lock_arc = np.hypot(A[:, 0], A[:, 1]) >= RAD_LIM - 0.5 * G - 1e-9
    return lock_ix, lock_sh, lock_arc


def project(P, lock_ix, lock_sh, lock_arc, x0, y0):
    """越界的拉回来。锁定的球心按原坐标还原。"""
    x, y = P[:, 0].copy(), P[:, 1].copy()
    free = ~(lock_ix | lock_sh | lock_arc)

    rho = np.hypot(x, y)
    bad = (rho > RAD_LIM) & free
    if bad.any():
        s = RAD_LIM / rho[bad]
        x[bad] *= s
        y[bad] *= s

    inside = in_fem(x, y) & free
    if inside.any():
        # 推到最近的一条边外侧
        xi, yi = x[inside], y[inside]
        # 外侧已经是圆盘边界上的 FEM，只能退回腹板或退到肩部以上
        d_in = np.abs(xi) - XIN
        d_sh = YF - np.abs(yi)
        m = d_in <= d_sh
        xi[m] = np.sign(xi[m]) * (XIN - R)
        yi[~m] = np.sign(yi[~m]) * (YF + R)
        x[inside], y[inside] = xi, yi

    P[:, 0], P[:, 1] = x, y
    np.clip(P[:, 2], R, T - R, out=P[:, 2])
    P[lock_ix, 0] = x0[lock_ix]
    P[lock_sh, 1] = y0[lock_sh]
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


def nudge_into_capture(P, lock_ix, lock_sh):
    """界面间隙大于 75 μm 时，把贴边那颗移到间隙为 0。只动锁定层，且不超过 75 μm，
    避免把和内侧邻居的键拉开。圆弧是自由边，不往外推（冠部已经贴着压板）。"""
    moved = 0
    for mask, face, sign_out, axis in (
        (lock_ix, XIN, -1.0, 0),   # 腹板边：球在面的内侧，往外是朝向 x=0
        (lock_sh, YF, +1.0, 1),
    ):
        idx = np.where(mask)[0]
        for i in idx:
            c = P[i, axis]
            s = np.sign(c) if c != 0 else 1.0
            # 球表面到界面的间隙。sign_out>0 表示球心在面的外侧（|coord| 更大）
            if axis == 0 and face == XIN:
                gap = face - (abs(c) + R)          # 球在面内侧
            else:
                gap = abs(c) - R - face            # 球在面外侧
            if gap > CAPTURE:
                shift = min(gap, CAPTURE)
                P[i, axis] = c + s * sign_out * shift * (1 if face != XIN else -1)
                # 上式对 XIN 容易写反，下面直接放到目标球心
            if face == XIN:
                target = s * (XIN - R)
            else:
                target = s * (YF + R)
            err = abs(P[i, axis] - target)
            if err > 1e-12:
                # 只收 75 μm 以内，更大的空隙说明这一列本来就没贴上，留给检查打印
                if err <= CAPTURE + 1e-12:
                    P[i, axis] = target
                    moved += 1
    return moved


def report(P):
    print(f"n={len(P)}")
    print(f"  x=0 列 {int(np.sum(np.abs(P[:,0])<1e-8))}  y=0 行 {int(np.sum(np.abs(P[:,1])<1e-8))}")
    print(f"  x [{P[:,0].min()*1e3:.3f}, {P[:,0].max()*1e3:.3f}] mm")
    print(f"  y [{P[:,1].min()*1e3:.3f}, {P[:,1].max()*1e3:.3f}] mm")
    print(f"  落在 FEM 内 {int(in_fem(P[:,0], P[:,1]).sum())}  出圆 {int((~in_disc(P[:,0], P[:,1])).sum())}")
    pr = cKDTree(P).query_pairs(2 * R * 1.01, output_type="ndarray")
    if len(pr):
        dist = np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)
        ov = 2 * R - dist
        print(f"  最近对 {len(pr)}  最大重叠 {ov.max()*1e6:.3f} um")
    # 冠部：能碰到 y=24.75 压板的球
    crown = np.abs(np.abs(P[:, 1]) + R - Y_PLATE) < 1e-6
    print(f"  贴住压板的球 {int(crown.sum())}  |x|max={np.abs(P[crown,0]).max()*1e3:.2f} mm" if crown.any() else "  没有球贴住压板")


def write_inp(P):
    lines = SRC.read_text(encoding="utf-8").split("\n")

    i = next(k for k, L in enumerate(lines) if L.startswith("*ELEMENT") and "dem_strip" in L)
    j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
    del lines[i:j]
    for name in ("*ELSET,ELSET=dem_strip", "*NSET,NSET=dem_strip", "*Material=dem_strip"):
        i = next(k for k, L in enumerate(lines) if L.startswith(name))
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]

    i = next(k for k, L in enumerate(lines) if L.startswith("*MaterialSph"))
    lines[i] = "*MaterialParticle"
    v = lines[i + 1].rstrip(",").split(",")
    v[10] = "0.8"          # zeta
    v[13] = "5e6"          # tau_s，与 sig_t 相同
    lines[i + 1] = ",".join(v) + ","

    i = next(k for k, L in enumerate(lines) if L.startswith("*excavate"))
    del lines[i]

    j = next(k for k, L in enumerate(lines) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,0,-9," for p in P]
    lines[j + 2:j + 2] = ["*ParticleElement"] + body

    k = next(k for k, L in enumerate(lines) if L.startswith("*step"))
    lines[k] = "*step 900000"
    k = next(k for k, L in enumerate(lines) if L.startswith("*OutRestoreFileFrequency"))
    lines[k + 1] = "50000"
    for k, L in enumerate(lines):
        if L.startswith("*FixBoundary=plate_top") and k + 1 < len(lines) and lines[k + 1].startswith("2,"):
            lines[k + 1] = "2,-1.0,-1,-2,-3,-4,-5,"

    head = (
        f"// 巴西劈裂工字型 FEM 铺到外缘 yF=12.75mm xin=9.75mm 压板半宽12mm n={len(P)}\n"
        "// 点阵间距 1.50mm，原点有球；球心不进左右 FEM，也不出半径 24.75mm\n"
    )
    lines[0] = head + lines[0]
    DST.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(f"written {DST.name}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    A = lattice()
    print(f"lattice {len(A)}", flush=True)
    lock_ix, lock_sh, lock_arc = skin_masks(A)
    print(f"锁定 内边 {int(lock_ix.sum())} 肩 {int(lock_sh.sum())} "
          f"圆弧 {int(lock_arc.sum())}", flush=True)
    x0, y0 = A[:, 0].copy(), A[:, 1].copy()

    def proj(P):
        return project(P, lock_ix, lock_sh, lock_arc, x0, y0)

    rng = np.random.default_rng(seed)
    P = A.copy()
    amp = 0.02 * G
    free_x = ~(lock_ix | lock_arc)
    free_y = ~(lock_sh | lock_arc)
    P[free_x, 0] += rng.uniform(-amp, amp, size=int(free_x.sum()))
    P[free_y, 1] += rng.uniform(-amp, amp, size=int(free_y.sum()))
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    proj(P)

    it, ov = push_apart(P, proj, 1e-9 * R, 6000)
    print(f"push it={it} ov={ov*1e6:.4f} um", flush=True)
    n_nudge = nudge_into_capture(P, lock_ix, lock_sh)
    print(f"nudge {n_nudge}", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, 2000, rb=2)
    print(f"push2 it={it} ov={ov*1e6:.4f} um", flush=True)
    if ov > 1e-6 * R:
        raise SystemExit(f"仍有重叠 {ov*1e6:.3f} um")
    if in_fem(P[:, 0], P[:, 1]).any() or (~in_disc(P[:, 0], P[:, 1])).any():
        raise SystemExit("有球落入 FEM 或越出圆")
    report(P)
    write_inp(P)


if __name__ == "__main__":
    main()
