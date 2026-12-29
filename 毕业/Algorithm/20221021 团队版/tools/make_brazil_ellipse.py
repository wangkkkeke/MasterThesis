# -*- coding: utf-8 -*-
"""椭圆颗粒区，尖端与试样圆在极点相切。不覆盖 brazil_stadium.inp。

腰宽 6.75 mm，比长圆宽两格。长轴端点仍在 y=±25.5 mm。
尖端曲率半径 a^2/b = 1.79 mm，大于颗粒半径，极点附近可以放球。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_brazil_vstrip import drop_block, push_apart

ROOT = Path(__file__).resolve().parents[1]
MESH = ROOT / "geo" / "brazil_ellipse_mesh.inp"
KW = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_vstrip_arc_8480.inp"
DST = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_ellipse.inp"
PNG = ROOT / "geo" / "brazil_ellipse_section.png"

R = 0.00075
G = 2 * R
T = 0.026
A = 0.00675
B = 0.0255
RD = B
X_LOCK = A - R
CAPTURE = 0.1 * R


def ellipse_value(x, y):
    return (x / A) ** 2 + (y / B) ** 2


def clearance_many(cx, cy):
    """球心到椭圆边界的最小距离减去半径。正值表示球面还在椭圆内。"""
    cx = np.atleast_1d(np.asarray(cx, dtype=float))
    cy = np.atleast_1d(np.asarray(cy, dtype=float))
    th = np.linspace(0.0, 2.0 * np.pi, 180, endpoint=False)
    c = np.cos(th)[None, :]
    s = np.sin(th)[None, :]
    aa = c * c / A**2 + s * s / B**2
    bb = 2.0 * (cx[:, None] * c / A**2 + cy[:, None] * s / B**2)
    cc = (ellipse_value(cx, cy) - 1.0)[:, None]
    disc = np.maximum(bb * bb - 4.0 * aa * cc, 0.0)
    root = np.sqrt(disc)
    t1 = (-bb - root) / (2.0 * aa)
    t2 = (-bb + root) / (2.0 * aa)
    t = np.minimum(np.where(t1 > 1e-12, t1, np.inf), np.where(t2 > 1e-12, t2, np.inf))
    dist = np.min(t, axis=1)
    f = ellipse_value(cx, cy)
    dist = np.where(f >= 1.0 - 1e-14, 0.0, dist)
    dist = np.where(f > 1.0 + 1e-12, -1.0, dist)
    return dist - R


def lattice():
    n = int(np.floor((B - R) / G + 1e-9))
    ax = np.array([k * G for k in range(-n, n + 1)])
    xs, ys = np.meshgrid(ax, ax, indexing="ij")
    xs = xs.ravel()
    ys = ys.ravel()
    keep = clearance_many(xs, ys) >= -1e-9
    xs, ys = xs[keep], ys[keep]
    zs = np.arange(R, T - R + 1e-12, G)
    pts = np.array(
        [[x, y, z] for x, y in zip(xs, ys) for z in zs],
        dtype=float,
    )
    if len(pts) == 0:
        raise SystemExit("椭圆内没有放进任何球")
    return pts


def lock_masks(pts):
    gap = clearance_many(pts[:, 0], pts[:, 1])
    return gap <= 1e-6, gap


def project(P, lock, x0, y0):
    free = np.where(~lock)[0]
    for _ in range(40):
        if len(free) == 0:
            break
        bad = clearance_many(P[free, 0], P[free, 1]) < -1e-9
        if not bad.any():
            break
        P[free[bad], 0] *= 0.98
        P[free[bad], 1] *= 0.98
    np.clip(P[:, 2], R, T - R, out=P[:, 2])
    P[lock, 0] = x0[lock]
    P[lock, 1] = y0[lock]
    return P


def keywords_from_arc():
    lines = KW.read_text(encoding="utf-8").split("\n")
    i = next(k for k, L in enumerate(lines) if L.startswith("*Material="))
    lines = lines[i:]
    drop_block(lines, "*ParticleElement")
    return lines


def write_inp(P, gap_tip):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    if not any(L.startswith("*ELEMENT, type=C3D4, ELSET=dem_strip") for L in lines):
        raise SystemExit("mesh 里没有 dem_strip")
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()
    kw = keywords_from_arc()
    joined = "\n".join(kw)
    if "*CalulationType\n11" not in joined or "\n2,-0.05," not in joined or "*step 6000000" not in joined:
        raise SystemExit("arc 的计算类型、速度或步数不符合")
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},0.00075,0,0,0,0,0,-9," for p in P]
    kw[j + 2:j + 2] = ["*ParticleElement"] + body
    head = (
        f"// 巴西劈裂椭圆预分区 n={len(P)} 尖端曲率半径 {A*A/B*1e3:.3f} mm\n"
        "// 椭圆半宽 6.75 mm，尖端与试样圆相切于 y=±25.5 mm\n"
        f"// 颗粒球面最上到距极点 {gap_tip*1e3:.3f} mm。压板 y=±25.5 mm 先碰到极点上的 FEM\n"
        "// 材料、v=2.2、顶板 -0.05 m/s、CalulationType 11 同 brazil_vstrip_arc_8480\n"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    DST.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {DST}")


def check_mesh():
    text = MESH.read_text(encoding="utf-8").splitlines()
    i = next(k for k, L in enumerate(text) if L.startswith("*NODE")) + 1
    xy = {}
    while i < len(text) and not text[i].startswith("*"):
        if text[i].strip():
            a = text[i].split(",")
            xy[int(a[0])] = (float(a[1]), float(a[2]))
        i += 1

    def nset(name):
        k = next(i for i, L in enumerate(text) if L.startswith(f"*NSET,NSET={name}")) + 1
        ids = []
        while k < len(text) and not text[k].startswith("*"):
            if text[k].strip():
                ids.extend(int(p) for p in text[k].split(",") if p.strip())
            k += 1
        return ids

    for name in ("fem_left", "fem_right"):
        pts = [xy[i] for i in nset(name)]
        inside = [p for p in pts if ellipse_value(p[0], p[1]) < 1.0 - 1e-5 and abs(p[1]) < B - 1e-5]
        poles = [p for p in pts if abs(p[0]) < 1e-8 and abs(abs(p[1]) - B) < 1e-8]
        print(f"  {name} n={len(pts)} 穿入椭圆 {len(inside)} 极点 {len(poles)}")
        if inside or len(poles) < 2:
            raise SystemExit(f"{name} 几何不合格")
    top = nset("plate_top")
    shared = set(nset("fem_left")) & set(top)
    ymin = min(xy[i][1] for i in top)
    print(f"  plate_top ymin {ymin*1e3:.3f} mm  与 FEM 共用节点 {len(shared)}")
    if abs(ymin - RD) > 1e-8 or shared:
        raise SystemExit("压板位置或节点共用不合格")


def save_section(P):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(6.2, 6.4))
    ang = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.plot(RD * np.cos(ang) * 1e3, RD * np.sin(ang) * 1e3, color="#1f4e79", lw=1.2)
    ax.plot(A * np.cos(ang) * 1e3, B * np.sin(ang) * 1e3, color="#c45911", lw=1.2)
    ax.plot([-12, 12, 12, -12, -12], [25.5, 25.5, 35.5, 35.5, 25.5], color="#548235", lw=1.0)
    ax.plot([-12, 12, 12, -12, -12], [-25.5, -25.5, -35.5, -35.5, -25.5], color="#548235", lw=1.0)
    ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, s=4, c="#833c0c", linewidths=0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("椭圆尖端与试样圆相切")
    fig.tight_layout()
    fig.savefig(PNG, dpi=140)
    print(f"written {PNG}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    if not MESH.is_file():
        raise SystemExit(f"缺少网格 {MESH}")
    check_mesh()
    A0 = lattice()
    print(f"lattice {len(A0)}", flush=True)
    lock, gap0 = lock_masks(A0)
    print(f"锁定贴边 {int(lock.sum())}  最小间隙 {gap0.min()*1e6:.3f} um", flush=True)
    x0, y0 = A0[:, 0].copy(), A0[:, 1].copy()

    def proj(P):
        return project(P, lock, x0, y0)

    rng = np.random.default_rng(seed)
    P = A0.copy()
    amp = 0.02 * G
    P[~lock, 0] += rng.uniform(-amp, amp, size=int((~lock).sum()))
    P[~lock, 1] += rng.uniform(-amp, amp, size=int((~lock).sum()))
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    proj(P)
    it, ov = push_apart(P, proj, 1e-9 * R, 6000)
    print(f"push it={it} ov={ov*1e6:.4f} um", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, 2000, rb=2)
    print(f"push2 it={it} ov={ov*1e6:.4f} um", flush=True)
    if ov > 1e-8:
        raise SystemExit(f"仍有重叠 {ov*1e6:.3f} um")
    gaps = clearance_many(P[:, 0], P[:, 1])
    if (gaps < -1e-8).any():
        raise SystemExit("有球穿出椭圆")
    surf = np.abs(P[:, 1]) + R
    tip_gap = B - surf.max()
    near = int((gaps <= CAPTURE + 1e-12).sum())
    print(f"n={len(P)}  y[{P[:,1].min()*1e3:.3f},{P[:,1].max()*1e3:.3f}] mm")
    print(f"  球面距极点 {tip_gap*1e3:.3f} mm  75um 内贴界面 {near}")
    write_inp(P, tip_gap)
    save_section(P)


if __name__ == "__main__":
    main()
