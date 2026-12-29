# -*- coding: utf-8 -*-
"""方案 A：界面仍是 ±9.75 mm。内部保持点阵，只把越界球心径向投回半径 24.75 mm 的圆。

不改分区，不改材料，不覆盖 brazil_vstrip.inp。
"""
from __future__ import annotations

import sys
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

import make_brazil_vstrip as base

R = base.R
G = base.G
RAD_LIM = base.RAD_LIM
XIN = base.XIN
X_LOCK = base.X_LOCK
Y_PLATE = base.Y_PLATE
Y_LOCK = base.Y_LOCK
DST = Path(__file__).resolve().parents[1] / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_vstrip_arc.inp"


def box_lattice():
    n = int(np.floor(base.RAD_LIM / G + 1e-9))
    ax = np.array([k * G for k in range(-n, n + 1)])
    xs = ax[np.abs(ax) <= X_LOCK + 1e-12]
    ys = ax[np.abs(ax) <= Y_LOCK + 1e-12]
    zs = np.arange(R, base.T - R + 1e-12, G)
    return np.array([[x, y, z] for x in xs for y in ys for z in zs], dtype=float)


def place(A):
    P = A.copy()
    rho = np.hypot(P[:, 0], P[:, 1])
    arc = rho > RAD_LIM + 1e-12
    scale = RAD_LIM / np.maximum(rho[arc], 1e-15)
    P[arc, 0] *= scale
    P[arc, 1] *= scale
    return P, arc


def project(P, arc, lock_ix, lock_crown, x0, y0):
    free = ~(arc | lock_ix | lock_crown)
    x, y = P[:, 0].copy(), P[:, 1].copy()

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

    rho = np.hypot(x[arc], y[arc])
    rho = np.maximum(rho, 1e-15)
    x[arc] = x[arc] / rho * RAD_LIM
    y[arc] = y[arc] / rho * RAD_LIM
    y_if = np.sqrt(max(RAD_LIM ** 2 - X_LOCK ** 2, 0.0))
    past_x = np.abs(x) > X_LOCK + 1e-12
    x[arc & past_x] = np.sign(x[arc & past_x]) * X_LOCK
    y[arc & past_x] = np.sign(y[arc & past_x]) * y_if
    past_y = np.abs(y) > Y_LOCK + 1e-12
    x_pl = np.sqrt(max(RAD_LIM ** 2 - Y_LOCK ** 2, 0.0))
    y[arc & past_y] = np.sign(y[arc & past_y]) * Y_LOCK
    x[arc & past_y] = np.sign(x[arc & past_y]) * x_pl

    P[:, 0], P[:, 1] = x, y
    np.clip(P[:, 2], R, base.T - R, out=P[:, 2])
    P[lock_ix, 0] = x0[lock_ix]
    P[lock_crown, 1] = y0[lock_crown]
    return P


def write_inp(P):
    lines = base.MESH.read_text(encoding="utf-8").split("\n")
    base.drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    base.drop_block(lines, "*ELSET,ELSET=dem_strip")
    base.drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()
    kw = base.keywords_from_edge()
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
        f"// 方案A 竖直颗粒带 xin=9.75mm 越界球心径向投影 n={len(P)}\n"
        "// 材料同 brazil_i_edge：kn=kt=5e7 v=2.2 sig_t=5e6 zeta=0.8；顶板 -0.05 m/s\n"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    DST.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {DST}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    A = box_lattice()
    P, arc = place(A)
    print(f"box {len(A)}  inside {int((~arc).sum())}  projected {int(arc.sum())}", flush=True)
    lock_ix = (~arc) & (np.abs(np.abs(A[:, 0]) - X_LOCK) < 1e-9)
    lock_crown = (~arc) & (np.abs(np.abs(A[:, 1]) - Y_LOCK) < 1e-9)
    print(f"锁定 界面 {int(lock_ix.sum())} 冠部 {int(lock_crown.sum())}", flush=True)
    x0, y0 = P[:, 0].copy(), P[:, 1].copy()

    def proj(Q):
        return project(Q, arc, lock_ix, lock_crown, x0, y0)

    rng = np.random.default_rng(seed)
    amp = 0.02 * G
    free_x = ~(arc | lock_ix)
    free_y = ~(arc | lock_crown)
    P[free_x, 0] += rng.uniform(-amp, amp, size=int(free_x.sum()))
    P[free_y, 1] += rng.uniform(-amp, amp, size=int(free_y.sum()))
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    proj(P)

    it, ov = base.push_apart(P, proj, 1e-9 * R, 8000)
    print(f"push it={it} ov={ov * 1e6:.4f} um", flush=True)
    print(f"nudge {base.nudge_interface(P, lock_ix)}", flush=True)
    it, ov = base.push_apart(P, proj, 1e-9 * R, 2000, rb=2)
    print(f"push2 it={it} ov={ov * 1e6:.4f} um", flush=True)
    if ov > 1e-8:
        raise SystemExit(f"仍有重叠 {ov * 1e6:.3f} um")

    rho = np.hypot(P[:, 0], P[:, 1])
    gap_plate = Y_PLATE - (np.abs(P[:, 1]) + R)
    gap_fem = XIN - (np.abs(P[:, 0]) + R)
    print(f"n={len(P)}  arc={int(arc.sum())}")
    print(f"  圆弧半径偏差 max {np.max(np.abs(rho[arc] - RAD_LIM)) * 1e6:.3f} um")
    print(f"  进入 FEM {int((gap_fem < -1e-9).sum())}  最大穿透 {-gap_fem.min() * 1e6:.3f} um")
    print(f"  进入压板 {int((gap_plate < -1e-9).sum())}  冠部间隙 min {gap_plate.min() * 1e6:.3f} um")
    crown = gap_plate < 1e-6
    print(f"  贴住压板 {int(crown.sum())}  |x|max {np.abs(P[crown, 0]).max() * 1e3:.2f} mm")
    near = (gap_fem >= -1e-9) & (gap_fem <= base.CAPTURE + 1e-12)
    print(f"  距界面 ≤75 μm {int(near.sum())}  最小间隙 {gap_fem.min() * 1e6:.3f} um")
    write_inp(P)


if __name__ == "__main__":
    main()
