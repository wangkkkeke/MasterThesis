# -*- coding: utf-8 -*-
"""
密度扫描：找到 push_apart 刚好还能把重叠压到 0 的最高固相率 —— 那个极限就是 jammed 堆积，
严格接触配位数(dist<=2r)最大，宏观刚度最好。

判据：
  收敛(残余重叠 < 1e-9 r) 且 无越界  -> 可用；取其中严格接触配位数最高的。
"""
import sys, io, math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_brazil_random_sym2 import (R, T, RD, PW, BAND, X_SKIN, Y_SKIN, RAD_LIM,
                                     PLATE_IN, region_ok, project_free,
                                     project_skin_x, project_skin_y, push_apart,
                                     build_skin)

ROOT = Path(__file__).resolve().parents[1]
GEO = ROOT / "geo"


def metrics(P):
    n = len(P)
    tree = cKDTree(P)
    pr = tree.query_pairs(2 * R * 1.1, output_type="ndarray")
    d = P[pr[:, 1]] - P[pr[:, 0]]
    dist = np.linalg.norm(d, axis=1)
    near = dist <= 2 * R + 0.1 * R
    touch = dist <= 2 * R + 1e-9
    cn = np.zeros(n, int)
    np.add.at(cn, pr[:, 0], 1); np.add.at(cn, pr[:, 1], 1)
    cnc = np.zeros(n, int)
    np.add.at(cnc, pr[near, 0], 1); np.add.at(cnc, pr[near, 1], 1)
    ctc = np.zeros(n, int)
    np.add.at(ctc, pr[touch, 0], 1); np.add.at(ctc, pr[touch, 1], 1)
    return dict(n=n, nbond=int(near.sum()), cn=cn.mean(), cnc=cnc.mean(),
                ctc=ctc.mean(), iso=int((cnc == 0).sum()),
                ov=float((2 * R - dist).max()))


def run_phi(phi, seed=2, itmax=9000):
    rng = np.random.default_rng(seed)
    side, plate = build_skin(rng)
    ns, npf = len(side), len(plate)
    skin = np.vstack([side, plate])

    vp = 4.0 / 3.0 * math.pi * R ** 3
    mc = rng.uniform(-1, 1, size=(400000, 3)) * np.array([X_SKIN, Y_SKIN, T / 2 - R])
    mc[:, 2] += T / 2
    vol = np.mean(region_ok(mc)) * (2 * X_SKIN) * (2 * Y_SKIN) * (T - 2 * R)
    n_int = max(int(round(phi * vol / vp)) - len(skin), 0)

    def sites_for(g):
        gx = np.arange(-X_SKIN, X_SKIN + 1e-12, g)
        gy = np.arange(-Y_SKIN, Y_SKIN + 1e-12, g)
        gz = np.arange(R, T - R + 1e-12, g)
        A = np.array([[a, b, c] for a in gx for b in gy for c in gz])
        A = A[region_ok(A)]
        q = cKDTree(skin).query_ball_point(A, 2 * R * 1.02)
        return A[np.array([len(t) == 0 for t in q])]

    g = 2 * R
    A = sites_for(g)
    for _ in range(4):
        if abs(len(A) - n_int) <= max(8, 0.004 * n_int):
            break
        g *= (len(A) / max(n_int, 1)) ** (1.0 / 3.0)
        A = sites_for(g)
    G = A
    if len(G) > n_int:
        G = G[rng.permutation(len(G))[:n_int]]
    G = G + rng.uniform(-0.10 * g, 0.10 * g, size=G.shape)
    project_free(G)

    P = np.vstack([G, side, plate])

    def proj(Q):
        project_skin_x(Q[:ns]); project_skin_y(Q[ns:ns + npf]); project_free(Q[ns + npf:])

    print(f"phi={phi:.3f} target_int={n_int} g={g*1e3:.4f}mm n={len(P)} 开始松弛...", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, itmax, rb=6, verbose=True)
    # 收尾：再投影一次（历史教训：松弛结束仍可能残留个别越界）
    for i in range(8):
        proj(P)
        it2, ov = push_apart(P, proj, 1e-9 * R, 600, rb=2)
        if region_ok(P).all() and ov <= 1e-9 * R:
            break
    m = metrics(P)
    ok = region_ok(P).all() and ov <= 1e-9 * R
    print(f"phi={phi:.3f} target_int={n_int} g={g*1e3:.4f}mm  n={m['n']}  it={it}  "
          f"ov={ov*1e6:.4f}um  {'OK' if ok else 'FAIL'}")
    print(f"        严格接触配位={m['ctc']:.3f}  准接触(<=2.1r)={m['cnc']:.3f}  "
          f"网络={m['cn']:.3f}  近键对={m['nbond']}  孤立={m['iso']}  "
          f"实际phi={m['n']*vp/vol:.4f}")
    if ok:
        np.save(GEO / f"brazil_pack_phi{int(round(phi*1000))}_s{seed}.npy", P)
        print(f"        saved brazil_pack_phi{int(round(phi*1000))}_s{seed}.npy")
    return ok, m


if __name__ == "__main__":
    for s in sys.argv[1:]:
        run_phi(float(s))
