# -*- coding: utf-8 -*-
"""
决定性试验：在现有排布上只把「已进入键捕获范围(gap<=0.1r)但还没接触」的近邻拉到接触，
看严格接触配位数能提到多少、是否会把排布拉成团簇+空洞。
"""
import sys, io, math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_brazil_random_sym2 import (R, T, X_SKIN, Y_SKIN, RAD_LIM, TGAP,
                                     region_ok, project_free, project_skin_x,
                                     project_skin_y, push_apart, densify, build_skin)

ROOT = Path(__file__).resolve().parents[1]
src = sys.argv[1] if len(sys.argv) > 1 else "brazil_random_sym_s2_stage1"
NS, NPF = 728, 140

P0 = np.load(ROOT / "geo" / f"{src}.npy")
print(f"载入 {src}.npy  n={len(P0)}", flush=True)


def metrics(P):
    n = len(P)
    pr = cKDTree(P).query_pairs(2 * R * 1.1, output_type="ndarray")
    d = P[pr[:, 1]] - P[pr[:, 0]]
    dist = np.linalg.norm(d, axis=1)
    touch = dist <= 2 * R + 1e-9
    near = dist <= 2 * R + 0.1 * R
    ctc = np.zeros(n, int)
    np.add.at(ctc, pr[touch, 0], 1); np.add.at(ctc, pr[touch, 1], 1)
    cnc = np.zeros(n, int)
    np.add.at(cnc, pr[near, 0], 1); np.add.at(cnc, pr[near, 1], 1)
    return dict(ctc=ctc.mean(), cnc=cnc.mean(), iso=int((cnc == 0).sum()),
                ov=float((2 * R - dist).max()))


def proj(Q):
    project_skin_x(Q[:NS]); project_skin_y(Q[NS:NS + NPF]); project_free(Q[NS + NPF:])


print(f"起始: {metrics(P0)}", flush=True)

P = P0.copy()
gmax = 0.25 * R
for blk in range(6):
    it, emax = densify(P, proj, gmax=gmax, itmax=300, step=0.25)
    push_apart(P, proj, 1e-9 * R, 600, rb=2)
    proj(P)
    m = metrics(P)
    print(f"  blk{blk} (累计{(blk+1)*300}步): 严格接触={m['ctc']:.3f} "
          f"准接触={m['cnc']:.3f} 孤立={m['iso']} 重叠={m['ov']*1e6:.4f}um "
          f"越界={int((~region_ok(P)).sum())}", flush=True)
    if m["ov"] > 1e-9:
        print("    重叠失控，停止", flush=True)
        break

# 密实度是否塌_edges出团簇：看最近邻距离分布
prn = cKDTree(P).query_pairs(2 * R * 1.6, output_type="ndarray")
dist = np.linalg.norm(P[prn[:, 1]] - P[prn[:, 0]], axis=1)
print("近邻距离分位(mm): p5=%.4f p25=%.4f p50=%.4f p75=%.4f"
      % tuple(np.percentile(dist, [5, 25, 50, 75]) * 1e3), flush=True)
np.save(ROOT / "geo" / f"{src}_dens.npy", P)
print(f"saved {src}_dens.npy", flush=True)
