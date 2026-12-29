# -*- coding: utf-8 -*-
"""
诊断排布的接触网络结构。核心问题：随机排布里有多少「近邻对」是真正相切(dist<=2r)，
又有多少只是「隔着间隙建了软键」。

判据：
  真实接触  dist <= 2r          -> 有效刚度 ~ kn (硬)
  悬空软键  dist >  2r          -> 有效刚度 ~ k_bond = 1.41e5 (只有 kn 的 0.3%)
"""
import sys, io
import numpy as np
from scipy.spatial import cKDTree

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

ROOT = r"D:\WK\毕业\Algorithm\20221021 团队版"
R = 0.00075
NBONDS_OBS = 15969      # 求解器实测建立的 p-p 键数
NC_OBS = 1953           # 求解器实测建立的 FEM 面粘结总数（含压板 345）


def report(tag, P):
    n = len(P)
    tree = cKDTree(P)
    pr = tree.query_pairs(2 * R * 1.6, output_type="ndarray")
    d = P[pr[:, 1]] - P[pr[:, 0]]
    dist = np.linalg.norm(d, axis=1)
    gap = dist - 2 * R
    order = np.argsort(dist)
    dist_s = dist[order]

    print(f"\n=== {tag} : n={n} ===")
    print("  近邻对总数(dist<3.2r) = %d" % len(pr))
    print("  真实接触(dist<=2r)    = %d" % int((gap <= 1e-12).sum()))
    print("  有间隙  (dist> 2r)    = %d" % int((gap > 1e-12).sum()))

    # 配位数
    cn = np.zeros(n, int)
    np.add.at(cn, pr[:, 0], 1)
    np.add.at(cn, pr[:, 1], 1)
    print("  配位数(dist<3.2r): mean=%.2f  min=%d  max=%d" % (cn.mean(), cn.min(), cn.max()))
    cnc = np.zeros(n, int)
    m = gap <= 1e-12
    np.add.at(cnc, pr[m, 0], 1)
    np.add.at(cnc, pr[m, 1], 1)
    print("  真实接触配位数     : mean=%.2f  min=%d  max=%d" % (cnc.mean(), cnc.min(), cnc.max()))
    print("  孤立颗(真实接触=0)  = %d" % int((cnc == 0).sum()))

    # 求解器键数对应的捕获距离
    if len(dist_s) >= NBONDS_OBS:
        dc = dist_s[NBONDS_OBS - 1]
        print("  实测 %d 根 p-p 键 => 捕获间隙 = %.5f mm  (= %.3f r)"
              % (NBONDS_OBS, (dc - 2 * R) * 1e3, (dc - 2 * R) / R))
    for g in [0.0, 0.02, 0.05, 0.10, 0.20, 0.30]:
        cnt = int((dist <= 2 * R + g * R).sum())
        print("     gap <= %.2f r : %6d 对" % (g, cnt))

    print("  间隙分布: p10=%.4f p50=%.4f p90=%.4f mm"
          % tuple(np.percentile(gap[gap > 1e-12], [10, 50, 90]) * 1e3) if (gap > 1e-12).any() else "")
    return pr, dist


P = np.load(ROOT + r"\geo\brazil_random_sym_s1.npy")
report("s1 随机排布", P)

# 对照：理想规则点阵（全部相切）
try:
    g = 2 * R
    xs = np.arange(-9.01e-3, 9.01e-3 + 1e-12, g)
    ys = np.arange(-24.0e-3, 24.0e-3 + 1e-12, g)
    zs = np.arange(R, 0.026 - R + 1e-12, g)
    G = np.array([[a, b, c] for a in xs for b in ys for c in zs])
    keep = (np.hypot(G[:, 0], G[:, 1]) <= 0.0255 - R + 1e-15) & \
           (np.abs(G[:, 0]) <= 9.01e-3 + 1e-15) & (np.abs(G[:, 1]) <= 24.0e-3 + 1e-15)
    report("理想规则点阵(dx=2r)", G[keep])
except Exception as e:
    print("lattice fail:", e)
