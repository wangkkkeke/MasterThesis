# -*- coding: utf-8 -*-
"""
读 brazil_rsym_run1 的 dem-particles vtk，看加载早期颗粒位移场形态：
是"压板附近局部压实"还是"整体刚体压密"，以及位移沿 x/y 的分布。
"""
import sys, io, glob, os, re
import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

D = r"D:\WK\毕业\Algorithm\20221021 团队版\2026-10-02-FemDem-三维FEM-DEM\out-brazil_rsym_run1"


def read_particles_vtk(p):
    pts, rad, spd = [], [], []
    with open(p, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    i = 0
    n = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("POINTS"):
            n = int(L.split()[1])
            j = i + 1
            toks = []
            while len(toks) < n * 3 and j < len(lines) and not lines[j].startswith(("SCALARS", "FIELD", "POINT_DATA", "CELL_DATA")):
                toks += lines[j].split()
                j += 1
            pts = np.array([float(t) for t in toks[:n * 3]])
            if len(pts) != n * 3:
                raise SystemExit("POINTS 解析不足: 期望 %d 个分量, 实得 %d" % (n * 3, len(pts)))
            pts = pts.reshape(n, 3)
            i = j
            continue
        if L.startswith("SCALARS"):
            name = L.split()[1]
            j = i + 2
            vals = []
            while len(vals) < n and j < len(lines) and not lines[j].startswith("FIELD") \
                    and not lines[j].startswith("SCALARS") and lines[j].strip():
                vals += lines[j].split()
                j += 1
            vals = np.array([float(v) for v in vals[:n]])
            if name == "radius":
                rad = vals
            elif name == "speed":
                spd = vals
            i = j
            continue
        i += 1
    pts = np.array(pts).reshape(-1, 3)
    return pts, np.array(rad), np.array(spd)


fs = sorted(glob.glob(D + r"\brazil_rsym_run1-dem-particles-*.vtk"),
            key=lambda p: int(re.search(r"-(\d+)\.vtk$", p).group(1)))
print("粒子帧:", [os.path.basename(f) for f in fs][-6:])
if len(fs) < 2:
    raise SystemExit("还没有第二帧")

f0, f1 = fs[0], fs[-1]
p0, r0, s0 = read_particles_vtk(f0)
p1, r1, s1 = read_particles_vtk(f1)
print("n=%d  帧0=%s  帧1=%s" % (len(p0), os.path.basename(f0), os.path.basename(f1)))

d = p1 - p0
dmag = np.linalg.norm(d, axis=1)
print("\n=== 位移统计 (m) ===")
for q in [0, 25, 50, 75, 90, 99, 100]:
    print("  p%-3d : %.4e" % (q, np.percentile(dmag, q)))
print("  mean : %.4e   max : %.4e" % (dmag.mean(), dmag.max()))

# 压板名义位移
Uy_nom = None
bd = open(D + r"\z-BD-brazil_rsym_run1.csv", encoding="utf-8").read().strip().splitlines()
print("  (BD 末行):", bd[-1])

print("\n=== 沿 y 的位移剖面 (圆盘从上到下, y in [-25.5, 25.5] mm) ===")
print("  y区间(mm)        n     |dy|均值(m)   |dy|/|dy_top|")
yb = np.linspace(-25.5, 25.5, 13) * 1e-3
for k in range(len(yb) - 1):
    m = (p0[:, 1] >= yb[k]) & (p0[:, 1] < yb[k + 1])
    if m.sum():
        print("  [%6.1f,%6.1f] %5d   %.4e" %
              (yb[k] * 1e3, yb[k + 1] * 1e3, m.sum(), np.abs(d[m, 1]).mean()))

print("\n=== 沿 x 的位移剖面 (x in [-9.76, 9.76] mm 为 DEM 条带) ===")
xb = np.linspace(p0[:, 0].min(), p0[:, 0].max(), 9)
for k in range(len(xb) - 1):
    m = (p0[:, 0] >= xb[k]) & (p0[:, 0] < xb[k + 1])
    if m.sum():
        print("  [%6.2f,%6.2f] n=%5d  mean|dx|=%.3e  mean|dy|=%.3e"
              % (xb[k] * 1e3, xb[k + 1] * 1e3, m.sum(),
                 np.abs(d[m, 0]).mean(), np.abs(d[m, 1]).mean()))

print("\n=== 速度场 (第 %s 帧) ===" % os.path.basename(f1)[-12:])
print("  speed: mean=%.4g  p50=%.4g  p99=%.4g  max=%.4g  (加载速度 1.0 m/s)"
      % (s1.mean(), np.percentile(s1, 50), np.percentile(s1, 99), s1.max()))
