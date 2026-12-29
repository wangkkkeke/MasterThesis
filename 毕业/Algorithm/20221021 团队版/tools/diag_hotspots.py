# -*- coding: utf-8 -*-
"""定位 run1 早期异常高热颗粒：它们是不是之前未修掉的皮肤-皮肤残余重叠那批。"""
import sys, io, glob, os, re
import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

D = r"D:\WK\毕业\Algorithm\20221021 团队版\2026-10-02-FemDem-三维FEM-DEM\out-brazil_rsym_run1"
INP = r"D:\WK\毕业\Algorithm\20221021 团队版\2026-10-02-FemDem-三维FEM-DEM\brazil_rsym_run1.inp"


def read_particles_vtk(p):
    lines = open(p, encoding="utf-8", errors="replace").read().splitlines()
    i, n, pts = 0, 0, None
    out = {}
    while i < len(lines):
        L = lines[i]
        if L.startswith("POINTS"):
            n = int(L.split()[1])
            j = i + 1
            toks = []
            while len(toks) < n * 3 and j < len(lines) and not lines[j].startswith(("SCALARS", "FIELD", "POINT_DATA", "CELL_DATA")):
                toks += lines[j].split()
                j += 1
            pts = np.array([float(t) for t in toks[:n * 3]]).reshape(n, 3)
            i = j
            continue
        if L.startswith("SCALARS"):
            name = L.split()[1]
            j = i + 2
            vals = []
            while len(vals) < n and j < len(lines) and not lines[j].startswith("FIELD") and not lines[j].startswith("SCALARS") and lines[j].strip():
                vals += lines[j].split()
                j += 1
            out[name] = np.array([float(v) for v in vals[:n]])
            i = j
            continue
        i += 1
    return pts, out


fs = sorted(glob.glob(D + r"\brazil_rsym_run1-dem-particles-*.vtk"),
            key=lambda p: int(re.search(r"-(\d+)\.vtk$", p).group(1)))
f0, f1 = fs[0], fs[-1]
p0, s0 = read_particles_vtk(f0)
p1, s1 = read_particles_vtk(f1)
spd = s1["speed"]
print("帧 %s -> %s, n=%d" % (os.path.basename(f0), os.path.basename(f1), len(p0)))

d = np.linalg.norm(p1 - p0, axis=1)

print("\n=== 速度 TOP 15 ===")
print(" idx    x0(mm)     y0(mm)     z0(mm)    |d|(mm)    speed(m/s)")
for k in np.argsort(-spd)[:15]:
    print("%5d %9.3f %10.3f %10.3f %10.5f %12.4g"
          % (k, p0[k, 0] * 1e3, p0[k, 1] * 1e3, p0[k, 2] * 1e3, d[k] * 1e3, spd[k]))

print("\n=== 位移 TOP 15 ===")
print(" idx    x0(mm)     y0(mm)     z0(mm)    |d|(mm)    speed(m/s)")
for k in np.argsort(-d)[:15]:
    print("%5d %9.3f %10.3f %10.3f %10.5f %12.4g"
          % (k, p0[k, 0] * 1e3, p0[k, 1] * 1e3, p0[k, 2] * 1e3, d[k] * 1e3, spd[k]))

# 候选：皮肤球起始 index（生成器里 pts 在前，skin 在后；历史记录提示 skin 起于 5816）
# 用 [x] 或 |y| 是否贴界面/顶面来判定
R = 0.75e-3
X_SKIN = 9.76e-3 - R          # 9.01 mm
Y_SKIN = (25.5e-3 - R) - R    # 24.0 mm
is_skin_x = np.abs(np.abs(p0[:, 0]) - X_SKIN) < 1e-6
is_skin_y = np.abs(np.abs(p0[:, 1]) - Y_SKIN) < 1e-6
print("\n=== 皮肤层判定 ===")
print("  侧向皮肤(|x|=9.01mm): %d 颗 ; 首 idx=%s"
      % (is_skin_x.sum(), np.flatnonzero(is_skin_x)[:3].tolist()))
print("  压板皮肤(|y|=24.0mm): %d 颗 ; 首 idx=%s"
      % (is_skin_y.sum(), np.flatnonzero(is_skin_y)[:3].tolist()))
skin = is_skin_x | is_skin_y
print("  合计皮肤 %d 颗, 其余自由球 %d 颗" % (skin.sum(), (~skin).sum()))
print("\n  速度: 皮肤 max=%.4g mean=%.4g | 自由球 max=%.4g mean=%.4g"
      % (spd[skin].max(), spd[skin].mean(), spd[~skin].max(), spd[~skin].mean()))
print("  位移: 皮肤 max=%.4g mm mean=%.4g mm | 自由球 max=%.4g mm mean=%.4g mm"
      % (d[skin].max() * 1e3, d[skin].mean() * 1e3, d[~skin].max() * 1e3, d[~skin].mean() * 1e3))

# 皮肤-皮肤残余重叠复查
from scipy.spatial import cKDTree
tree = cKDTree(p0)
pairs = tree.query_pairs(2 * R)
ov = []
for a, b in pairs:
    dist = np.linalg.norm(p0[a] - p0[b])
    if dist < 2 * R - 1e-12:
        ov.append((2 * R - dist, a, b))
ov.sort(reverse=True)
print("\n=== 初始残存重叠 TOP 10 (由 %s 反读) ===" % os.path.basename(f0))
if ov:
    for o, a, b in ov[:10]:
        print("  %.6f mm  idx %d <-> %d  (skin %s <-> %s)"
              % (o * 1e3, a, b, skin[a], skin[b]))
else:
    print("  无")
print("  总计重叠对 = %d" % len(ov))
