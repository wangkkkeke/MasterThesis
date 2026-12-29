# -*- coding: utf-8 -*-
"""
撤板验收 v2（修正 VTK 标量解析：每个标量场应有 n_vals 个值，不是分量数）
  n_vals: particles VTK = POINTS 数; bonds VTK = POINTS/2（每键 2 点）
"""
import sys, io
import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

D = r"D:\WK\毕业\Algorithm\20221021 团队版\2026-10-02-FemDem-三维FEM-DEM"
NP = D + r"\out-brazil_lat_s11_noplate"
OR = D + r"\out-brazil_lat_s11"


def read_vtk(path, vals_per_scalar=None):
    """vals_per_scalar=None -> 按 POINTS 数；'half' -> POINTS/2（bonds）"""
    tok = open(path, errors="ignore").read().split()
    i = tok.index("POINTS")
    n_pts = int(tok[i + 1])
    n = n_pts if vals_per_scalar is None else n_pts // 2
    pts = np.array(tok[i + 3: i + 3 + 3 * n_pts], dtype=float).reshape(n_pts, 3)
    scal, j = {}, i + 3 + 3 * n_pts
    while j < len(tok):
        if tok[j] == "SCALARS":
            name = tok[j + 1]
            k = tok.index("LOOKUP_TABLE", j) + 2
            scal[name] = np.array(tok[k: k + n], dtype=float)
            j = k + n
        else:
            j += 1
    return pts, scal


print("=" * 72)
print("【撤板验收 v2 · 全量标量场】")
print("=" * 72)

# ---------- 颗粒速度场（全 6392） ----------
pnp, snp = read_vtk(NP + r"\brazil_lat_s11_noplate-dem-particles-1.vtk")
por, sor = read_vtk(OR + r"\brazil_lat_s11-dem-particles-1.vtk")
v_np, v_or = snp["speed"], sor["speed"]
x, y = pnp[:, 0], pnp[:, 1]
print(f"\n[5a] v_max(step1)  撤板 = {v_np.max():.4e}  原模型 = {v_or.max():.4e}  "
      f"(逐元素差 {np.abs(v_np - v_or).max():.1e})")
print(f"     v_mean        撤板 = {v_np.mean():.4e}  原模型 = {v_or.mean():.4e}")
iface = np.abs(x) > 8.9e-3            # 界面锚定列 1020 颗
inner = ~iface
print(f"     界面列颗粒(|x|>8.9, {iface.sum()}颗): v_max={v_np[iface].max():.3e}, "
      f"v_mean={v_np[iface].mean():.3e}")
print(f"     内部颗粒({inner.sum()}颗):              v_max={v_np[inner].max():.3e}, "
      f"v_mean={v_np[inner].mean():.3e}")
o = np.argsort(v_np)[::-1][:5]
for k in o:
    print(f"       最快前5: 颗粒{k} v={v_np[k]:.3e} 位置=({x[k]*1e3:.2f}, {y[k]*1e3:.2f}) mm")
m_avg = snp["mass"].mean()
dt = 1.126187e-9
print(f"     预应力力上界 F <= v_max*m/dt = {v_np.max()*m_avg/dt:.4f} N  (m={m_avg:.3e} kg)")

# ---------- p-p 键（全 17304） ----------
bnp, sbnp = read_vtk(NP + r"\brazil_lat_s11_noplate-dem-bonds-1.vtk", "half")
bor, sbor = read_vtk(OR + r"\brazil_lat_s11-dem-bonds-1.vtk", "half")
fn, fo = sbnp["normal_force"], sbor["normal_force"]
brn, bro = sbnp["broken"], sbor["broken"]
print(f"\n[2] p-p 键数       撤板 = {len(bnp)//2}   原模型 = {len(bor)//2}")
print(f"     normal_force  撤板: max|F|={np.abs(fn).max():.3e} N, "
      f"非零(>1e-6)键={int((np.abs(fn)>1e-6).sum())}/{len(fn)}")
print(f"                   原模型: max|F|={np.abs(fo).max():.3e} N, "
      f"非零(>1e-6)键={int((np.abs(fo)>1e-6).sum())}/{len(fo)}")
print(f"     broken        撤板 = {int(brn.sum())}   原模型 = {int(bro.sum())}")

# ---------- 弧面贴附颗粒核查 ----------
r, R_DISC = 0.75e-3, 25.5e-3
gap_arc = R_DISC - np.hypot(x, y) - r
arc75 = gap_arc <= 0.1 * r
print(f"\n[3b] 弧面 R=25.5 贴附(<=75um)颗粒 {int(arc75.sum())} 颗: "
      f"其 v_max={v_np[arc75].max():.3e} m/s, |x| 范围 [{np.abs(x[arc75]).min()*1e3:.2f},"
      f"{np.abs(x[arc75]).max()*1e3:.2f}] mm, gap_min={gap_arc.min()*1e6:.1f} um")
gap_flat = 9.76e-3 - np.abs(x) - r
flat75 = (gap_flat <= 0.1 * r) & (np.abs(y) <= 23.5583e-3)
print(f"     平界面贴附颗粒 {int(flat75.sum())} 颗 (gap_min={gap_flat[flat75].min()*1e6:.1f} um): "
      f"其 v_max={v_np[flat75].max():.3e} m/s")
