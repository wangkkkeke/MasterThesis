# -*- coding: utf-8 -*-
"""[已废弃 2026-10-07] 本脚本的 read_vtk 有 bug：把 SCALARS 行末尾的分量数当成了
数值个数（每个标量场只读了 1 个值）。请用 diag_noplate1b.py（全量解析）。
仅 POINTS/坐标部分解析正确。原始用途见下。"""
"""
撤板验收（brazil_lat_s11_noplate，1 步）—— 5 个量 + 几何归因 + 预应力判定
输出对比对象：原模型 brazil_lat_s11（带压板，同样有 step-1 输出）。
"""
import sys, io
import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

D = r"D:\WK\毕业\Algorithm\20221021 团队版\2026-10-02-FemDem-三维FEM-DEM"
NP = D + r"\out-brazil_lat_s11_noplate"
OR = D + r"\out-brazil_lat_s11"


def read_vtk(path):
    """返回 (points[n,3], {scalar_name: arr[n]})"""
    with open(path, "r", errors="ignore") as f:
        tok = f.read().split()
    i = tok.index("POINTS")
    n = int(tok[i + 1])
    pts = np.array(tok[i + 3: i + 3 + 3 * n], dtype=float).reshape(n, 3)
    scal, j = {}, i + 3 + 3 * n
    while j < len(tok):
        if tok[j] == "SCALARS":
            name, cnt = tok[j + 1], int(tok[j + 3])
            k = tok.index("LOOKUP_TABLE", j)          # 跳过 default
            k = k + 2
            scal[name] = np.array(tok[k: k + cnt], dtype=float)
            j = k + cnt
        else:
            j += 1
    return pts, scal


print("=" * 72)
print("【撤板验收 · brazil_lat_s11_noplate · 1 步】")
print("=" * 72)

# ---------- 1) 颗粒 + 速度 ----------
pnp, snp = read_vtk(NP + r"\brazil_lat_s11_noplate-dem-particles-1.vtk")
por, sor = read_vtk(OR + r"\brazil_lat_s11-dem-particles-1.vtk")
print(f"\n[1] DEM 颗粒数   撤板 = {len(pnp)}   原模型 = {len(por)}   (应 6392)")

v_np, v_or = snp["speed"], sor["speed"]
i_np, i_or = int(v_np.argmax()), int(v_or.argmax())
print(f"[5a] v_max(step1)  撤板 = {v_np.max():.4e} m/s (颗粒 {i_np})"
      f"   原模型 = {v_or.max():.4e} m/s (颗粒 {i_or})")
print(f"     v_mean(step1)  撤板 = {v_np.mean():.4e}   原模型 = {v_or.mean():.4e}")

# 预应力上界：F <= v*m/dt（一步内 v=a*dt=F/m*dt）
m_avg = snp["mass"].mean()
dt = 1.126187e-9
Fmax = v_np.max() * m_avg / dt
print(f"     预应力力上界 F <= v_max*m/dt = {Fmax:.3f} N "
      f"(m_avg={m_avg:.3e} kg, dt={dt:.2e} s)")

# ---------- 2) p-p 键 + 初始法向力 ----------
bnp, sbnp = read_vtk(NP + r"\brazil_lat_s11_noplate-dem-bonds-1.vtk")
bor, sbor = read_vtk(OR + r"\brazil_lat_s11-dem-bonds-1.vtk")
n_np, n_or = len(bnp) // 2, len(bor) // 2
print(f"\n[2] p-p 键数     撤板 = {n_np}   原模型 = {n_or}   (应 17304，不变)")
fn, fo = sbnp["normal_force"], sbor["normal_force"]
brn, bro = sbnp["broken"], sbor["broken"]
print(f"     p-p normal_force(step1)  撤板: max|F|={np.abs(fn).max():.4e} N, "
      f"非零键={int((np.abs(fn)>1e-6).sum())}/{n_np};  原模型: max|F|={np.abs(fo).max():.4e} N, "
      f"非零键={int((np.abs(fo)>1e-6).sum())}/{n_or}")
print(f"     broken(step1)  撤板 = {int(brn.sum())}   原模型 = {int(bro.sum())}   (应全 0)")

# ---------- 3) 几何归因：2262 个面粘结落在哪些表面 ----------
r = 0.75e-3
x, y = pnp[:, 0], pnp[:, 1]
R_DISC = 25.5e-3
X_INT, Y_PLATE0, Y_PLATE = 9.76e-3, 24.75e-3, 26.75e-3   # 界面 / 原板面 / 撤后板面
CAP = 0.1 * r                                            # 键捕获间隙 = 0.1r = 75 um

gap_flat = X_INT - np.abs(x) - r                  # 到平界面 x=±9.76 的间隙
gap_arc = R_DISC - np.hypot(x, y) - r              # 到圆弧 R=25.5 的间隙
gap_plate = Y_PLATE - np.abs(y) - r                 # 到撤后板面的间隙
in_chord = np.abs(y) <= 23.5583e-3                  # 界面 FEM 只在弦长范围内

c_flat = int(((gap_flat <= CAP) & in_chord).sum())
c_flat_out = int(((gap_flat <= CAP) & ~in_chord).sum())
c_arc = int((gap_arc <= CAP).sum())
print(f"\n[3] 几何归因（捕获间隙 0.1r = {CAP*1e6:.0f} um）")
print(f"     平界面 x=±9.76（|y|<=23.558 弦内）: 贴面颗粒 {c_flat} 颗"
      f"（弦外还有 {c_flat_out} 颗）")
print(f"     圆弧 R=25.5:                 贴弧颗粒 {c_arc} 颗")
print(f"     撤后板面 y=±26.75: 最近颗粒间隙 = {gap_plate.min()*1e6:.0f} um (>>捕获)")
for s in (-1, 1):
    col = (np.abs(x - s * 9.01e-3) < 5e-5)
    print(f"     锚定列 x={s*9.01:+.2f} mm: {int(col.sum())} 颗, "
          f"y 范围 [{y[col].min()*1e3:.2f}, {y[col].max()*1e3:.2f}] mm")
per_side = c_flat and (2262 / c_flat)
print(f"     => 若 2262 个侧向键全部落在平界面: 平均每颗贴面颗粒 {per_side:.2f} 个面键")

# ---------- 4) 压板反力 ----------
import csv
for tag, ddir in (("撤板", NP), ("原模型", OR)):
    p = ddir + r"\zMonitor-Node-plate_top.csv"
    with open(p) as f:
        rows = list(csv.reader(f))
    h = [c.strip() for c in rows[0]]
    r1 = rows[1]
    fy, fx, fz = (float(r1[h.index(k)]) for k in ("Fx(N)", "Fy(N)", "Fz(N)"))
    print(f"\n[4] 压板反力(step1) {tag}: Fx={fx:.3e}  Fy={fy:.3e}  Fz={fz:.3e} (N)")
    with open(ddir + r"\z-BD-" + ("brazil_lat_s11_noplate" if tag == "撤板" else "brazil_lat_s11") + ".csv") as f:
        rows = list(csv.reader(f))
    r1 = rows[1]
    print(f"     z-BD(step1) {tag}: Uy={float(r1[1]):.3e} m, Fy={float(r1[2]):.3e} N, Ek={float(r1[4]):.3e} J")

print("\n" + "=" * 72)
print("结论：撤板后 FEM 面粘结 2262 (原 2601, 压板贡献 339)；其余见上")
