# 粘结刚度探针：从任意已有算例的 bonds VTK 序列反演粘结弹簧刚度 k_bond，
# 并与候选解析式对比。不依赖 inp 结构（无需 *ParticleElement）。
#
# 用法: python tools/bond_stiffness_probe.py <stem> [kn dx]
#   例: python tools/bond_stiffness_probe.py dem_rucs_v025 3.2e7 0.0056
#
# 反演方法：取首帧与末帧，对每个未断键计算伸长 dL = L1 - L0 与法向力 Fn，
#           线性回归 Fn = k * dL + c（c 应接近 0）。
# 注意：normal_force 只是粘结力分量，不含并行接触斥力。
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read_vtk_bonds(path: Path):
    """返回 (端点A坐标, 端点B坐标, broken标志, normal_force)。"""
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.array([[float(v) for v in t.split()] for t in txt[i + 1:i + 1 + npts]])
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    lines = np.array([[int(v) for v in t.split()] for t in txt[j + 1:j + 1 + ncell]])
    A = pts[lines[:, 1]]
    B = pts[lines[:, 2]]

    def scalar(name):
        k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
        return np.array([float(v) for v in txt[k + 2:k + 2 + ncell]])

    try:
        broken = scalar("broken").astype(int)
    except StopIteration:
        broken = np.zeros(ncell, int)
    fn = scalar("normal_force")
    return A, B, broken, fn


def main():
    stem = sys.argv[1]
    kn = float(sys.argv[2]) if len(sys.argv) > 2 else None
    dx = float(sys.argv[3]) if len(sys.argv) > 3 else None
    out = ROOT / f"out-{stem}"
    bf = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda f: int(f.stem.rsplit("-", 1)[-1]))
    if len(bf) < 2:
        print(f"{stem}: 只有 {len(bf)} 帧 bonds，无法反演")
        return
    a0, b0, br0, _ = read_vtk_bonds(bf[0])
    # 末帧可能已大量断键，从后往前找第一个断键率 < 20% 的帧
    a1 = b1 = br1 = fn1 = None
    for cand in reversed(bf[1:]):
        ta, tb, tbr, tfn = read_vtk_bonds(cand)
        if len(tbr) and tbr.mean() < 0.20:
            a1, b1, br1, fn1 = ta, tb, tbr, tfn
            break
    if fn1 is None:
        a1, b1, br1, fn1 = read_vtk_bonds(bf[len(bf) // 2])
    n = min(len(br0), len(br1))
    a0, b0, br0 = a0[:n], b0[:n], br0[:n]
    a1, b1, br1, fn1 = a1[:n], b1[:n], br1[:n], fn1[:n]

    L0 = np.linalg.norm(b0 - a0, axis=1)
    L1 = np.linalg.norm(b1 - a1, axis=1)
    dL = L1 - L0
    alive = (br1 == 0)
    sel = alive & (np.abs(fn1) > 0.05) & (np.abs(dL) > 1e-12)
    print(f"{stem}: frames {bf[0].stem.rsplit('-',1)[-1]}->{bf[-1].stem.rsplit('-',1)[-1]}, "
          f"bonds {n}, broken {int(br1.sum())}, usable {int(sel.sum())}")
    if sel.sum() < 10:
        print("  受力键太少，无法反演")
        return
    A = np.vstack([dL[sel], np.ones(sel.sum())]).T
    k, c = np.linalg.lstsq(A, fn1[sel], rcond=None)[0]
    r = np.corrcoef(dL[sel], fn1[sel])[0, 1]
    print(f"  实测 k_bond = {k:.4e} N/m   (截距 {c:+.3e} N, 相关系数 r={r:+.4f})")
    print(f"  键长 L0: mean {L0.mean()*1e3:.4f} mm  min {L0.min()*1e3:.4f}  max {L0.max()*1e3:.4f} mm")
    if kn is not None and dx is not None:
        import math
        pred = kn * math.pi * dx / 4.0
        print(f"  候选式 k = kn*pi*dx/4 : {pred:.4e} N/m   实测/预测 = {k/pred:.4f}")
        pred2 = kn * math.pi * (dx / 2) ** 2 / L0[sel].mean()
        print(f"  候选式 k = kn*pi*r^2/L : {pred2:.4e} N/m   实测/预测 = {k/pred2:.4f}")
        print(f"  kn 直接当弹簧刚度  : {kn:.4e} N/m   实测/kn = {k/kn:.4e}")


if __name__ == "__main__":
    main()
