# 随机排布初始化核查：颗粒数/固相率/间隙分布/配位数/g(r)/接触方向组构；若有 1 步输出则反推程序粘结距离容差。
# 用法: python tools/check_random_pack.py dem_rbts_v025_init
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_dem_bts import read_inp, read_bonds  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
D = 2 * R
RD, T, XC, YC = 0.0504, 0.056, 0.056, 0.056
GAP_TH = [0.0, 1e-9, 1e-8, 1e-7, 2.8e-7, 1e-6, 1e-5, 2.8e-5, 1e-4, 2.8e-4, 5.6e-4]


def main():
    stem = sys.argv[1]
    x = read_inp(stem)
    n = len(x)
    phi = n * 4 / 3 * math.pi * R ** 3 / (math.pi * RD ** 2 * T)
    pr = cKDTree(x).query_pairs(4 * D, output_type="ndarray")
    dist = np.linalg.norm(x[pr[:, 1]] - x[pr[:, 0]], axis=1)
    gap = dist - D
    near = gap < 0.1 * D
    print(f"N={n} phi={phi:.4f} (nominal disc D={2*RD*1000:.1f} mm t={T*1000:.0f} mm)")
    print(f"min gap = {gap.min():.3e} m ({gap.min()/R:.2e} r)")
    print("gap threshold [m] : pairs : mean coordination")
    for g in GAP_TH:
        c = int((gap <= g).sum())
        print(f"  <= {g:.1e} : {c:6d} : {2*c/n:.3f}")
    rho = np.hypot(x[:, 0] - XC, x[:, 1] - YC)
    print(f"wall-touching: side {(rho > RD - R - 1e-6).sum()}, z-faces {((x[:,2] < R + 1e-6) | (x[:,2] > T - R - 1e-6)).sum()}")

    c0 = gap <= 2.8e-7
    deg = np.bincount(pr[c0].ravel(), minlength=n)
    print("touch-coordination histogram:", {int(k): int(v) for k, v in zip(*np.unique(deg, return_counts=True))})
    u = (x[pr[c0, 1]] - x[pr[c0, 0]]) / dist[c0, None]
    F = u.T @ u / len(u)
    ev = np.linalg.eigvalsh(F)
    axis_frac = (np.abs(u).max(axis=1) > math.cos(math.radians(10))).mean()
    print(f"fabric eigenvalues {np.round(ev, 3)} (isotropic 0.333); contact normals within 10 deg of an axis: "
          f"{axis_frac*100:.1f}% (random ~4.6%)")

    inner = (rho < RD - 3 * D) & (x[:, 2] > 3 * D) & (x[:, 2] < T - 3 * D)
    ii = np.where(inner)[0]
    sel = inner[pr[:, 0]] | inner[pr[:, 1]]
    w = np.where(inner[pr[sel, 0]] & inner[pr[sel, 1]], 2, 1)
    edges = np.linspace(0.9 * D, 3 * D, 106)
    h, _ = np.histogram(dist[sel], bins=edges, weights=w)
    shell = 4 / 3 * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    nden = n / (math.pi * RD ** 2 * T)
    g_r = h / (len(ii) * shell * nden)
    rc = 0.5 * (edges[1:] + edges[:-1]) / D

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    ax[0].plot(rc, g_r)
    for v in (1, math.sqrt(2), math.sqrt(3), 2):
        ax[0].axvline(v, color="0.7", ls="--", lw=0.8)
    ax[0].set_xlabel("r / d"); ax[0].set_ylabel("g(r) (interior particles)"); ax[0].set_title(f"g(r), N={n}, phi={phi:.3f}")
    gg = gap[near]
    ax[1].hist(np.clip(gg, -3e-7, None) / R, bins=200)
    ax[1].set_yscale("log"); ax[1].set_xlabel("gap / r"); ax[1].set_title("pair gap distribution (gap < 0.1 d)")
    ax[2].scatter(x[:, 0], x[:, 1], s=2, c=x[:, 2], cmap="viridis")
    ax[2].set_aspect("equal"); ax[2].set_title("x-y projection (colour = z)")

    out = ROOT / f"out-{stem}"
    bf = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda p: int(p.stem.rsplit("-", 1)[-1])) if out.is_dir() else []
    if bf:
        a, b, br = read_bonds(bf[0])
        tree = cKDTree(x)
        da, ia = tree.query(a); db, ib = tree.query(b)
        print(f"\nbonds file {bf[0].name}: {len(a)} bonds, endpoint match max err {max(da.max(), db.max()):.2e} m")
        log = ROOT / f"run_{stem}.log"
        if log.is_file():
            m = re.search(r"颗粒粘结 (\d+)", log.read_text(encoding="utf-8", errors="ignore"))
            print(f"log bond count: {m.group(1) if m else 'n/a'}")
        key = lambda i, j: np.minimum(i, j) * n + np.maximum(i, j)
        bset = np.unique(key(ia, ib))
        bonded = np.isin(key(pr[:, 0], pr[:, 1]), bset)
        bg = np.linalg.norm(x[ib] - x[ia], axis=1) - D
        print(f"bonded pair gap: min {bg.min():.3e} max {bg.max():.3e} m (max {bg.max()/R:.2e} r)")
        ug = gap[~bonded]
        print(f"unbonded pair min gap: {ug.min():.3e} m ({ug.min()/R:.2e} r)")
        print(f"=> bond distance tolerance in ({bg.max():.3e}, {ug.min():.3e}] m")
        print(f"bonds per particle mean {2*len(bset)/n:.3f}; isolated (0 bonds) {(np.bincount(np.r_[ia, ib], minlength=n)==0).sum()}")
        ax[1].axvline(bg.max() / R, color="r", lw=0.8)
    fig.tight_layout()
    png = (out if out.is_dir() else ROOT) / "pack_check.png"
    fig.savefig(png, dpi=120)
    print(f"figure: {png}")


if __name__ == "__main__":
    main()
