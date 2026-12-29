# 随机排布静置稳定性检查（第 3 步）：压板不动时的颗粒漂移、粘结力、断键，以及有间隙粘结是否存在预应力。
# 用法: python tools/check_random_settle.py dem_rbts_v0_settle
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_dem_bts import read_inp, read_particles, read_bonds  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
D = 2 * R
GAP = 2e-5          # make_dem_calib.GAP：压板与试样初始间隙
PLATE_T = 0.01


def list_frames(out, stem, kind):
    fs = sorted(out.glob(f"{stem}-dem-{kind}-*.vtk"),
                key=lambda p: int(p.stem.rsplit("-", 1)[-1]))
    return [(int(p.stem.rsplit("-", 1)[-1]), p) for p in fs]


def read_scalar(path, name, npts):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    k = next(i for i, t in enumerate(txt) if t.startswith(f"SCALARS {name} ") or t == f"SCALARS {name} double 1"
             or t.startswith(f"SCALARS {name}"))
    return np.array([float(v) for v in txt[k + 2:k + 2 + npts]])


def main():
    stem = sys.argv[1] if len(sys.argv) > 1 else "dem_rbts_v0_settle"
    out = ROOT / f"out-{stem}"
    x0 = read_inp(stem)
    n = len(x0)
    tree0 = cKDTree(x0)

    # ---------- 初始几何 ----------
    pr = cKDTree(x0).query_pairs(4 * D, output_type="ndarray")
    dist0 = np.linalg.norm(x0[pr[:, 1]] - x0[pr[:, 0]], axis=1)
    gap0 = dist0 - D
    ymin, ymax = x0[:, 1].min() - R, x0[:, 1].max() + R
    bot_face, top_face = ymin - GAP, ymax + GAP          # 下压板上表面 / 上压板下表面
    print(f"{stem}: N={n}")
    print(f"initial min pair gap = {gap0.min():.3e} m ({gap0.min()/R:.2e} r)")
    print(f"plates: bottom top-face y={bot_face:.6f}, top bottom-face y={top_face:.6f}, "
          f"clearance bot={(x0[:,1]-R).min()-bot_face:.3e} m, top={top_face-(x0[:,1]+R).max():.3e} m")

    # ---------- 粘结（用第 1 帧确定哪些颗粒对有粘结）----------
    pf = list_frames(out, stem, "particles")
    bf = list_frames(out, stem, "bonds")
    a0, b0, _ = read_bonds(bf[0][1])
    da, ia = tree0.query(a0)
    db, ib = tree0.query(b0)
    if max(da.max(), db.max()) > 1e-6:
        raise SystemExit(f"bond endpoints do not match input particles ({max(da.max(), db.max()):.2e})")
    key = lambda i, j: np.minimum(i, j) * n + np.maximum(i, j)
    bkey = np.unique(key(ia, ib))
    pair_key = key(pr[:, 0], pr[:, 1])
    is_bond = np.isin(pair_key, bkey)
    bgap = gap0[is_bond]
    print(f"bonds={len(bkey)} of {len(pr)} candidate pairs; bonded-pair gap: min {bgap.min():.3e} "
          f"max {bgap.max():.3e} m ({bgap.max()/R:.3f} r)")
    gapped_mask = bgap > 1e-7                      # 有间隙的粘结（非恰好接触）
    print(f"  touching bonds (gap<=1e-7 m): {(~gapped_mask).sum()}, gapped bonds: {gapped_mask.sum()}")

    # ---------- 逐帧统计 ----------
    rows = []
    storeX = {}
    for s, p in pf:
        x = read_particles(p)
        storeX[s] = x
        d = np.linalg.norm(x - x0, axis=1)
        sp = read_scalar(p, "speed", n)
        tp = cKDTree(x).query_pairs(4 * D, output_type="ndarray")
        mingap = (np.linalg.norm(x[tp[:, 1]] - x[tp[:, 0]], axis=1) - D).min()
        clear_bot = (x[:, 1] - R).min() - bot_face
        clear_top = top_face - (x[:, 1] + R).max()
        rows.append((s, d.max(), d.mean(), d.std(), sp.max(), sp.mean(), mingap, clear_bot, clear_top))

    print("\n step | disp max | disp mean | disp std | speed max | speed mean | min pair gap | clear bot | clear top")
    print("      |   (m)    |    (m)    |   (m)    |   (m/s)   |   (m/s)    |     (m)      |   (m)    |   (m)")
    for r in rows:
        print(f"{r[0]:6d} | {r[1]:.3e} | {r[2]:.3e} | {r[3]:.3e} | {r[4]:.3e} | {r[5]:.3e} | {r[6]:.3e} | "
              f"{r[7]:.3e} | {r[8]:.3e}")

    # ---------- 粘结力与断键 ----------
    print("\n step | nbond | broken | max|Fn| (N) | mean|Fn| gapped (N) | mean|Fn| touching (N)")
    fn_series = []
    for s, p in bf:
        a, b, br = read_bonds(p)
        fn = read_scalar(p, "normal_force", len(br))
        _, ibb = tree0.query(b)
        _, iaa = tree0.query(a)
        kk = key(iaa, ibb)
        order = np.argsort(bkey)
        pos = np.searchsorted(bkey, kk, sorter=order)
        gm = np.zeros(len(br), bool)
        ok = np.isin(kk, bkey)
        gm[ok] = gapped_mask[pos[ok]]
        print(f"{s:6d} | {len(br):5d} | {int(br.sum()):6d} | {np.abs(fn).max():.4e} | "
              f"{np.abs(fn[gm]).mean() if gm.any() else 0.0:.4e} | {np.abs(fn[~gm]).mean():.4e}")
        fn_series.append((s, np.abs(fn).max(), int(br.sum())))

    # ---------- 预应力判定：有间隙粘结的两端是否被拉近 ----------
    xend = storeX[pf[-1][0]]
    dend = np.linalg.norm(xend[pr[:, 1]] - xend[pr[:, 0]], axis=1)
    dd = (dend - dist0)[is_bond]
    print("\nprestress test: change of bonded-pair distance from step 1 to step %d" % pf[-1][0])
    for lab, m in (("touching", ~gapped_mask), ("gapped  (0,0.1r]", gapped_mask)):
        if m.sum():
            v = dd[m]
            print(f"  {lab:16s} n={m.sum():5d}  mean {v.mean():+.3e} m  median {np.median(v):+.3e} m  "
                  f"min {v.min():+.3e}  max {v.max():+.3e}  |.| max {np.abs(v).max():.3e}")
    unb = ~is_bond
    near_unb = unb & (gap0 < 0.1 * D)
    if near_unb.sum():
        v = (dend - dist0)[near_unb]
        print(f"  unbonded near  n={near_unb.sum():5d}  mean {v.mean():+.3e} m  median {np.median(v):+.3e} m")

    # ---------- 压板监测力 ----------
    for name in ("plate_top", "plate_bot"):
        mpath = out / f"zMonitor-Node-{name}.csv"
        if not mpath.is_file():
            continue
        rows_m = list(csv.DictReader(mpath.open(encoding="utf-8"), skipinitialspace=True))
        fy = np.array([float(r["Fy(N)"]) for r in rows_m if r.get("Fy(N)")])
        uy = np.array([float(r["Uy(m)"]) for r in rows_m if r.get("Fy(N)")])
        st = np.array([int(r["nhcstep"]) for r in rows_m if r.get("Fy(N)")])
        print(f"\nmonitor {name}: {len(st)} rows, steps {st.min()}-{st.max()}, "
              f"Uy range [{uy.min():.3e}, {uy.max():.3e}] m, Fy range [{fy.min():.4e}, {fy.max():.4e}] N")

    # ---------- 图 ----------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.0))
    steps = [r[0] for r in rows]
    # 浅色主题
    ax[0].plot(steps, [r[1] * 1e9 for r in rows], "o-", ms=3, label="max")
    ax[0].plot(steps, [r[2] * 1e9 for r in rows], "s-", ms=3, label="mean")
    ax[0].set_xlabel("step"); ax[0].set_ylabel("particle displacement (nm)"); ax[0].legend()
    ax[0].set_title("drift from t=0 (plates fixed)")
    ax[1].plot(steps, [r[4] for r in rows], "o-", ms=3, label="max")
    ax[1].plot(steps, [r[5] for r in rows], "s-", ms=3, label="mean")
    ax[1].set_xlabel("step"); ax[1].set_ylabel("speed (m/s)"); ax[1].legend()
    ax[1].set_yscale("log"); ax[1].set_title("particle speed")
    fs_ = [f[0] for f in fn_series]
    ax[2].plot(fs_, [f[1] for f in fn_series], "o-", ms=3, color="tab:red")
    ax[2].set_xlabel("step"); ax[2].set_ylabel("max |bond normal force| (N)")
    ax[2].set_title(f"broken bonds: {fn_series[-1][2]}")
    for aa in ax:
        aa.grid(alpha=0.3)
    fig.tight_layout()
    png = out / "settle_check.png"
    fig.savefig(png, dpi=120)
    print(f"\nfigure: {png}")


if __name__ == "__main__":
    main()
