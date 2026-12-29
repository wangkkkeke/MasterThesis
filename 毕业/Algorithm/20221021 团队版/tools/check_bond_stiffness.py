# 粘结刚度审计：由粘结法向力与伸长量的关系反演粘结弹簧刚度，并与接触刚度 kn 对比。
# 用法: python tools/check_bond_stiffness.py dem_rbts_v025_bts
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_dem_bts import read_inp, read_bonds  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
KN_REF = 3.2e7
SIG_T_REF = 5e6
R = 0.0028


def read_scalar(path, name, npts):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    k = next(i for i, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
    return np.array([float(v) for v in txt[k + 2:k + 2 + npts]])


def main():
    stem = sys.argv[1] if len(sys.argv) > 1 else "dem_rbts_v025_bts"
    out = ROOT / f"out-{stem}"
    p0 = read_inp(stem)
    bf = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda f: int(f.stem.rsplit("-", 1)[-1]))
    a0, b0, _ = read_bonds(bf[0])
    a1, b1, br = read_bonds(bf[-1])
    fn1 = read_scalar(bf[-1], "normal_force", len(br))
    L0 = np.linalg.norm(b0 - a0, axis=1)
    L1 = np.linalg.norm(b1 - a1, axis=1)
    dL = L1 - L0

    # 初始有无间隙（>1e-7 视为有间隙）
    tree = np.argsort(L0)
    gapped = (L0 - 2 * R) > 1e-7
    print(f"{stem}: {len(br)} bonds, broken {int(br.sum())}")
    print(f"max |Fn| {np.abs(fn1).max():.2f} N, max elongation {np.abs(dL).max()*1e6:.1f} um "
          f"({np.abs(dL).max()/(2*R)*100:.1f}% of particle diameter)")
    area = np.pi * R ** 2
    print(f"reference rupture force for sigma_t=5 MPa and A=pi r^2: {SIG_T_REF*area:.1f} N")
    for lab, m in (("all", np.ones(len(dL), bool)), ("touching pairs", ~gapped), ("gapped pairs", gapped)):
        sel = m & (np.abs(fn1) > 0.5)
        if sel.sum() < 10:
            print(f"  {lab:15s}: too few loaded bonds ({sel.sum()})")
            continue
        A = np.vstack([dL[sel], np.ones(sel.sum())]).T
        k, c = np.linalg.lstsq(A, fn1[sel], rcond=None)[0]
        resid = np.corrcoef(dL[sel], fn1[sel])[0, 1]
        e_mod = k * L0[sel].mean() / area
        print(f"  {lab:15s} n={sel.sum():5d}  k_bond {k:+.4e} N/m  ({k/KN_REF*100:6.3f}% of kn)  "
              f"r {resid:+.3f}  -> effective bond modulus {e_mod/1e6:.1f} MPa")

    cx = 0.5 * (p0[:, 0].min() + p0[:, 0].max())
    cy = 0.5 * (p0[:, 1].min() + p0[:, 1].max())
    mid = 0.5 * (a0 + b0)
    dn = b0 - a0
    axn = np.argmax(np.abs(dn), axis=1)
    rho = np.hypot(mid[:, 0] - cx, mid[:, 1] - cy)
    print("central zone (rho < 0.2 D) bond tension by orientation (Fn > 0 assumed tension):")
    for i, nm in enumerate("xyz"):
        m = (rho < 0.2 * 0.1008) & (axn == i)
        print(f"  {nm}-oriented n={m.sum():5d} mean Fn {fn1[m].mean():+7.3f} N max {fn1[m].max():+7.3f} N")
    m = (rho < 0.2 * 0.1008) & (axn == 0)
    print(f"load required to reach 123 N in the most loaded central x-bond: "
          f"x{np.abs(fn1[m]).max() and 123/np.abs(fn1[m]).max():.1f}")

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    sel = np.abs(fn1) > 0.05
    ax[0].scatter(dL[sel] * 1e6, fn1[sel], s=4, alpha=0.4)
    xs = np.linspace(dL.min() * 1e6, dL.max() * 1e6, 20)
    kk = np.linalg.lstsq(np.vstack([dL[sel], np.ones(sel.sum())]).T, fn1[sel], rcond=None)[0][0]
    ax[0].plot(xs, kk * xs * 1e-6, "r-", lw=1.2, label=f"fit k = {kk:.2e} N/m")
    xr = np.array([dL.min() * 1e6, dL.max() * 1e6])
    ax[0].plot(xr, -KN_REF * xr * 1e-6, "g--", lw=1.0, label=f"contact kn = {KN_REF:.1e} N/m")
    ax[0].set_xlabel("bond elongation (um)"); ax[0].set_ylabel("bond normal force (N)")
    ax[0].legend(fontsize=8); ax[0].set_title(f"bond force-elongation, {stem}")
    ax[0].grid(alpha=0.3)
    m2 = (rho < 0.2 * 0.1008) & (axn == 0)
    ax[1].hist(fn1[m2], bins=60)
    ax[1].axvline(SIG_T_REF * area, color="r", lw=1.0, label=f"rupture ~{SIG_T_REF*area:.0f} N")
    ax[1].set_xlabel("central x-bond normal force (N)"); ax[1].set_ylabel("count")
    ax[1].set_title("pre-failure central tension"); ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3)
    fig.tight_layout()
    png = out / "bond_stiffness.png"
    fig.savefig(png, dpi=120)
    print("png", png)


if __name__ == "__main__":
    main()
