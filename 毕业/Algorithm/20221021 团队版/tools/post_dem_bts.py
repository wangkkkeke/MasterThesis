# 巴西劈裂标定后处理：P-u、断键时空分布、分区统计、起裂位置、整体滑移检查、强度换算。
# 用法: python tools/post_dem_bts.py dem_calib_bts_v025 [dem_calib_bts_v0125]
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
GAP = 2e-5


def read_inp(stem):
    L = (ROOT / f"{stem}.inp").read_text(encoding="utf-8").splitlines()
    i = L.index("*ParticleElement")
    pts = []
    for s in L[i + 1:]:
        if s.startswith("*"):
            break
        pts.append([float(v) for v in s.split(",")[:3]])
    return np.array(pts)


def read_particles(path):
    L = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, s in enumerate(L) if s.startswith("POINTS"))
    n = int(L[i].split()[1])
    return np.array([[float(v) for v in L[i + 1 + a].split()[:3]] for a in range(n)])


def read_bonds(path):
    L = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, s in enumerate(L) if s.startswith("POINTS"))
    n = int(L[i].split()[1])
    pts = np.array([[float(v) for v in L[i + 1 + a].split()[:3]] for a in range(n)])
    j = next(k for k, s in enumerate(L) if s.startswith("SCALARS broken"))
    nb = int(L[j - 1].split()[1])
    br = np.array([int(s) for s in L[j + 2:j + 2 + nb]])
    return pts[0::2], pts[1::2], br


def monitor(stem, name):
    p = ROOT / f"out-{stem}" / f"zMonitor-Node-{name}.csv"
    rows = list(csv.DictReader(p.open(encoding="utf-8"), skipinitialspace=True))
    return np.array([[int(r["nhcstep"]), float(r["Uy(m)"]), float(r["Fy(N)"])] for r in rows if r.get("Fy(N)")])


def analyse(stem):
    out = ROOT / f"out-{stem}"
    p0 = read_inp(stem)
    xc, yc = p0[:, 0].mean(), p0[:, 1].mean()
    D = p0[:, 1].max() - p0[:, 1].min() + 2 * R
    t = p0[:, 2].max() - p0[:, 2].min() + 2 * R
    toprow = p0[np.isclose(p0[:, 1], p0[:, 1].max())]
    a2 = toprow[:, 0].max() - toprow[:, 0].min() + 2 * R
    alpha = math.asin(min(1.0, a2 / D))
    hondros = (math.sin(2 * alpha) - alpha) / alpha
    top = monitor(stem, "plate_top"); bot = monitor(stem, "plate_bot")
    step, uy, P = top[:, 0], top[:, 1], np.abs(top[:, 2])
    u = np.maximum(-uy - GAP, 0.0)
    ip = int(np.argmax(P)); Pf = P[ip]
    s_std = 2 * Pf / (math.pi * D * t)
    after = np.where((np.arange(len(P)) > ip) & (P < 0.5 * Pf))[0]
    print(f"== {stem}")
    print(f"D {D*1000:.1f} mm  t {t*1000:.1f} mm  flat contact width 2a {a2*1000:.1f} mm (2a/D {a2/D:.3f}, alpha {math.degrees(alpha):.1f} deg)")
    print(f"Pf {Pf/1000:.3f} kN at step {int(step[ip])}, u {u[ip]*1000:.4f} mm; bottom plate at same step {abs(bot[ip,2])/1000:.3f} kN")
    print(f"post-peak P<0.5Pf at step {int(step[after[0]]) if len(after) else 'not reached'}; final P {P[-1]/1000:.3f} kN")
    print(f"sigma_t standard 2P/(pi D t) {s_std/1e6:.3f} MPa; Hondros flat-arc factor {hondros:.3f} -> center tensile {s_std*hondros/1e6:.3f} MPa")

    files = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda p: int(p.stem.rsplit("-", 1)[-1]))
    first_break = {}
    hist = []
    prev = None
    for f in files:
        st = int(f.stem.rsplit("-", 1)[-1])
        a, b, br = read_bonds(f)
        if prev is None:
            a0, b0 = a, b
            mid0 = 0.5 * (a0 + b0)
            d0 = b0 - a0
            axis = np.argmax(np.abs(d0), axis=1)
        newly = np.where((br == 1) & (np.array([k not in first_break for k in range(len(br))])))[0]
        for k in newly:
            first_break[k] = st
        hist.append((st, int(br.sum())))
        prev = br
    nb = len(prev)
    print("broken bonds vs step:", ", ".join(f"{s}:{n}" for s, n in hist if n > 0)[:900] or "none")

    rho = np.hypot(mid0[:, 0] - xc, mid0[:, 1] - yc)
    load = (np.abs(mid0[:, 1] - yc) > 0.35 * D) & (np.abs(mid0[:, 0] - xc) <= a2 / 2 + R)
    center = rho < 0.2 * D
    edge = (rho > 0.4 * D) & ~load
    region = np.where(center, "center", np.where(load, "load", np.where(edge, "edge", "mid")))
    ks = np.array(sorted(first_break, key=lambda k: first_break[k]))
    if len(ks):
        s1 = first_break[ks[0]]
        firsts = [k for k in ks if first_break[k] == s1]
        print(f"first broken at frame step {s1}: n {len(firsts)}; regions {dict(zip(*np.unique(region[firsts], return_counts=True)))}; "
              f"axes {dict(zip(*np.unique(axis[firsts], return_counts=True)))}; |x-xc| mm median {np.median(np.abs(mid0[firsts,0]-xc))*1000:.1f}, |y-yc| median {np.median(np.abs(mid0[firsts,1]-yc))*1000:.1f}")
        P_at = P[np.searchsorted(step, s1)] if s1 <= step[-1] else float("nan")
        print(f"  load at first-break frame {P_at/1000:.3f} kN ({P_at/Pf*100:.0f}% Pf)")
        pk_step = int(step[ip])
        for lab, sel in (("<=peak", [k for k in ks if first_break[k] <= pk_step + 2000]), ("final", list(ks))):
            if not sel:
                print(f"  {lab}: none"); continue
            r, c = np.unique(region[sel], return_counts=True)
            ax_u, ax_c = np.unique(axis[sel], return_counts=True)
            print(f"  {lab}: n {len(sel)} regions {dict(zip(r, c))} axes(x0,y1,z2) {dict(zip(ax_u, ax_c))}")
        xs = mid0[ks, 0] - xc
        print(f"  final broken |x-xc|<=6mm (central splitting band) {(np.abs(xs)<=0.006).mean()*100:.0f}%; y span of those {(mid0[ks][np.abs(xs)<=0.006,1].min()-yc)*1000 if (np.abs(xs)<=0.006).any() else float('nan'):.1f}..{(mid0[ks][np.abs(xs)<=0.006,1].max()-yc)*1000 if (np.abs(xs)<=0.006).any() else float('nan'):.1f} mm")

    pf = sorted(out.glob(f"{stem}-dem-particles-*.vtk"), key=lambda p: int(p.stem.rsplit("-", 1)[-1]))
    q0 = read_particles(pf[0])
    tree = cKDTree(q0)
    _, ia = tree.query(a0); _, ib = tree.query(b0)
    deg = np.bincount(np.r_[ia, ib], minlength=len(q0))
    brk_all = np.array([k in first_break for k in range(nb)])
    bdeg = np.bincount(np.r_[ia[brk_all], ib[brk_all]], minlength=len(q0))
    print(f"broken particles: >=1 broken bond {(bdeg>0).sum()}, all bonds broken {((bdeg==deg)&(deg>0)).sum()} of {len(q0)}")
    for f in pf:
        st = int(f.stem.rsplit("-", 1)[-1])
        if st in (int(step[ip]) // 2000 * 2000, pf[-1] and int(pf[-1].stem.rsplit('-',1)[-1])):
            q = read_particles(f); d = q - q0
            print(f"  step {st}: centroid shift x {d[:,0].mean()*1000:+.3f} z {d[:,2].mean()*1000:+.3f} mm; |dx| max {np.abs(d[:,0]).max()*1000:.2f} median {np.median(np.abs(d[:,0]))*1000:.3f} mm; |dz| max {np.abs(d[:,2]).max()*1000:.2f} mm")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    ax[0].plot(u * 1000, P / 1000, label="top plate")
    ax[0].plot(np.maximum(-uy - GAP, 0) * 1000, np.abs(bot[:, 2]) / 1000, ":", label="bottom plate")
    ax[0].axvline(u[ip] * 1000, color="k", lw=0.6)
    ax[0].set_xlabel("plate displacement u (mm)"); ax[0].set_ylabel("P (kN)"); ax[0].legend()
    a2x = ax[0].twinx()
    hs = np.array(hist)
    a2x.plot(np.interp(hs[:, 0], step, u) * 1000, hs[:, 1], "r.-", ms=3)
    a2x.set_ylabel("broken bonds", color="r")
    if len(ks):
        ts = np.array([first_break[k] for k in ks])
        sc = ax[1].scatter((mid0[ks, 0] - xc) * 1000, (mid0[ks, 1] - yc) * 1000, c=ts, s=6, cmap="viridis")
        fig.colorbar(sc, ax=ax[1], label="break frame step")
        sel = ks[ts <= int(step[ip]) + 2000]
        ax[2].scatter((mid0[sel, 0] - xc) * 1000, (mid0[sel, 1] - yc) * 1000, s=8, c="r")
    th = np.linspace(0, 2 * np.pi, 200)
    for a_ in ax[1:]:
        a_.plot(D / 2 * 1000 * np.cos(th), D / 2 * 1000 * np.sin(th), "k-", lw=0.5)
        a_.axhspan(D / 2 * 1000 - 1, D / 2 * 1000 + 1, xmin=0.5 - a2 / D / 2 * 0.8, xmax=0.5 + a2 / D / 2 * 0.8, color="gray")
        a_.set_aspect("equal"); a_.set_xlabel("x - xc (mm)"); a_.set_ylabel("y - yc (mm)")
        a_.set_xlim(-60, 60); a_.set_ylim(-60, 60)
    ax[1].set_title("all broken bonds (x-y projection), colour = break step")
    ax[2].set_title("broken bonds up to peak")
    fig.tight_layout()
    png = out / "bts_diag.png"
    fig.savefig(png, dpi=110)
    print("png", png)
    return dict(stem=stem, u=u, P=P, Pf=Pf, ip=ip, s_std=s_std, hondros=hondros, hist=hist, D=D, t=t)


def main():
    res = [analyse(s) for s in sys.argv[1:]]
    if len(res) == 2:
        a, b = res
        for k, lab in (("s_std", "standard"),):
            print(f"rate_difference ({lab}) = {abs(b[k]-a[k])/a[k]*100:.2f}%")
        fig, ax = plt.subplots(figsize=(6, 4.4))
        for r in res:
            ax.plot(r["u"] / r["u"][r["ip"]], r["P"] / r["Pf"], label=r["stem"])
        ax.set_xlabel("u / u_peak"); ax.set_ylabel("P / Pf"); ax.legend()
        fig.tight_layout(); fig.savefig(ROOT / f"out-{b['stem']}" / "bts_rate_compare.png", dpi=110)


if __name__ == "__main__":
    main()
