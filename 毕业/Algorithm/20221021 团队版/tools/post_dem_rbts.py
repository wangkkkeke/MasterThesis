# 随机排布巴西劈裂后处理：P-u、接触宽度与 σt、破坏模式判定（中心起裂 / 拉裂主导 / 无整体滑移）。
# 用法: python tools/post_dem_rbts.py dem_rbts_v025_bts [dem_rbts_v0125_bts]
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_dem_bts import read_inp, read_particles, read_bonds, monitor  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
Dp = 2 * R
GAP = 2e-5


def read_scalar(path, name, npts):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    k = next(i for i, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
    return np.array([float(v) for v in txt[k + 2:k + 2 + npts]])


def hondros(a2, D):
    """Hondros 中心拉应力修正系数 sin(2a)/a - 1，a = asin(a2/D)；线载荷极限为 1。"""
    al = math.asin(min(1.0, a2 / D))
    return (math.sin(2 * al) - al) / al


def analyse(stem):
    out = ROOT / f"out-{stem}"
    p0 = read_inp(stem)
    n = len(p0)
    cx = 0.5 * (p0[:, 0].min() + R + p0[:, 0].max() - R)
    cy = 0.5 * (p0[:, 1].min() + R + p0[:, 1].max() - R)
    D = p0[:, 1].max() - p0[:, 1].min() + Dp
    t = p0[:, 2].max() - p0[:, 2].min() + Dp
    print(f"== {stem}")
    print(f"N={n}  D {D*1000:.1f} mm  t {t*1000:.1f} mm  t/D {t/D:.3f}  D/d_particle {D/Dp:.1f}  "
          f"solid fraction {n*4/3*math.pi*R**3/(math.pi*(D/2)**2*t):.3f}")
    print(f"centre from bounding box: xc {cx*1000:.2f} yc {cy*1000:.2f} mm (mean of particles "
          f"{p0[:,0].mean()*1000:.2f} {p0[:,1].mean()*1000:.2f})")

    # ---------- 载荷 ----------
    top = monitor(stem, "plate_top")
    bot = monitor(stem, "plate_bot")
    step, uy, P = top[:, 0], top[:, 1], np.abs(top[:, 2])
    u = np.maximum(-uy - GAP, 0.0)
    ip = int(np.argmax(P)); Pf = P[ip]; upk = u[ip]
    after = np.where((np.arange(len(P)) > ip) & (P < 0.5 * Pf))[0]
    print(f"Pf {Pf/1000:.3f} kN at step {int(step[ip])} (u {upk*1000:.4f} mm); bottom plate same step "
          f"{abs(bot[ip,2])/1000:.3f} kN; max |Ftop-Fbot| mismatch {np.abs(P-np.abs(bot[:,2])).max()/1000:.4f} kN")
    print(f"post-peak: P<0.5Pf at step {int(step[after[0]]) if len(after) else 'not reached'}; "
          f"final P {P[-1]/1000:.3f} kN ({P[-1]/Pf*100:.0f}% Pf)")

    # ---------- 接触宽度（三种口径） ----------
    ytop0 = p0[:, 1].max() + R
    widths = {}
    for lab, delta in (("within 0.1r of top", 0.1 * R), ("within 0.3r of top", 0.3 * R),
                       ("within 1r of top", 1.0 * R)):
        sel = p0[:, 1] + R >= ytop0 - delta
        widths[lab] = p0[sel, 0].max() - p0[sel, 0].min() + Dp
    eligible = p0[:, 0][p0[:, 1] + R >= ytop0 - (upk + GAP)]
    widths[f"reached by plate at u={upk*1000:.3f} mm"] = eligible.max() - eligible.min() + Dp
    s_std = 2 * Pf / (math.pi * D * t)
    print("\ncontact width estimates and resulting tensile strength:")
    for lab, a2 in widths.items():
        h_ = hondros(a2, D)
        print(f"  2a = {a2*1000:6.2f} mm ({lab:34s}) 2a/D {a2/D:.3f}  alpha {math.degrees(math.asin(min(1,a2/D))):5.1f} deg  "
              f"Hondros {h_:.3f}  sigma_t {s_std*h_/1e6:.3f} MPa")
    print(f"  standard 2P/(pi D t) = {s_std/1e6:.3f} MPa")

    # ---------- 粘结 ----------
    pfiles = sorted(out.glob(f"{stem}-dem-particles-*.vtk"), key=lambda f: int(f.stem.rsplit("-", 1)[-1]))
    bfiles = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda f: int(f.stem.rsplit("-", 1)[-1]))
    tree = cKDTree(p0)
    first_break, hist = {}, []
    fn_frame = {}
    for f in bfiles:
        st = int(f.stem.rsplit("-", 1)[-1])
        a, b, br = read_bonds(f)
        fn_frame[st] = read_scalar(f, "normal_force", len(br))
        a0, b0 = a, b
        newly = np.where((br == 1) & ~np.isin(np.arange(len(br)), list(first_break)))[0]
        for k in newly:
            first_break[k] = st
        hist.append((st, int(br.sum()), len(br)))
    nb = hist[-1][2]
    mid0 = 0.5 * (a0 + b0)
    dvec = b0 - a0
    axis = np.argmax(np.abs(dvec), axis=1)
    print(f"\nbonds {nb} (constant: {len(set(h[2] for h in hist))==1})")
    print("broken vs step:", ", ".join(f"{s}:{k}" for s, k, _ in hist if k) or "NONE")

    rho = np.hypot(mid0[:, 0] - cx, mid0[:, 1] - cy)
    a2ref = widths[f"reached by plate at u={upk*1000:.3f} mm"]
    load = (np.abs(mid0[:, 1] - cy) > 0.35 * D) & (np.abs(mid0[:, 0] - cx) <= a2ref / 2 + R)
    center = rho < 0.2 * D
    edge = (rho > 0.4 * D) & ~load
    region = np.where(center, "center", np.where(load, "load", np.where(edge, "edge", "mid")))
    ks = np.array(sorted(first_break, key=lambda k: first_break[k]))
    if len(ks):
        s1 = first_break[ks[0]]
        fi = [k for k in ks if first_break[k] == s1]
        print(f"first broken bonds appear in frame {s1}: n={len(fi)}; "
              f"regions {dict(zip(*np.unique(region[fi], return_counts=True)))}; "
              f"axis(x0,y1,z2) {dict(zip(*np.unique(axis[fi], return_counts=True)))}")
        print(f"  their distance from centre: median {np.median(rho[fi])*1000:.1f} mm, "
              f"min {rho[fi].min()*1000:.1f}, max {rho[fi].max()*1000:.1f} "
              f"(>0.2D={0.2*D*1000:.1f} is 'outside centre')")
        j = int(np.searchsorted(step, s1))
        print(f"  load at that frame {P[j]/1000:.3f} kN = {P[j]/Pf*100:.0f}% Pf (u {u[j]*1000:.4f} mm)")
        for lab, sel in (("up to peak", [k for k in ks if first_break[k] <= int(step[ip])]), ("all", list(ks))):
            r_, c_ = np.unique(region[sel], return_counts=True)
            au_, ac_ = np.unique(axis[sel], return_counts=True)
            print(f"  {lab:9s} n={len(sel):5d} regions {dict(zip(r_, c_))} axes {dict(zip(au_, ac_))}")
        xs = mid0[ks, 0] - cx
        band = np.abs(xs) <= 0.006
        print(f"  central splitting band |x-xc|<=6 mm: {band.mean()*100:.0f}% of broken bonds; "
              f"their y range {((mid0[ks,1]-cy)*1000)[band].min():.1f}..{((mid0[ks,1]-cy)*1000)[band].max():.1f} mm "
              f"(half height {D/2*1000:.1f} mm)")

        # 拉裂证据：首破前一帧的粘结法向力（约定 Fn>0 为拉）
        s0 = max([s for s, _, _ in hist if s < s1], default=bfiles[0].stem)
        pre = bfiles[[int(f.stem.rsplit('-', 1)[-1]) for f in bfiles].index(s0)]
        a_, b_, br_ = read_bonds(pre)
        fn_ = read_scalar(pre, "normal_force", len(br_))
        mid_ = 0.5 * (a_ + b_)
        dn = b_ - a_
        an = np.argmax(np.abs(dn), axis=1)
        rho_ = np.hypot(mid_[:, 0] - cx, mid_[:, 1] - cy)
        for lab, m in (("central column, x-oriented bonds", (rho_ < 0.2 * D) & (an == 0)),
                       ("central column, y-oriented bonds", (rho_ < 0.2 * D) & (an == 1)),
                       ("near platens (|y-yc|>0.35D)", np.abs(mid_[:, 1] - cy) > 0.35 * D)):
            if m.sum():
                print(f"  pre-break frame {int(pre.stem.rsplit('-',1)[-1])}: {lab:36s} n={m.sum():5d} "
                      f"mean Fn {fn_[m].mean():+7.3f} N  max {fn_[m].max():+7.3f}  min {fn_[m].min():+7.3f}")
    else:
        print("NO BROKEN BONDS: failure is structural/contact driven, not bond rupture")

    # ---------- 整体滑移检查（A2 的失效模式） ----------
    q0 = read_particles(pfiles[0])
    print("\nrigid / slip check (displacement statistics vs undeformed):")
    rows = []
    for f in pfiles:
        st = int(f.stem.rsplit("-", 1)[-1])
        q = read_particles(f)
        d = q - p0
        rows.append((st, np.abs(d[:, 0]).max(), np.abs(d[:, 1]).max(), np.abs(d[:, 2]).max(),
                     d[:, 0].mean(), d[:, 2].mean()))
    for r in rows:
        print(f"  step {r[0]:6d}: |dx|max {r[1]*1000:7.3f} |dy|max {r[2]*1000:7.3f} |dz|max {r[3]*1000:7.3f} mm; "
              f"centroid shift x {r[4]*1000:+7.3f} z {r[5]*1000:+7.3f} mm")

    # ---------- 图 ----------
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    ax[0].plot(u * 1000, P / 1000, label="top plate")
    ax[0].plot(u * 1000, np.abs(bot[:, 2]) / 1000, ":", label="bottom plate")
    ax[0].axvline(upk * 1000, color="k", lw=0.6)
    ax[0].set_xlabel("plate displacement u (mm)"); ax[0].set_ylabel("P (kN)"); ax[0].legend()
    ax0b = ax[0].twinx()
    hs = np.array([[h[0], h[1]] for h in hist])
    ax0b.plot(np.interp(hs[:, 0], step, u) * 1000, hs[:, 1], "r.-", ms=3)
    ax0b.set_ylabel("broken bonds", color="r")
    th = np.linspace(0, 2 * np.pi, 240)
    for a_ in ax[1:]:
        a_.plot(D / 2 * 1000 * np.cos(th), D / 2 * 1000 * np.sin(th), "k-", lw=0.6)
        a_.axhline(D / 2 * 1000, color="0.6", lw=0.8, ls="--")
        a_.axhline(-D / 2 * 1000, color="0.6", lw=0.8, ls="--")
        a_.set_aspect("equal"); a_.set_xlabel("x - xc (mm)")
    if len(ks):
        ts = np.array([first_break[k] for k in ks])
        sc = ax[1].scatter((mid0[ks, 0] - cx) * 1000, (mid0[ks, 1] - cy) * 1000, c=ts, s=7, cmap="viridis")
        fig.colorbar(sc, ax=ax[1], label="break frame step")
        sel = ks[ts <= int(step[ip])]
        ax[2].scatter((mid0[sel, 0] - cx) * 1000, (mid0[sel, 1] - cy) * 1000, s=9, c="r")
        ax[2].set_title(f"broken up to peak (n={len(sel)})")
    ax[1].set_ylabel("y - yc (mm)")
    ax[1].set_title("all broken bonds, colour = break step")
    for a_ in ax:
        a_.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out / "rbts_diag.png", dpi=120)

    fig2, ax2 = plt.subplots(1, 2, figsize=(10, 4.2))
    if len(ks):
        ts = np.array([first_break[k] for k in ks])
        ax2[0].scatter((mid0[ks, 2] - p0[:, 2].mean()) * 1000, (mid0[ks, 1] - cy) * 1000, c=ts, s=7, cmap="viridis")
        ax2[0].set_xlabel("z - z_mean (mm)"); ax2[0].set_ylabel("y - yc (mm)")
        ax2[0].set_title("broken bonds, z-y projection (through thickness)")
        ax2[0].set_aspect("equal"); ax2[0].grid(alpha=0.25)
        ax2[1].hist(rho[ks] * 1000, bins=40)
        ax2[1].axvline(0.2 * D * 1000, color="r", lw=0.8, label="0.2 D (centre zone)")
        ax2[1].set_xlabel("distance from centre (mm)"); ax2[1].set_ylabel("broken bonds")
        ax2[1].legend(); ax2[1].set_title("break location radial histogram")
    fig2.tight_layout()
    fig2.savefig(out / "rbts_crack.png", dpi=120)
    print("png", out / "rbts_diag.png", out / "rbts_crack.png")

    return dict(stem=stem, u=u, P=P, Pf=Pf, upk=upk, ip=ip, D=D, t=t, s_std=s_std,
                widths=widths, nbroken=len(ks), hist=hist)


def main():
    res = [analyse(s) for s in sys.argv[1:]]
    if len(res) == 2:
        a, b = res
        sa = a["s_std"] * hondros(a["widths"][list(a["widths"])[-1]], a["D"])
        sb = b["s_std"] * hondros(b["widths"][list(b["widths"])[-1]], b["D"])
        print(f"\nrate check: sigma_t {sa/1e6:.3f} MPa (v=fast) vs {sb/1e6:.3f} MPa (v=slow) "
              f"-> difference {abs(sb-sa)/sa*100:.2f}%")
        print(f"Pf {a['Pf']/1000:.3f} vs {b['Pf']/1000:.3f} kN ({abs(b['Pf']-a['Pf'])/a['Pf']*100:.2f}%); "
              f"u_peak {a['upk']*1000:.4f} vs {b['upk']*1000:.4f} mm; broken {a['nbroken']} vs {b['nbroken']}")
        fig, ax = plt.subplots(figsize=(6, 4.4))
        for r in res:
            ax.plot(r["u"] / r["upk"], r["P"] / r["Pf"], label=r["stem"])
        ax.set_xlabel("u / u_peak"); ax.set_ylabel("P / Pf"); ax.legend(); ax.grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(ROOT / f"out-{b['stem']}" / "rbts_rate_compare.png", dpi=110)


if __name__ == "__main__":
    main()
