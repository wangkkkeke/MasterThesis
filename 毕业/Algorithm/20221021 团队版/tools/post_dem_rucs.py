# 随机排布单轴压缩后处理：sigma-epsilon、E、nu、峰值与峰后、断键演化、变形是否局部化。
# 用法: python tools/post_dem_rucs.py dem_rucs_v025 [dem_rucs_v0125]
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from post_dem_bts import read_inp, read_particles, read_bonds, monitor  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
GAP = 2e-5
V_LOAD = 0.025  # 压板加载速度 m/s，用于准静态判据归一


def read_dt(stem):
    """从 inp 的 *TimeStepSize 行取物理 dt（第 8 列，index 7）。
    注意 console 的 time: 是墙钟耗时，不是物理时间，不能用来推 dt。"""
    L = (ROOT / f"{stem}.inp").read_text(encoding="utf-8", errors="ignore").splitlines()
    for i, s in enumerate(L):
        if s.strip().startswith("*TimeStepSize"):
            return float(L[i + 1].split(",")[7])
    return float("nan")


def read_scalar(path, name, npts):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    k = next(i for i, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
    return np.array([float(v) for v in txt[k + 2:k + 2 + npts]])


def analyse(stem):
    out = ROOT / f"out-{stem}"
    p0 = read_inp(stem)
    H = p0[:, 1].max() - p0[:, 1].min() + 2 * R
    A = (p0[:, 0].max() - p0[:, 0].min() + 2 * R) * (p0[:, 2].max() - p0[:, 2].min() + 2 * R)
    print(f"== {stem}")
    print(f"N={len(p0)}  H {H*1000:.2f} mm  A {A*1e4:.2f} cm2  H/d_particle {H/(2*R):.1f}  "
          f"solid fraction {len(p0)*4/3*np.pi*R**3/(A*H):.3f}")

    top = monitor(stem, "plate_top"); bot = monitor(stem, "plate_bot")
    step, uy, P = top[:, 0], top[:, 1], np.abs(top[:, 2])
    u = np.maximum(-uy - GAP, 0.0)
    sig = P / A
    eps = u / H
    ip = int(np.argmax(sig)); sc = sig[ip]
    after = np.where((np.arange(len(sig)) > ip) & (sig < 0.5 * sc))[0]
    print(f"plate match: max |Ftop-Fbot| {np.abs(P-np.abs(bot[:,2])).max()/1000:.4f} kN")
    print(f"sigma_c {sc/1e6:.3f} MPa at step {int(step[ip])} (eps {eps[ip]*100:.3f}%, u {u[ip]*1000:.4f} mm)")
    print(f"post-peak: sigma<0.5 sigma_c at step {int(step[after[0]]) if len(after) else 'NOT REACHED'}; "
          f"final {sig[-1]/1e6:.3f} MPa ({sig[-1]/sc*100:.0f}% of peak)")

    lo, hi = 0.2 * sc, 0.7 * sc
    m = (sig >= lo) & (sig <= hi)
    E = np.polyfit(eps[m], sig[m], 1)[0] if m.sum() > 5 else float("nan")
    print(f"E (fit over 20-70% peak, n={m.sum()}): {E/1e9:.4f} GPa; secant at 50% peak "
          f"{(sig[np.argmax(sig>=0.5*sc)]/eps[np.argmax(sig>=0.5*sc)]/1e9 if (sig>=0.5*sc).any() else float('nan')):.4f} GPa")

    # 侧向应变 -> nu
    pfiles = sorted(out.glob(f"{stem}-dem-particles-*.vtk"), key=lambda f: int(f.stem.rsplit("-", 1)[-1]))
    rows = []
    for f in pfiles:
        st = int(f.stem.rsplit("-", 1)[-1])
        q = read_particles(f)
        ex = (q[:, 0].max() - q[:, 0].min()) / (p0[:, 0].max() - p0[:, 0].min()) - 1
        ez = (q[:, 2].max() - q[:, 2].min()) / (p0[:, 2].max() - p0[:, 2].min()) - 1
        ey = -(q[:, 1].max() - q[:, 1].min()) / (p0[:, 1].max() - p0[:, 1].min()) + 1
        rows.append((st, ex, ez, ey))
    print("\n step | eps_x | eps_z | eps_y (from bounding box) | nu = -(ex+ez)/2/ey")
    for st, ex, ez, ey in rows[:: max(1, len(rows) // 12)]:
        nu = -(ex + ez) / 2 / ey if abs(ey) > 1e-7 else float("nan")
        print(f"{st:6d} | {ex*100:+7.3f}% | {ez*100:+7.3f}% | {ey*100:+7.3f}% | {nu:+.3f}")

    # 断键
    bfiles = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda f: int(f.stem.rsplit("-", 1)[-1]))
    hist = []
    for f in bfiles:
        st = int(f.stem.rsplit("-", 1)[-1])
        a, b, br = read_bonds(f)
        hist.append((st, int(br.sum()), len(br)))
    print("\nbroken vs step:", ", ".join(f"{s}:{k}" for s, k, _ in hist if k) or "NONE")
    print(f"bond count constant: {len(set(h[2] for h in hist)) == 1} ({hist[-1][2]})")

    # 破碎颗粒：末帧 bonds 端点匹配到同帧 particles
    if bfiles:
        bf = bfiles[-1]
        st_b = bf.stem.rsplit("-", 1)[-1]
        qf = read_particles(out / f"{stem}-dem-particles-{st_b}.vtk")
        a_, b_, br = read_bonds(bf)
        tree = cKDTree(qf)
        ia = tree.query(a_)[1]; ib = tree.query(b_)[1]
        nbond = np.zeros(len(qf), int); nbrk = np.zeros(len(qf), int)
        np.add.at(nbond, ia, 1); np.add.at(nbond, ib, 1)
        np.add.at(nbrk, ia, br); np.add.at(nbrk, ib, br)
        has = nbond > 0
        frac = np.where(has, nbrk / np.maximum(nbond, 1), 0.0)
        print(f"\nbroken particles @step {st_b}: fully debonded {int((has & (frac >= 1.0)).sum())}/{len(qf)}, "
              f">=50% bonds broken {int((frac >= 0.5).sum())}, >=25% {int((frac >= 0.25).sum())}")
        print(f"  mean broken fraction {frac[has].mean()*100:.2f}%, max {frac.max()*100:.1f}%, "
              f"bonds per particle mean {nbond[has].mean():.1f}")

    # 准静态判据：质心速度 V_CM 与非仿射速度 V_rel,rms（与加载速度比）
    dt = read_dt(stem)
    if len(pfiles) >= 2 and dt == dt:
        print(f"\nquasi-static check (dt={dt:.4g} s, v_load={V_LOAD} m/s):")
        print("  step span |      V_CM(m/s) | V_rel,rms(m/s) | V_CM/v_load | V_rel/v_load")
        picks = np.linspace(0, len(pfiles) - 2, 8).astype(int)
        for i in picks:
            s1 = int(pfiles[i].stem.rsplit("-", 1)[-1])
            s2 = int(pfiles[i + 1].stem.rsplit("-", 1)[-1])
            q1 = read_particles(pfiles[i]); q2 = read_particles(pfiles[i + 1])
            if q2.shape != q1.shape:
                continue
            dtn = (s2 - s1) * dt
            v = (q2 - q1) / dtn
            vcm = v.mean(axis=0)
            X = q1 - q1.mean(axis=0)
            A_ = np.hstack([X, np.ones((len(X), 1))])
            G = np.linalg.lstsq(A_, v, rcond=None)[0]
            vfit = X @ G[:3] + G[3]
            vrel = np.sqrt(((v - vfit) ** 2).sum(axis=1).mean())
            print(f"  {s1:6d}-{s2:6d} | {np.linalg.norm(vcm):13.4e} | {vrel:14.4e} | "
                  f"{np.linalg.norm(vcm)/V_LOAD:11.4f} | {vrel/V_LOAD:11.4f}")

    # 变形是否局部化：沿 y 分层
    q = read_particles(pfiles[-1])
    yr = p0[:, 1] - p0[:, 1].min()
    bins = np.linspace(0, p0[:, 1].max() - p0[:, 1].min(), 11)
    print("\nlocal strain per layer at last frame (uniform = no shear band):")
    prev = None
    for i in range(10):
        m = (yr >= bins[i]) & (yr < bins[i + 1])
        if not m.sum():
            continue
        dy = (q[m, 1] - p0[m, 1]).mean()
        if prev is not None:
            # prev/dy 单位是 m，层厚也必须用 m（bins[1]），否则会差 1000 倍
            print(f"  y {bins[i]*1000:5.1f}-{bins[i+1]*1000:5.1f} mm n={m.sum():4d}  "
                  f"local strain {(prev-dy)/bins[1]*100:+.3f}%")
        prev = dy

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    ax[0].plot(eps * 100, sig / 1e6)
    ax[0].axvline(eps[ip] * 100, color="k", lw=0.6)
    ax[0].set_xlabel("axial strain (%)"); ax[0].set_ylabel("axial stress (MPa)")
    ax0b = ax[0].twinx()
    hs = np.array([[h[0], h[1]] for h in hist])
    ax0b.plot(np.interp(hs[:, 0], step, eps) * 100, hs[:, 1], "r.-", ms=3)
    ax0b.set_ylabel("broken bonds", color="r")
    st_ = [r[0] for r in rows]
    ax[1].plot(st_, [r[3] * 100 for r in rows], label="eps_y")
    ax[1].plot(st_, [r[1] * 100 for r in rows], label="eps_x")
    ax[1].plot(st_, [r[2] * 100 for r in rows], label="eps_z")
    ax[1].set_xlabel("step"); ax[1].set_ylabel("strain (%)"); ax[1].legend(fontsize=8)
    ax[1].set_title("bounding-box strains")
    ax[2].plot(eps * 100, sig / 1e6, lw=1.0)
    ax[2].set_xlim(0, min(1.5, eps.max() * 100)); ax[2].set_xlabel("axial strain (%)")
    ax[2].set_ylabel("axial stress (MPa)"); ax[2].set_title("early part")
    for a_ in ax:
        a_.grid(alpha=0.3)
    fig.tight_layout()
    png = out / "rucs_diag.png"
    fig.savefig(png, dpi=120)
    print("png", png)
    return dict(stem=stem, sc=sc, eps=eps, sig=sig, ip=ip, E=E, H=H, A=A, hist=hist)


def main():
    res = [analyse(s) for s in sys.argv[1:]]
    if len(res) == 2:
        a, b = res
        print(f"\nrate check: sigma_c {a['sc']/1e6:.3f} vs {b['sc']/1e6:.3f} MPa "
              f"({abs(b['sc']-a['sc'])/a['sc']*100:.2f}%); E {a['E']/1e9:.3f} vs {b['E']/1e9:.3f} GPa")
        fig, ax = plt.subplots(figsize=(6, 4.4))
        for r in res:
            ax.plot(r["eps"] * 100, r["sig"] / 1e6, label=r["stem"])
        ax.set_xlabel("axial strain (%)"); ax.set_ylabel("axial stress (MPa)"); ax.legend(); ax.grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(ROOT / f"out-{b['stem']}" / "rucs_rate_compare.png", dpi=110)


if __name__ == "__main__":
    main()
