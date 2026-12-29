# 标定算例后处理：压板力–位移 → 应力–应变，峰值强度、弹性模量、断键数。
# 用法: python tools/post_dem_calib.py dem_calib_ucs_v025 [dem_calib_ucs_v0125 ...]
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = 0.0028
GAP = 2e-5


def monitor(out: Path, name: str):
    p = out / f"zMonitor-Node-{name}.csv"
    rows = list(csv.DictReader(p.open(encoding="utf-8"), skipinitialspace=True))
    return [(int(r["nhcstep"]), float(r["Uy(m)"]), float(r["Fy(N)"])) for r in rows if r.get("Fy(N)")]


def geometry(inp: Path):
    xs, ys, zs = [], [], []
    with inp.open(encoding="utf-8") as fh:
        on = False
        for line in fh:
            if line.startswith("*ParticleElement"):
                on = True
                continue
            if on:
                if line.startswith("*"):
                    break
                a = line.split(",")
                xs.append(float(a[0])); ys.append(float(a[1])); zs.append(float(a[2]))
    return (max(xs) - min(xs) + 2 * R, max(ys) - min(ys) + 2 * R, max(zs) - min(zs) + 2 * R, len(xs))


def broken(out: Path, stem: str):
    res = []
    files = sorted(out.glob(f"{stem}-dem-bonds-*.vtk"), key=lambda p: int(p.stem.rsplit("-", 1)[-1]))
    for f in files:
        lines = f.read_text(encoding="utf-8", errors="ignore").splitlines()
        i = next(k for k, s in enumerate(lines) if s.startswith("SCALARS broken"))
        n = int(lines[i - 1].split()[1])
        res.append((int(f.stem.rsplit("-", 1)[-1]), sum(int(s) for s in lines[i + 2:i + 2 + n]), n))
    return res


def analyse(stem: str):
    out = ROOT / f"out-{stem}"
    test = "ucs" if "_ucs_" in stem else "bts"
    W, H, T, n = geometry(ROOT / f"{stem}.inp")
    top = monitor(out, "plate_top")
    bot = {s: f for s, _, f in monitor(out, "plate_bot")}
    st, eps, sig, sigb = [], [], [], []
    for s, uy, fy in top:
        u = max(-uy - GAP, 0.0)
        if test == "ucs":
            k = 1.0 / (W * T)
        else:
            k = 2.0 / (math.pi * H * T)
        st.append(s); eps.append(u / H); sig.append(abs(fy) * k / 1e6)
        sigb.append(abs(bot.get(s, float("nan"))) * k / 1e6)
    ip = max(range(len(sig)), key=lambda i: sig[i])
    pk = sig[ip]
    lo = next(i for i in range(len(sig)) if sig[i] >= 0.2 * pk)
    hi = next(i for i in range(len(sig)) if sig[i] >= 0.5 * pk)
    E = (sig[hi] - sig[lo]) / (eps[hi] - eps[lo]) / 1e3 if hi > lo else float("nan")
    after = [i for i in range(ip, len(sig)) if sig[i] <= 0.5 * pk]
    br = broken(out, stem)
    label = "sigma_c" if test == "ucs" else "sigma_t"
    print(f"{stem}: particles {n} W {W:.4f} H {H:.4f} T {T:.4f}")
    print(f"  {label} peak {pk:.3f} MPa at step {st[ip]} strain {eps[ip]*100:.4f}% (bottom plate same step {sigb[ip]:.3f} MPa)")
    print(f"  E (20-50% peak secant, top plate) {E:.2f} GPa" if test == "ucs" else f"  peak load {pk*1e6*math.pi*H*T/2/1000:.2f} kN")
    print(f"  post-peak drop to 50%: {'step '+str(st[after[0]]) if after else 'not reached'}; last step {st[-1]} sigma {sig[-1]:.3f} MPa")
    for s, b, nb in br:
        print(f"  bonds step {s}: broken {b}/{nb}")
    return dict(stem=stem, test=test, eps=eps, sig=sig, sigb=sigb, pk=pk, br=br, st=st)


def main():
    res = [analyse(s) for s in sys.argv[1:]]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for r in res:
        ax[0].plot([e * 100 for e in r["eps"]], r["sig"], label=f"{r['stem']} top")
        ax[0].plot([e * 100 for e in r["eps"]], r["sigb"], ":", label=f"{r['stem']} bottom")
        ax[1].plot([b[0] for b in r["br"]], [b[1] for b in r["br"]], "o-", label=r["stem"])
    ax[0].set_xlabel("plate strain (%)"); ax[0].set_ylabel("stress (MPa)"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("step"); ax[1].set_ylabel("broken bonds"); ax[1].legend(fontsize=7)
    fig.tight_layout()
    png = ROOT / f"out-{res[0]['stem']}" / "calib_curve.png"
    fig.savefig(png, dpi=110)
    print("png", png)


if __name__ == "__main__":
    main()
