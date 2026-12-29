# -*- coding: utf-8 -*-
"""P0 read-only Monitor channel diagnostics for SENDB beta=0."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
MON = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版"
    r"\out-SENDB_beta0_channel_cal"
)
OUT = ROOT / "channel_diag_P0"
OUT.mkdir(exist_ok=True)


def load_mon(name: str):
    rows = []
    with (MON / name).open(encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            clean = {
                k.strip(): (v.strip() if isinstance(v, str) else v)
                for k, v in row.items()
            }
            rows.append(
                {
                    k: int(float(clean[k]))
                    if k in ("nhcstep", "ncmstep")
                    else float(clean[k])
                    for k in clean
                }
            )
    return rows


def load_zmhis():
    p = MON / "zmhis.csv"
    if not p.is_file():
        return []
    rows = []
    with p.open(encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            clean = {
                k.strip(): (v.strip() if isinstance(v, str) else v)
                for k, v in row.items()
            }
            rows.append({k: float(clean[k]) for k in clean})
    return rows


L = load_mon("zMonitor-Node-load_head.csv")
A = load_mon("zMonitor-Node-support_L.csv")
B = load_mon("zMonitor-Node-support_R.csv")
Z = load_zmhis()
n = len(L)
assert n == len(A) == len(B)

t = [r["t_mech(s)"] for r in L]
step = [r["nhcstep"] for r in L]
uy = [r["Uy(m)"] for r in L]
vy = [r["Vy(m/s)"] for r in L]
fl = [r["Fy(N)"] for r in L]
fL = [r["Fy(N)"] for r in A]
fR = [r["Fy(N)"] for r in B]
fsum = [a + b for a, b in zip(fL, fR)]
bal = [a + b for a, b in zip(fl, fsum)]  # load + supports
ratio = [abs(a) / abs(b) if abs(b) > 1e-30 else float("nan") for a, b in zip(fl, fsum)]
eta = [
    abs(b) / max(abs(a), abs(s), 1e-30) for a, s, b in zip(fl, fsum, bal)
]
dLR = [a - b for a, b in zip(fL, fR)]
wy = [r["Wy(J)"] for r in L]


def seg_stats(i0, i1, label):
    sl = slice(i0, i1)
    def mean(xs):
        xs = xs[sl]
        return sum(xs) / len(xs)

    lines = [
        f"[{label}] samples {i0}:{i1} (n={i1 - i0})",
        f"  step [{step[i0]},{step[i1 - 1]}]  t [{t[i0]:.6e},{t[i1 - 1]:.6e}] s",
        f"  Uy [{uy[i0]:.6e},{uy[i1 - 1]:.6e}] m",
        f"  Fy_load mean/end {mean(fl):.4e}/{fl[i1 - 1]:.4e} N",
        f"  Fy_supL mean/end {mean(fL):.4e}/{fL[i1 - 1]:.4e} N",
        f"  Fy_supR mean/end {mean(fR):.4e}/{fR[i1 - 1]:.4e} N",
        f"  Fy_sup_sum mean/end {mean(fsum):.4e}/{fsum[i1 - 1]:.4e} N",
        f"  bal=load+sum mean/end {mean(bal):.4e}/{bal[i1 - 1]:.4e} N",
        f"  |load|/|sum| mean/min/max {mean(ratio):.4f}/{min(ratio[sl]):.4f}/{max(ratio[sl]):.4f}",
        f"  eta mean/min/max {mean(eta):.4f}/{min(eta[sl]):.4f}/{max(eta[sl]):.4f}",
        f"  |FyL-FyR| mean {mean([abs(x) for x in dLR]):.4e} N",
    ]
    return "\n".join(lines)


# transition: first index where ratio stays above 0.9 for 50 consecutive samples
win = 50
trans = None
for i in range(0, n - win):
    if all(ratio[j] >= 0.9 for j in range(i, i + win)):
        trans = i
        break

# first index ratio crosses 0.8 / 1.0
cross08 = next((i for i, r in enumerate(ratio) if r >= 0.8), None)
cross10 = next((i for i, r in enumerate(ratio) if r >= 1.0), None)

i_init_end = min(50, n)  # first ~50 samples (~5000 steps)
i_mid0, i_mid1 = n // 3, 2 * n // 3
i_last0 = int(0.8 * n)

text = []
text.append("SENDB beta=0 Monitor channel P0-A time-series diagnosis")
text.append(f"samples={n} step_end={step[-1]} t_end={t[-1]:.6e}s Uy_end={uy[-1]:.6e}m")
text.append(f"Wy_all_zero={all(abs(x) < 1e-30 for x in wy)}")
text.append("")
text.append("=== INSTANT (end state) ===")
text.append(
    f"Fy_load={fl[-1]:.6e} Fy_L={fL[-1]:.6e} Fy_R={fR[-1]:.6e} "
    f"sum={fsum[-1]:.6e} bal={bal[-1]:.6e} ratio={ratio[-1]:.4f} eta={eta[-1]:.4f}"
)
text.append("")
text.append("=== SEGMENT MEANS ===")
text.append(seg_stats(0, i_init_end, "INITIAL ~first 50 samples"))
text.append(seg_stats(i_mid0, i_mid1, "MIDDLE third"))
text.append(seg_stats(i_last0, n, "LAST 20%"))
text.append("")
text.append("=== RATIO TRANSITION ===")
text.append(f"first ratio>=0.8 at sample {cross08} step={step[cross08] if cross08 is not None else None} t={t[cross08] if cross08 is not None else None} Uy={uy[cross08] if cross08 is not None else None}")
text.append(f"first ratio>=1.0 at sample {cross10} step={step[cross10] if cross10 is not None else None} t={t[cross10] if cross10 is not None else None} Uy={uy[cross10] if cross10 is not None else None}")
text.append(f"first 50-sample window with all ratio>=0.9 starts sample {trans} step={step[trans] if trans is not None else None} t={t[trans] if trans is not None else None}")
if trans is not None:
    text.append(
        f"  at transition: ratio={ratio[trans]:.4f} Fy_load={fl[trans]:.4e} "
        f"sum={fsum[trans]:.4e} bal={bal[trans]:.4e}"
    )
# last-20% stability: std of ratio
import statistics

r_last = ratio[i_last0:]
text.append(
    f"last20% ratio stdev={statistics.pstdev(r_last):.4f} "
    f"(mean={statistics.fmean(r_last):.4f})"
)
text.append(
    f"last20% eta stdev={statistics.pstdev(eta[i_last0:]):.4f} "
    f"(mean={statistics.fmean(eta[i_last0:]):.4f})"
)

# zmhis if present
if Z:
    zk = list(Z[0].keys())
    text.append("")
    text.append(f"=== zmhis keys === {zk}")
    text.append(f"zmhis rows={len(Z)}")

(OUT / "P0A_timeseries_stats.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
print("\n".join(text))

# plots
fig, axs = plt.subplots(4, 1, figsize=(10, 12), sharex=True)
axs[0].plot(t, fl, label="F_load_monitor")
axs[0].plot(t, fL, label="F_supL_monitor")
axs[0].plot(t, fR, label="F_supR_monitor")
axs[0].plot(t, fsum, label="F_sup_sum", linestyle="--")
axs[0].set_ylabel("Fy (N)")
axs[0].legend(loc="best", fontsize=8)
axs[0].set_title("SENDB beta=0 Monitor Fy channels")
axs[0].grid(True, alpha=0.3)

axs[1].plot(t, dLR, color="C3")
axs[1].set_ylabel("Fy_L - Fy_R (N)")
axs[1].set_title("Left-right support force difference")
axs[1].grid(True, alpha=0.3)

axs[2].plot(t, ratio, color="C4")
axs[2].axhline(1.0, color="k", lw=0.8)
axs[2].axhline(0.5, color="k", lw=0.8, ls=":")
if trans is not None:
    axs[2].axvline(t[trans], color="r", lw=0.8, ls="--", label="ratio>=0.9 window")
    axs[2].legend(fontsize=8)
axs[2].set_ylabel("|F_load|/|F_sup_sum|")
axs[2].set_title("Absolute force ratio")
axs[2].grid(True, alpha=0.3)

axs[3].plot(t, bal, label="residual load+sum")
axs[3].plot(t, eta, label="eta normalized")
axs[3].set_ylabel("N / -")
axs[3].set_xlabel("t_mech (s)")
axs[3].set_title("Force residual and normalized residual eta")
axs[3].legend(fontsize=8)
axs[3].grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig(OUT / "P0A_Fy_channels.png", dpi=140)
plt.close(fig)

fig2, ax = plt.subplots(figsize=(8, 3))
ax.plot(t, uy)
ax.set_xlabel("t_mech (s)")
ax.set_ylabel("Uy_load (m)")
ax.set_title("Load-head displacement")
ax.grid(True, alpha=0.3)
fig2.tight_layout()
fig2.savefig(OUT / "P0A_Uy.png", dpi=140)
plt.close(fig2)

print("FIGS", OUT / "P0A_Fy_channels.png", OUT / "P0A_Uy.png")
