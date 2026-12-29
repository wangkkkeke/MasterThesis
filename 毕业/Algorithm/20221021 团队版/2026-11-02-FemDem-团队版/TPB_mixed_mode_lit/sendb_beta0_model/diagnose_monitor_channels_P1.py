# -*- coding: utf-8 -*-
"""P1 read-only energy/force timing + key-step dump for SENDB beta=0.
No INP/src edits; no rerun; uses existing out-SENDB_beta0_channel_cal only.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
MON = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版"
    r"\out-SENDB_beta0_channel_cal"
)
OUT = ROOT / "channel_diag_P0"
OUT.mkdir(exist_ok=True)

FOCUS_MAX = 130000
KEY_STEPS = (100200, 112300, 122700)
WIN = 3  # neighbors each side (sample index)


def load_csv(path: Path):
    rows = []
    with path.open(encoding="utf-8", errors="replace") as f:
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


def stage_stats(name, mask, arrs, keys):
    lines = [f"--- stage {name} n={int(mask.sum())} ---"]
    if mask.sum() == 0:
        lines.append("  (empty)")
        return lines
    for k in keys:
        a = arrs[k][mask]
        lines.append(
            f"  {k}: mean={a.mean():.6e} end={a[-1]:.6e} "
            f"min={a.min():.6e} max={a.max():.6e} std={a.std():.6e}"
        )
    return lines


L = load_csv(MON / "zMonitor-Node-load_head.csv")
A = load_csv(MON / "zMonitor-Node-support_L.csv")
B = load_csv(MON / "zMonitor-Node-support_R.csv")
Z = load_csv(MON / "zmhis.csv")

step = np.array([r["nhcstep"] for r in L], dtype=int)
t = np.array([r["t(s)"] if "t(s)" in L[0] else r.get("t_mech(s)", 0.0) for r in L], dtype=float)
# monitor time key: probe actual keys
keys_L = list(L[0].keys())
t_key = "t(s)" if "t(s)" in keys_L else ("t_mech(s)" if "t_mech(s)" in keys_L else None)
if t_key is None:
    # fall back: try any key starting with t
    for k in keys_L:
        if k.lower().startswith("t"):
            t_key = k
            break
t = np.array([r[t_key] for r in L], dtype=float)

uy = np.array([r["Uy(m)"] for r in L], dtype=float)
vy = np.array([r["Vy(m/s)"] for r in L], dtype=float)
fl = np.array([r["Fy(N)"] for r in L], dtype=float)
fL = np.array([r["Fy(N)"] for r in A], dtype=float)
fR = np.array([r["Fy(N)"] for r in B], dtype=float)
fsum = fL + fR
ratio = np.abs(fl) / np.maximum(np.abs(fsum), 1e-30)
eta = np.abs(fl + fsum) / np.maximum(np.maximum(np.abs(fl), np.abs(fsum)), 1e-30)
dLR = fL - fR
wy = np.array([r["Wy(J)"] for r in L], dtype=float)

# align zmhis by nhcstep
z_by = {r["nhcstep"]: r for r in Z}
ek = np.full(len(step), np.nan)
es = np.full(len(step), np.nan)
eg = np.full(len(step), np.nan)
edamp = np.full(len(step), np.nan)
ecn = np.full(len(step), np.nan)
ect = np.full(len(step), np.nan)
edamp_cn = np.full(len(step), np.nan)
edamp_ct = np.full(len(step), np.nan)
e_tot = np.full(len(step), np.nan)
for i, s in enumerate(step):
    r = z_by.get(int(s))
    if r is None:
        continue
    ek[i] = r["Ek(J)"]
    es[i] = r["Es(J)"]
    eg[i] = r["Eg(J)"]
    edamp[i] = r["Edamp(J)"]
    ecn[i] = r["Ecn(J)"]
    ect[i] = r["Ect(J)"]
    edamp_cn[i] = r["Edamp_cn(J)"]
    edamp_ct[i] = r["Edamp_ct(J)"]
    e_tot[i] = r["E(J)"]

arrs = {
    "step": step.astype(float),
    "t": t,
    "Uy": uy,
    "Vy": vy,
    "Fy_load": fl,
    "Fy_supL": fL,
    "Fy_supR": fR,
    "Fy_sup_sum": fsum,
    "ratio": ratio,
    "eta": eta,
    "dLR": dLR,
    "Wy": wy,
    "Ek": ek,
    "Es": es,
    "Eg": eg,
    "Edamp": edamp,
    "Ecn": ecn,
    "Ect": ect,
    "Edamp_cn": edamp_cn,
    "Edamp_ct": edamp_ct,
    "E": e_tot,
}

focus = step <= FOCUS_MAX
# stages within focus
s1 = focus & (step <= 5000)
s2 = focus & (step > 5000) & (step <= 100200)
s3 = focus & (step > 100200) & (step <= 112300)
s4 = focus & (step > 112300) & (step <= 122700)
s5 = focus & (step > 122700)

stat_keys = [
    "Fy_load",
    "Fy_supL",
    "Fy_supR",
    "Fy_sup_sum",
    "ratio",
    "eta",
    "dLR",
    "Uy",
    "Vy",
    "Ek",
    "Es",
    "Edamp",
    "Ecn",
    "Ect",
    "Eg",
    "E",
    "Wy",
]

lines = []
lines.append("SENDB beta0 P1 energy/force timing (read-only)")
lines.append(f"monitor_keys={keys_L}")
lines.append(f"t_key={t_key}")
lines.append(f"n={len(step)} focus_max_step={FOCUS_MAX} n_focus={int(focus.sum())}")
lines.append(f"zmhis_aligned={int(np.isfinite(ek).sum())}/{len(step)}")
lines.append(f"Wy_all_zero={bool(np.all(np.abs(wy) < 1e-30))}")
lines.append("")

for name, m in [
    ("1_step<=5000", s1),
    ("2_5k_to_100200", s2),
    ("3_100200_to_112300", s3),
    ("4_112300_to_122700", s4),
    ("5_122700_to_130000", s5),
    ("focus_1_to_130000", focus),
]:
    lines.extend(stage_stats(name, m, arrs, stat_keys))
    lines.append("")

# key-step neighborhoods
idx_by = {int(s): i for i, s in enumerate(step)}
lines.append("=== key-step neighborhoods ===")
for ks in KEY_STEPS:
    if ks not in idx_by:
        # nearest
        i = int(np.argmin(np.abs(step - ks)))
        lines.append(f"exact step {ks} missing; nearest={int(step[i])}")
    else:
        i = idx_by[ks]
    lo = max(0, i - WIN)
    hi = min(len(step), i + WIN + 1)
    lines.append(f"-- around step {ks} (idx {i}, rows {lo}:{hi}) --")
    for j in range(lo, hi):
        lines.append(
            f"  step={int(step[j])} t={t[j]:.6e} Uy={uy[j]:.6e} Vy={vy[j]:.6e} "
            f"Fl={fl[j]:.6e} FL={fL[j]:.6e} FR={fR[j]:.6e} sum={fsum[j]:.6e} "
            f"ratio={ratio[j]:.6f} eta={eta[j]:.6f} dLR={dLR[j]:.6e} "
            f"Ek={ek[j]:.6e} Es={es[j]:.6e} Edamp={edamp[j]:.6e} "
            f"Ecn={ecn[j]:.6e} Ect={ect[j]:.6e} E={e_tot[j]:.6e} Wy={wy[j]:.6e}"
        )
    lines.append("")

# dLR spikes in focus: top absolute differences
abs_d = np.abs(dLR)
focus_idx = np.where(focus)[0]
# top 15 by |dLR|
order = focus_idx[np.argsort(-abs_d[focus_idx])]
lines.append("=== top |FyL-FyR| spikes within step<=130000 ===")
shown = 0
for i in order:
    if shown >= 20:
        break
    # skip near-duplicates within 500 steps of a previously listed spike
    if shown > 0:
        pass
    lines.append(
        f"  rank{shown+1}: step={int(step[i])} t={t[i]:.6e} dLR={dLR[i]:.6e} "
        f"FL={fL[i]:.6e} FR={fR[i]:.6e} Fl={fl[i]:.6e} ratio={ratio[i]:.6f} "
        f"Ek={ek[i]:.6e} Es={es[i]:.6e} Ecn={ecn[i]:.6e}"
    )
    shown += 1
lines.append("")

# correlation / co-variation during ratio climb
climb = focus & (step >= 5000) & (step <= 130000)
lines.append("=== during ratio climb (5k-130k) covariation (Pearson) ===")
if climb.sum() > 5:
    r = ratio[climb]
    for k in ["Ek", "Es", "Edamp", "Ecn", "Ect", "E", "Uy", "abs_dLR"]:
        if k == "abs_dLR":
            x = abs_d[climb]
        else:
            x = arrs[k][climb]
        m = np.isfinite(x) & np.isfinite(r)
        if m.sum() < 5 or np.std(x[m]) < 1e-30 or np.std(r[m]) < 1e-30:
            lines.append(f"  corr(ratio,{k})=n/a")
        else:
            c = np.corrcoef(r[m], x[m])[0, 1]
            lines.append(f"  corr(ratio,{k})={c:.6f}")
lines.append("")

# energy change across ratio milestones
def nearest_row(s0):
    i = int(np.argmin(np.abs(step - s0)))
    return i


lines.append("=== energy at milestones ===")
for s0 in [1, 5000, 100200, 112300, 122700, 130000, 300000]:
    i = nearest_row(s0)
    lines.append(
        f"  step~{s0}->actual {int(step[i])}: ratio={ratio[i]:.4f} "
        f"Ek={ek[i]:.4e} Es={es[i]:.4e} Edamp={edamp[i]:.4e} "
        f"Ecn={ecn[i]:.4e} Ect={ect[i]:.4e} E={e_tot[i]:.4e}"
    )

stat_path = OUT / "P1_energy_force_stats.txt"
stat_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
print("STATS", stat_path)

# plot: focus window energy + force
fig, axs = plt.subplots(4, 1, figsize=(10, 11), sharex=True)
m = focus
axs[0].plot(step[m], fl[m], label="F_load", lw=0.8)
axs[0].plot(step[m], fL[m], label="F_supL", lw=0.8)
axs[0].plot(step[m], fR[m], label="F_supR", lw=0.8)
axs[0].plot(step[m], fsum[m], label="F_sup_sum", lw=0.8, ls="--")
axs[0].set_ylabel("Fy (N)")
axs[0].legend(loc="best", fontsize=8)
axs[0].set_title("SENDB beta=0: force & energy (step 1-130000)")
for s0 in KEY_STEPS:
    axs[0].axvline(s0, color="0.5", ls=":", lw=0.8)

axs[1].plot(step[m], ratio[m], label="|Fl|/|sum|", color="C3", lw=0.9)
axs[1].plot(step[m], eta[m], label="eta", color="C4", lw=0.7, alpha=0.8)
axs[1].set_ylabel("ratio / eta")
axs[1].legend(loc="best", fontsize=8)
for s0 in KEY_STEPS:
    axs[1].axvline(s0, color="0.5", ls=":", lw=0.8)

axs[2].plot(step[m], ek[m], label="Ek", lw=0.8)
axs[2].plot(step[m], es[m], label="Es", lw=0.8)
axs[2].plot(step[m], edamp[m], label="Edamp", lw=0.8)
axs[2].plot(step[m], ecn[m], label="Ecn", lw=0.8)
axs[2].plot(step[m], ect[m], label="Ect", lw=0.7, alpha=0.8)
axs[2].set_ylabel("Energy (J)")
axs[2].legend(loc="best", fontsize=8)
for s0 in KEY_STEPS:
    axs[2].axvline(s0, color="0.5", ls=":", lw=0.8)

axs[3].plot(step[m], uy[m], label="Uy", lw=0.8)
axs[3].plot(step[m], vy[m], label="Vy", lw=0.8)
axs[3].set_ylabel("Uy / Vy")
axs[3].set_xlabel("nhcstep")
axs[3].legend(loc="best", fontsize=8)
for s0 in KEY_STEPS:
    axs[3].axvline(s0, color="0.5", ls=":", lw=0.8)

fig.tight_layout()
fig_path = OUT / "P1_energy_force_timing.png"
fig.savefig(fig_path, dpi=140)
print("FIG", fig_path)

# secondary: dLR spikes + Ecn zoom
fig2, axs2 = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
axs2[0].plot(step[m], dLR[m], lw=0.7, color="C2")
axs2[0].set_ylabel("FyL - FyR (N)")
axs2[0].set_title("support force difference & contact-named energy (names unverified)")
for s0 in KEY_STEPS:
    axs2[0].axvline(s0, color="0.5", ls=":", lw=0.8)
axs2[1].plot(step[m], ecn[m], label="Ecn", lw=0.8)
axs2[1].plot(step[m], ect[m], label="Ect", lw=0.8)
axs2[1].plot(step[m], edamp_cn[m], label="Edamp_cn", lw=0.7)
axs2[1].plot(step[m], edamp_ct[m], label="Edamp_ct", lw=0.7)
axs2[1].set_ylabel("E* (J)")
axs2[1].set_xlabel("nhcstep")
axs2[1].legend(loc="best", fontsize=8)
fig2.tight_layout()
fig2_path = OUT / "P1_dLR_and_Ecn.png"
fig2.savefig(fig2_path, dpi=140)
print("FIG2", fig2_path)
