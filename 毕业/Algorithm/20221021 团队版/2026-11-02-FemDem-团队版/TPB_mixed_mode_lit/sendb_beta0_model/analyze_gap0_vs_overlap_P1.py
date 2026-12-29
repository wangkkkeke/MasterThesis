# -*- coding: utf-8 -*-
"""P1: compare SENDB gap=0 vs overlap=-0.2mm channel-cal Monitor Fy."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
OV = BASE / "out-SENDB_beta0_channel_cal"
G0 = BASE / "out-SENDB_beta0_channel_cal_gap0"
OUT = ROOT / "channel_diag_P0"
OUT.mkdir(exist_ok=True)


def load(mon: Path, name: str):
    rows = []
    with (mon / name).open(encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            clean = {k.strip(): v.strip() for k, v in row.items()}
            rows.append(
                {
                    k: int(float(clean[k]))
                    if k in ("nhcstep", "ncmstep")
                    else float(clean[k])
                    for k in clean
                }
            )
    return rows


def pack(mon: Path):
    L = load(mon, "zMonitor-Node-load_head.csv")
    A = load(mon, "zMonitor-Node-support_L.csv")
    B = load(mon, "zMonitor-Node-support_R.csv")
    step = np.array([r["nhcstep"] for r in L], int)
    return {
        "step": step,
        "t": np.array([r["t_mech(s)"] for r in L]),
        "uy": np.array([r["Uy(m)"] for r in L]),
        "fl": np.array([r["Fy(N)"] for r in L]),
        "fL": np.array([r["Fy(N)"] for r in A]),
        "fR": np.array([r["Fy(N)"] for r in B]),
    }


def ratio(d):
    s = d["fL"] + d["fR"]
    return np.abs(d["fl"]) / np.maximum(np.abs(s), 1e-30)


def eta(d):
    s = d["fL"] + d["fR"]
    return np.abs(d["fl"] + s) / np.maximum(
        np.maximum(np.abs(d["fl"]), np.abs(s)), 1e-30
    )


def first_abs_above(arr, thr, step):
    for i, v in enumerate(arr):
        if abs(v) >= thr:
            return int(step[i]), float(v), i
    return None, None, None


def seg(d, r, i0, i1, name, lines):
    sl = slice(i0, i1)
    lines.append(
        f"  [{name}] n={i1-i0} step[{int(d['step'][i0])},{int(d['step'][i1-1])}] "
        f"|Fl|mean={np.mean(np.abs(d['fl'][sl])):.4e} "
        f"|FL|mean={np.mean(np.abs(d['fL'][sl])):.4e} "
        f"|FR|mean={np.mean(np.abs(d['fR'][sl])):.4e} "
        f"ratio mean/min/max={r[sl].mean():.4f}/{r[sl].min():.4f}/{r[sl].max():.4f} "
        f"eta mean={eta(d)[sl].mean():.4f}"
    )


def main():
    ov = pack(OV)
    g0 = pack(G0)
    ro, rg = ratio(ov), ratio(g0)
    lines = []
    lines.append("P1 SENDB gap0 vs overlap=-0.2mm")
    lines.append(f"overlap n={len(ov['step'])} gap0 n={len(g0['step'])}")
    lines.append(f"gap0 t_end={g0['t'][-1]:.6e} Uy_end={g0['uy'][-1]:.6e}")

    # contact onset proxies
    for thr in (10.0, 100.0, 1000.0):
        s, v, i = first_abs_above(g0["fl"], thr, g0["step"])
        lines.append(f"gap0 first |Fl|>={thr}: step={s} Fy={v}")
        s2, v2, _ = first_abs_above(ov["fl"], thr, ov["step"])
        lines.append(f"overlap first |Fl|>={thr}: step={s2} Fy={v2}")

    lines.append("--- early first50 ---")
    seg(ov, ro, 0, min(50, len(ov["step"])), "overlap", lines)
    seg(g0, rg, 0, min(50, len(g0["step"])), "gap0", lines)

    # window 100k-130k
    def win(d, r, a, b, name):
        m = (d["step"] >= a) & (d["step"] <= b)
        if m.sum() == 0:
            lines.append(f"  [{name} {a}-{b}] empty")
            return
        idx = np.where(m)[0]
        seg(d, r, int(idx[0]), int(idx[-1]) + 1, f"{name} {a}-{b}", lines)

    lines.append("--- step 100k-130k ---")
    win(ov, ro, 100000, 130000, "overlap")
    win(g0, rg, 100000, 130000, "gap0")

    lines.append("--- last 20% ---")
    io = int(0.8 * len(ov["step"]))
    ig = int(0.8 * len(g0["step"]))
    seg(ov, ro, io, len(ov["step"]), "overlap last20%", lines)
    seg(g0, rg, ig, len(g0["step"]), "gap0 last20%", lines)

    # branch
    e0 = min(50, len(g0["step"]))
    mean_abs_g = np.mean(
        [
            np.mean(np.abs(g0["fl"][:e0])),
            np.mean(np.abs(g0["fL"][:e0])),
            np.mean(np.abs(g0["fR"][:e0])),
        ]
    )
    mean_abs_o = np.mean(
        [
            np.mean(np.abs(ov["fl"][:e0])),
            np.mean(np.abs(ov["fL"][:e0])),
            np.mean(np.abs(ov["fR"][:e0])),
        ]
    )
    r_early_g = rg[:e0].mean()
    r_early_o = ro[:e0].mean()
    # contact recognized? if early |F| stays tiny AND never grows -> invalid
    max_abs_g = max(np.max(np.abs(g0["fl"])), np.max(np.abs(g0["fL"])), np.max(np.abs(g0["fR"])))
    lines.append("--- branch inputs ---")
    lines.append(f"early_mean_|F|_per_pad overlap={mean_abs_o:.4e} gap0={mean_abs_g:.4e}")
    lines.append(f"early_ratio overlap={r_early_o:.4f} gap0={r_early_g:.4f}")
    lines.append(f"gap0 global max|Fy|={max_abs_g:.4e}")

    lines.append("--- BRANCH ---")
    if max_abs_g < 50.0:
        lines.append("INVALID: gap0 never developed significant Monitor Fy (contact not established)")
    elif mean_abs_g < 0.3 * mean_abs_o and abs(r_early_g - 0.5) > 0.15:
        lines.append("BRANCH_A: early |Fy| dropped & ratio~0.5 gone -> strong support overlap preload")
    elif mean_abs_g < 0.3 * mean_abs_o and abs(r_early_g - 0.5) <= 0.15:
        lines.append("BRANCH_B: early |Fy| dropped but ratio still ~0.5 -> overlap affects magnitude, not ratio alone")
    elif mean_abs_g >= 0.7 * mean_abs_o:
        lines.append("BRANCH_C: early |Fy| largely unchanged -> does not support overlap as main explanation")
    else:
        lines.append("BRANCH_MIXED: intermediate; see numbers; do not over-claim")

    text = "\n".join(lines) + "\n"
    (OUT / "P1_gap0_vs_overlap.txt").write_text(text, encoding="utf-8")
    print(text)

    # plot
    fig, axs = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
    axs[0].plot(ov["step"], ov["fl"], label="ov Fl", lw=0.7)
    axs[0].plot(ov["step"], ov["fL"], label="ov FL", lw=0.7)
    axs[0].plot(ov["step"], ov["fR"], label="ov FR", lw=0.7)
    axs[0].plot(g0["step"], g0["fl"], label="g0 Fl", lw=0.7, ls="--")
    axs[0].plot(g0["step"], g0["fL"], label="g0 FL", lw=0.7, ls="--")
    axs[0].plot(g0["step"], g0["fR"], label="g0 FR", lw=0.7, ls="--")
    axs[0].set_ylabel("Fy (N)")
    axs[0].legend(fontsize=7, ncol=3)
    axs[0].set_title("SENDB P1: overlap vs gap0 Monitor Fy")

    axs[1].plot(ov["step"], ro, label="ov ratio", lw=0.8)
    axs[1].plot(g0["step"], rg, label="g0 ratio", lw=0.8)
    axs[1].axhline(0.5, color="0.5", ls=":", lw=0.8)
    axs[1].axhline(1.0, color="0.5", ls=":", lw=0.8)
    axs[1].set_ylabel("|Fl|/|L+R|")
    axs[1].legend(fontsize=8)

    axs[2].plot(ov["step"], ov["uy"], label="ov Uy", lw=0.8)
    axs[2].plot(g0["step"], g0["uy"], label="g0 Uy", lw=0.8)
    axs[2].set_xlabel("nhcstep")
    axs[2].set_ylabel("Uy (m)")
    axs[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "P1_gap0_vs_overlap.png", dpi=140)
    print("FIG", OUT / "P1_gap0_vs_overlap.png")


if __name__ == "__main__":
    main()
