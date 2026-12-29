# -*- coding: utf-8 -*-
"""BR2_F Step 3 — Load–Displacement from frozen Result/BR2_F history.csv."""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.join("Result", "BR2_F")
HIST = os.path.join(BASE, "curve", "history.csv")
OUT_PNG = os.path.join(BASE, "curve", "load_displacement.png")
OUT_CSV = os.path.join(BASE, "curve", "load_displacement_annotated.csv")
FIRST_BREAK_STEP = 135015


def main():
    rows = list(csv.DictReader(open(HIST, encoding="utf-8")))
    disp = [float(r["disp"]) for r in rows]
    load = [float(r["load"]) for r in rows]
    step = [int(r["step"]) for r in rows]
    rtop = [float(r["reaction_top"]) for r in rows]
    rbot = [float(r["reaction_bottom"]) for r in rows]

    ip = max(range(len(load)), key=lambda i: load[i])
    peak_load = load[ip]
    peak_disp = disp[ip]
    peak_step = step[ip]

    # nearest sample to first break
    ib = min(range(len(step)), key=lambda i: abs(step[i] - FIRST_BREAK_STEP))

    with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        w.writerow(["peak_step", peak_step])
        w.writerow(["peak_disp", "%.8e" % peak_disp])
        w.writerow(["peak_load", "%.8e" % peak_load])
        w.writerow(["peak_reaction_top", "%.8e" % rtop[ip]])
        w.writerow(["peak_reaction_bottom", "%.8e" % rbot[ip]])
        w.writerow(["first_break_step", FIRST_BREAK_STEP])
        w.writerow(["sample_step_near_first_break", step[ib]])
        w.writerow(["load_at_sample_near_first_break", "%.8e" % load[ib]])
        w.writerow(["disp_at_sample_near_first_break", "%.8e" % disp[ib]])
        w.writerow(["n_samples", len(rows)])
        # post-peak: min load after peak among samples with disp >= peak_disp
        post = [(load[i], disp[i], step[i]) for i in range(ip, len(load))]
        if post:
            imin = min(range(len(post)), key=lambda i: post[i][0])
            w.writerow(["post_peak_min_load", "%.8e" % post[imin][0]])
            w.writerow(["post_peak_min_load_step", post[imin][2]])

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.plot(disp, load, "k-", lw=1.2, label="Load (avg plate reaction)")
    ax.plot(peak_disp, peak_load, "ro", ms=7, label="Peak (step %d)" % peak_step)
    ax.axvline(disp[ib], color="0.45", ls="--", lw=1.0,
               label="Near first break (step %d)" % FIRST_BREAK_STEP)
    ax.set_xlabel("Displacement (m)")
    ax.set_ylabel("Load (N)")
    ax.set_title("BR2_F Load–Displacement (frozen Result/BR2_F)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=160)
    plt.close(fig)

    print("peak_step=%d peak_load=%.6e peak_disp=%.6e" % (peak_step, peak_load, peak_disp))
    print("first_break_step=%d near_sample_step=%d load_near=%.6e" % (
        FIRST_BREAK_STEP, step[ib], load[ib]))
    print("wrote", OUT_PNG)
    print("wrote", OUT_CSV)


if __name__ == "__main__":
    os.chdir(os.path.join(os.path.dirname(__file__), ".."))
    main()
