# -*- coding: utf-8 -*-
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.join("Result", "BR2_F")
CS = os.path.join(BASE, "monitor", "CenterStress.csv")
OUT_PNG = os.path.join(BASE, "curve", "center_stress_step2.png")
OUT_CSV = os.path.join(BASE, "curve", "center_stress_step2_summary.csv")
PEAK_STEP = 134000
FIRST_BREAK = 135015


def main():
    rows = list(csv.DictReader(open(CS, encoding="utf-8")))
    for r in rows:
        r["_step"] = int(r["step"])
        r["_P"] = float(r["P"])
        r["_sxx"] = float(r["sxx_fem"])
        r["_syy"] = float(r["syy_fem"])
        r["_sxx_h"] = float(r["sxx_hondros"])
        r["_syy_h"] = float(r["syy_hondros"])
        r["_err_t"] = float(r["err_t"])
        r["_err_c"] = float(r["err_c"])
        r["_ratio"] = float(r["ratio_fem"])
        r["_err_ratio"] = float(r["err_ratio"])

    # Prefer samples with meaningful compressive load for Hondros compare
    loaded = [r for r in rows if r["_P"] > 1.0]
    print("n_rows=%d n_P_gt_1=%d" % (len(rows), len(loaded)))

    def nearest(step):
        return min(rows, key=lambda r: abs(r["_step"] - step))

    peak = nearest(PEAK_STEP)
    brk = nearest(FIRST_BREAK)

    # best ratio match to -1/3 among loaded samples
    best_ratio = None
    if loaded:
        best_ratio = min(loaded, key=lambda r: abs(r["_ratio"] - (-1.0 / 3.0)))

    # elastic window: before first break, P>1
    elastic = [r for r in loaded if r["_step"] < FIRST_BREAK]
    if elastic:
        # pick max P in elastic
        el_peak = max(elastic, key=lambda r: r["_P"])
    else:
        el_peak = peak

    def row_summary(tag, r):
        # 2D principal (plane): s1,s2 from sxx,syy,sxy=0 approx at center sample
        sxx, syy = r["_sxx"], r["_syy"]
        # without sxy: principals = sxx, syy sorted
        s1, s2 = (sxx, syy) if sxx >= syy else (syy, sxx)
        return {
            "tag": tag,
            "step": r["_step"],
            "P": r["_P"],
            "sxx_fem": sxx,
            "syy_fem": syy,
            "sxx_hondros": r["_sxx_h"],
            "syy_hondros": r["_syy_h"],
            "err_t": r["_err_t"],
            "err_c": r["_err_c"],
            "ratio_fem": r["_ratio"],
            "err_ratio": r["_err_ratio"],
            "sigma_1": s1,
            "sigma_2": s2,
            "tensile_like": sxx > 0 and syy < 0,
            "hondros_sign_ok": (r["_sxx_h"] > 0 and r["_syy_h"] < 0) if r["_P"] > 1 else None,
        }

    summaries = [
        row_summary("nearest_peak_step", peak),
        row_summary("nearest_first_break", brk),
        row_summary("elastic_max_P", el_peak),
    ]
    if best_ratio is not None:
        summaries.append(row_summary("best_ratio_to_-1/3", best_ratio))

    with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        keys = list(summaries[0].keys())
        w.writerow(keys)
        for s in summaries:
            w.writerow([s[k] for k in keys])

    # Plot stress vs step for loaded+near window
    steps = [r["_step"] for r in rows]
    sxx = [r["_sxx"] for r in rows]
    syy = [r["_syy"] for r in rows]
    P = [r["_P"] for r in rows]

    fig, ax1 = plt.subplots(figsize=(7.5, 4.8))
    ax1.plot(steps, sxx, label=r"$\sigma_{xx}$ FEM (center)", color="C0")
    ax1.plot(steps, syy, label=r"$\sigma_{yy}$ FEM (center)", color="C1")
    ax1.axvline(PEAK_STEP, color="r", ls="--", lw=1, label="Peak load step")
    ax1.axvline(FIRST_BREAK, color="0.4", ls=":", lw=1, label="First break step")
    ax1.set_xlabel("step")
    ax1.set_ylabel("Stress (Pa)")
    ax1.grid(True, alpha=0.3)

    ax2 = ax1.twinx()
    ax2.plot(steps, P, color="0.35", alpha=0.5, lw=1.0, label="P (load)")
    ax2.set_ylabel("P (N)")

    lines1, lab1 = ax1.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, lab1 + lab2, loc="best", fontsize=8)
    ax1.set_title("BR2_F center stress vs step (Step 2)")
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=160)
    plt.close(fig)

    for s in summaries:
        print(
            "%s step=%d P=%.3e sxx=%.3e syy=%.3e ratio=%.3f err_t=%.3e err_c=%.3e tensile_like=%s"
            % (s["tag"], s["step"], s["P"], s["sxx_fem"], s["syy_fem"],
               s["ratio_fem"], s["err_t"], s["err_c"], s["tensile_like"])
        )
    print("wrote", OUT_PNG)
    print("wrote", OUT_CSV)


if __name__ == "__main__":
    os.chdir(os.path.join(os.path.dirname(__file__), ".."))
    main()
