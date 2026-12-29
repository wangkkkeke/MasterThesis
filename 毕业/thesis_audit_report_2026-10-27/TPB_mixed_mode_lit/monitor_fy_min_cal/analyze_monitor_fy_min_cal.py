# -*- coding: utf-8 -*-
"""Compare Monitor Fy vs F_ref = (E A / H) |Uy| for min uniaxial cal."""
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
    r"\out-MONITOR_FY_MIN_CAL"
)
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)


def load_params():
    p = {}
    for line in (ROOT / "CAL_PARAMS.txt").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.startswith("NOTE"):
            k, v = line.split("=", 1)
            try:
                p[k] = float(v)
            except ValueError:
                p[k] = v
    return p


def load_mon(name: str):
    rows = []
    path = MON / name
    with path.open(encoding="utf-8", errors="replace") as f:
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


def series(rows, key):
    return np.array([r[key] for r in rows], dtype=float)


def main():
    p = load_params()
    k_ax = float(p["k_axial_EA_over_H"])
    top = load_mon("zMonitor-Node-plate_top.csv")
    bot = load_mon("zMonitor-Node-plate_bot.csv")
    topL = load_mon("zMonitor-Node-top_L.csv")
    topR = load_mon("zMonitor-Node-top_R.csv")
    botL = load_mon("zMonitor-Node-bot_L.csv")
    botR = load_mon("zMonitor-Node-bot_R.csv")

    step = series(top, "nhcstep").astype(int)
    t = series(top, "t_mech(s)")
    uy = series(top, "Uy(m)")
    vy = series(top, "Vy(m/s)")
    fy_t = series(top, "Fy(N)")
    fy_b = series(bot, "Fy(N)")
    fy_tL = series(topL, "Fy(N)")
    fy_tR = series(topR, "Fy(N)")
    fy_bL = series(botL, "Fy(N)")
    fy_bR = series(botR, "Fy(N)")
    wy_t = series(top, "Wy(J)")
    wy_b = series(bot, "Wy(J)")

    delta = np.abs(uy)
    f_ref = k_ax * delta
    # ratios: avoid tiny denom early
    mask = f_ref > 1.0
    r_top = np.full_like(f_ref, np.nan)
    r_bot = np.full_like(f_ref, np.nan)
    r_top[mask] = fy_t[mask] / f_ref[mask]
    r_bot[mask] = fy_b[mask] / f_ref[mask]
    bal = fy_t + fy_b
    eta = np.abs(bal) / np.maximum(np.maximum(np.abs(fy_t), np.abs(fy_b)), 1e-30)
    sum_tLR = fy_tL + fy_tR
    sum_bLR = fy_bL + fy_bR
    err_tLR = sum_tLR - fy_t
    err_bLR = sum_bLR - fy_b

    # late window: last 20%
    i0 = int(0.8 * len(step))
    lines = []
    lines.append("MONITOR_FY_MIN_CAL analysis")
    lines.append(f"samples={len(step)} t_end={t[-1]:.6e} Uy_end={uy[-1]:.6e} Vy={vy[-1]:.6e}")
    lines.append(f"k_ax={k_ax:.6e} F_ref_end={f_ref[-1]:.6e}")
    lines.append(
        f"end: Fy_top={fy_t[-1]:.6e} Fy_bot={fy_b[-1]:.6e} "
        f"bal={bal[-1]:.6e} eta={eta[-1]:.6e}"
    )
    lines.append(
        f"end ratios to F_ref: top={fy_t[-1]/f_ref[-1]:.6f} "
        f"bot={fy_b[-1]/f_ref[-1]:.6f} "
        f"|top|/F_ref={abs(fy_t[-1])/f_ref[-1]:.6f} "
        f"|bot|/F_ref={abs(fy_b[-1])/f_ref[-1]:.6f}"
    )
    lines.append(
        f"late20% mean |Fy_top|/F_ref={np.nanmean(np.abs(r_top[i0:])):.6f} "
        f"stdev={np.nanstd(np.abs(r_top[i0:])):.6f}"
    )
    lines.append(
        f"late20% mean |Fy_bot|/F_ref={np.nanmean(np.abs(r_bot[i0:])):.6f} "
        f"stdev={np.nanstd(np.abs(r_bot[i0:])):.6f}"
    )
    lines.append(
        f"late20% mean eta={eta[i0:].mean():.6e} max={eta[i0:].max():.6e}"
    )
    lines.append(
        f"NSET sum check end: topL+topR-top={err_tLR[-1]:.6e} "
        f"botL+botR-bot={err_bLR[-1]:.6e}"
    )
    lines.append(
        f"NSET sum check max|err| top={np.max(np.abs(err_tLR)):.6e} "
        f"bot={np.max(np.abs(err_bLR)):.6e}"
    )
    lines.append(f"Wy_top all0={bool(np.all(np.abs(wy_t)<1e-30))} max={np.max(np.abs(wy_t))}")
    lines.append(f"Wy_bot all0={bool(np.all(np.abs(wy_b)<1e-30))} max={np.max(np.abs(wy_b))}")
    # expected work proxy (not solver Wy): integral F dU ~ 0.5*k*delta^2 for QS elastic
    w_proxy = 0.5 * k_ax * delta[-1] ** 2
    lines.append(f"elastic_work_proxy_0.5_k_d2={w_proxy:.6e} (NOT Monitor Wy)")

    # branch hint
    rt = abs(fy_t[-1]) / f_ref[-1]
    rb = abs(fy_b[-1]) / f_ref[-1]
    lines.append("--- branch hint (not Path-A authorization) ---")
    if 0.9 <= rt <= 1.1 and 0.9 <= rb <= 1.1 and eta[-1] < 0.1:
        lines.append("HINT: |Monitor| ~ F_ref within ~10% at end + small eta -> base channel usable on THIS simple case")
    elif np.isfinite(rt) and np.isfinite(rb) and abs(rt - rb) < 0.05 and (rt < 0.85 or rt > 1.15):
        lines.append("HINT: top/bot consistent ratio but off F_ref -> possible fixed scale / definition issue; do NOT empirical-fix SENDB")
    else:
        lines.append("HINT: top/bot vs F_ref not jointly explained; pause Monitor-as-Pcr")

    text = "\n".join(lines) + "\n"
    (OUT / "CAL_COMPARE.txt").write_text(text, encoding="utf-8")
    print(text)

    fig, axs = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
    axs[0].plot(step, fy_t, label="Fy_top", lw=0.9)
    axs[0].plot(step, fy_b, label="Fy_bot", lw=0.9)
    axs[0].plot(step, f_ref, label="F_ref=k|Uy|", lw=0.9, ls="--")
    axs[0].plot(step, -f_ref, label="-F_ref", lw=0.7, ls=":", alpha=0.8)
    axs[0].set_ylabel("Fy (N)")
    axs[0].legend(fontsize=8)
    axs[0].set_title("Minimal uniaxial Monitor Fy vs F_ref")

    axs[1].plot(step, np.abs(r_top), label="|Fy_top|/F_ref", lw=0.9)
    axs[1].plot(step, np.abs(r_bot), label="|Fy_bot|/F_ref", lw=0.9)
    axs[1].axhline(1.0, color="0.5", ls=":", lw=0.8)
    axs[1].set_ylabel("ratio")
    axs[1].legend(fontsize=8)

    axs[2].plot(step, uy, label="Uy_top", lw=0.9)
    axs[2].plot(step, wy_t, label="Wy_top", lw=0.8)
    axs[2].set_xlabel("nhcstep")
    axs[2].set_ylabel("Uy / Wy")
    axs[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "CAL_Fy_vs_Fref.png", dpi=140)
    print("FIG", OUT / "CAL_Fy_vs_Fref.png")


if __name__ == "__main__":
    main()
