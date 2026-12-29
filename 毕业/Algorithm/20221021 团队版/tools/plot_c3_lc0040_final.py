"""C3 cantilever lc0040 — final figure: Elastica theory vs 我们 (MultiFracS) vs LS-DYNA.

Source: lsdyna_悬臂梁复现/PureFEM_lc0040/centerline_X0_C3_lc0040.csv
FE / Elastica columns are in m; the LS-DYNA column is in mm. Plots use mm.
Y downward positive: v = y_down, left axis inverted.
Error denominator is v_Elastica(L) (fixed), not the point-wise value, so the
near-zero deflection at the clamped end does not blow the relative error up.

Dual-axis layout rules applied here:
  * no data is clipped: the right axis keeps headroom above 0 % (+0.5 %), because
    the LS-DYNA error curve crosses zero and reaches +0.133 % near x = 105 mm;
  * both axes stop on integer bounds (0..120 mm, ticks 0..120 by 20; -4..0 %,
    ticks -4..0 by 1, with headroom up to +0.5 %);
  * the two axes share the same black / dark-grey styling; they are told apart by
    position, axis title and curve linestyle, not by colour;
  * visual hierarchy: the deflection family is the result (2.2 pt), the error
    family is supporting information (1.2 pt, small markers on sampled points).

A stacked two-panel variant (sharex) is also produced; it carries the same axis
bounds, so the two versions are interchangeable in the thesis.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "lsdyna_悬臂梁复现" / "PureFEM_lc0040"
CSV = OUT_DIR / "centerline_X0_C3_lc0040.csv"

STEM_DUAL = "fig_c3_lc0040_final_dualaxis_theory_ours_lsdyna"
STEM_STACK = "fig_c3_lc0040_final_stacked_theory_ours_lsdyna"

XLABEL = "变形前梁轴线坐标 (mm)"
TITLE = "悬臂梁大变形响应与相对误差"

# Okabe-Ito, colour is backed up by linestyle and marker shape
C_ELA = "#000000"
C_MF = "#0072B2"
C_LS = "#D55E00"
GREY = "0.15"  # same dark grey as the left axis; axes differ by position, not colour

# Integer bounds on both axes. The right axis keeps headroom above zero so the
# small positive errors (LS-DYNA peaks at +0.133 % near x = 105 mm) are not clipped.
V_YLIM = (0.0, 120.0)
V_TICKS = (0, 20, 40, 60, 80, 100, 120)
E_YLIM = (-4.0, 0.5)
E_TICKS = (-4, -3, -2, -1, 0)

LW_ELA, LW_MAIN, LW_ERR = 2.2, 2.2, 1.2
# Squares read visually larger than circles at the same size, so the orange
# (LS-DYNA) marker is a touch smaller: it keeps the noisiest curve quietest.
MS_ERR, MS_ERR_LS = 1.4, 1.25
MARK_EVERY = 10  # one marker every 10 samples = every 50 mm


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "font.size": 8,
            "font.family": "sans-serif",
            "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "axes.linewidth": 0.6,
            "axes.labelsize": 8,
            "axes.titlesize": 9,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 6.5,
            "legend.title_fontsize": 6.5,
            "legend.frameon": False,
            "lines.linewidth": LW_MAIN,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _legend_kw() -> dict:
    return dict(
        frameon=False,
        handlelength=1.1,
        handletextpad=0.4,
        borderpad=0.25,
        labelspacing=0.22,
        borderaxespad=0.3,
    )


def _save(fig, stem: str) -> None:
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", bbox_inches="tight")
        print(OUT_DIR / f"{stem}.{ext}")
    plt.close(fig)


def _deflection(ax, x0, ela, mf, ls) -> tuple[list, list]:
    ax.plot(x0, ela, color=C_ELA, linestyle="-", lw=LW_ELA, label="Elastica 理论解")
    ax.plot(x0, mf, color=C_MF, linestyle="-", lw=LW_MAIN, label="我们")
    ax.plot(x0, ls, color=C_LS, linestyle="--", lw=LW_MAIN, label="LS-DYNA")
    ax.set_ylabel(r"竖向位移 $v$ (mm)")
    ax.set_xlim(0, 450)
    ax.set_ylim(*V_YLIM)
    ax.invert_yaxis()  # 0 mm at the top edge, downward positive
    ax.set_yticks(V_TICKS)  # integer ticks only, none outside the bounds
    ax.spines["top"].set_visible(True)  # doubles as the common 0 / 0 % reference
    return ax.get_legend_handles_labels()


def _error(ax, x0, e_mf, e_ls, *, right: bool = False) -> tuple[list, list]:
    if right:
        ax.spines["left"].set_visible(False)
        ax.spines["top"].set_visible(True)
        ax.yaxis.set_label_position("right")
        ax.yaxis.tick_right()
        ax.tick_params(axis="y", colors=GREY)
        ax.spines["right"].set_color(GREY)
        ax.spines["top"].set_color(GREY)
        label_colour = GREY
    else:
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(False)
        label_colour = "0.15"

    ax.plot(x0, e_mf, color=C_MF, linestyle=":", lw=LW_ERR, marker="o",
            markersize=MS_ERR, markevery=MARK_EVERY, label="我们")
    ax.plot(x0, e_ls, color=C_LS, linestyle=":", lw=LW_ERR, marker="s",
            markersize=MS_ERR_LS, markevery=MARK_EVERY, label="LS-DYNA")
    ax.set_ylabel("相对理论解误差 (%)", color=label_colour)
    ax.set_ylim(*E_YLIM)  # headroom above 0 % so positive errors are not clipped
    ax.set_yticks(E_TICKS)
    ax.set_xlim(0, 450)
    return ax.get_legend_handles_labels()


def plot_dual(x0, ela, mf, ls, e_mf, e_ls) -> None:
    fig, ax = plt.subplots(figsize=(90 / 25.4, 80 / 25.4), constrained_layout=True)
    h1, l1 = _deflection(ax, x0, ela, mf, ls)
    ax2 = ax.twinx()
    h2, l2 = _error(ax2, x0, e_mf, e_ls, right=True)

    leg1 = ax.legend(h1, l1, title="位移响应", loc="upper right", **_legend_kw())
    ax.add_artist(leg1)
    ax.legend(h2, l2, title="误差", loc="lower left", **_legend_kw())

    ax.set_xlabel(XLABEL)
    ax.set_title(TITLE)
    fig.text(0.5, -0.015, "竖向位移向下为正；右纵轴表示相对 Elastica 理论解误差",
             ha="center", va="top", fontsize=6.5, color="0.25")
    _save(fig, STEM_DUAL)


def plot_stacked(x0, ela, mf, ls, e_mf, e_ls) -> None:
    fig, (ax0, ax1) = plt.subplots(
        2, 1, figsize=(90 / 25.4, 118 / 25.4), sharex=True, constrained_layout=True
    )
    fig.suptitle(TITLE, fontsize=10)

    h1, l1 = _deflection(ax0, x0, ela, mf, ls)
    ax0.set_title("(a) 挠度曲线")
    ax0.tick_params(labelbottom=False)
    ax0.legend(h1, l1, loc="lower left", **_legend_kw())

    h2, l2 = _error(ax1, x0, e_mf, e_ls)
    ax1.set_xlabel(XLABEL)
    ax1.set_title("(b) 相对理论解误差")
    ax1.legend(h2, l2, loc="lower left", **_legend_kw())

    _save(fig, STEM_STACK)


def main() -> None:
    df = pd.read_csv(CSV)
    x0 = df["X0_m"].to_numpy(dtype=float) * 1000.0
    v_ela = df["y_down_elastica_m"].to_numpy(dtype=float) * 1000.0
    v_mf = df["y_down_fe_lc0040_m"].to_numpy(dtype=float) * 1000.0
    v_ls = df["LSDYNA_y_down_mm"].to_numpy(dtype=float)

    v_ref = v_ela[-1]
    e_mf = (v_mf - v_ela) / v_ref * 100.0
    e_ls = (v_ls - v_ela) / v_ref * 100.0

    _apply_style()
    plot_dual(x0, v_ela, v_mf, v_ls, e_mf, e_ls)
    plot_stacked(x0, v_ela, v_mf, v_ls, e_mf, e_ls)

    print(
        {
            "v_Elastica_tip_mm": float(v_ela[-1]),
            "v_ours_tip_mm": float(v_mf[-1]),
            "v_LSDYNA_tip_mm": float(v_ls[-1]),
            "e_ours_tip_pct": float(e_mf[-1]),
            "e_LS_tip_pct": float(e_ls[-1]),
            "e_ours_max_abs_pct": float(np.abs(e_mf).max()),
            "e_LS_max_abs_pct": float(np.abs(e_ls).max()),
            "e_ours_rms_pct": float(np.sqrt((e_mf**2).mean())),
            "e_LS_rms_pct": float(np.sqrt((e_ls**2).mean())),
        }
    )


if __name__ == "__main__":
    main()
