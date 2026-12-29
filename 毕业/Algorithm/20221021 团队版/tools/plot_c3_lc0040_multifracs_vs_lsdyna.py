"""C3 cantilever lc0040: MultiFracS (pure FEM) vs LS-DYNA (and Elastica) centerline figures.

Source: lsdyna_悬臂梁复现/PureFEM_lc0040/centerline_X0_C3_lc0040.csv
FE/Elastica columns are in m, LS-DYNA column is in mm. Plots use mm.
Y-up figures: uy = -y_down. Y-down figures: v = y_down (downward positive, axis inverted).
Theory error: e(x) = (v_num(x) - v_Ela(x)) / v_Ela(L) * 100%; v_Ela(L) avoids blow-up near the fixed end.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "lsdyna_悬臂梁复现" / "PureFEM_lc0040"
CSV = OUT_DIR / "centerline_X0_C3_lc0040.csv"

STEM_UP_OVERLAY = "fig_c3_lc0040_uy_overlay_multifracs_vs_lsdyna"
STEM_UP_BOTH = "fig_c3_lc0040_centerline_multifracs_vs_lsdyna"
STEM_DOWN_OVERLAY = "fig_c3_lc0040_ydown_overlay_multifracs_vs_lsdyna"
STEM_DOWN_BOTH = "fig_c3_lc0040_ydown_centerline_multifracs_vs_lsdyna"
STEM_DOWN_THEORY = "fig_c3_lc0040_ydown_theory_multifracs_lsdyna"

XLABEL = "变形前梁轴线坐标 (mm)"
TITLE = "悬臂梁大变形响应"

# Okabe–Ito (color + linestyle redundancy)
C_MF = "#0072B2"
C_LS = "#D55E00"
C_ELA = "#000000"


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
            "legend.fontsize": 7,
            "legend.frameon": False,
            "lines.linewidth": 1.4,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _style_ax(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(0, 450)
    ax.set_xlabel(XLABEL)


def _zero_line(ax) -> None:
    ax.axhline(0.0, color="0.5", lw=0.5, zorder=0)


def _save(fig, stem: str) -> None:
    for ext in ("pdf", "png"):
        out = OUT_DIR / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight")
        print(out)
    plt.close(fig)


def _footnote(fig, text: str) -> None:
    fig.text(0.5, -0.02, text, ha="center", va="top", fontsize=7, color="0.25")


def _plot_deflection(ax, x0, mf, ls, *, down: bool, ela=None) -> None:
    if ela is not None:
        ax.plot(x0, ela, color=C_ELA, linestyle="-", lw=1.0, label="Elastica 理论解")
    ax.plot(x0, mf, color=C_MF, linestyle="-", label="MultiFracS")
    ax.plot(x0, ls, color=C_LS, linestyle="--", label="LS-DYNA")
    _zero_line(ax)
    if down:
        ax.set_ylabel(r"竖向位移 $v$ (mm)")
        ax.invert_yaxis()
        ax.legend(loc="lower left")
    else:
        ax.set_ylabel(r"竖向位移 $u_y$ (mm)")
        ax.legend(loc="lower left")
    _style_ax(ax)


def plot_overlay(x0, mf, ls, *, down: bool, stem: str) -> None:
    fig, ax = plt.subplots(figsize=(90 / 25.4, 70 / 25.4), constrained_layout=True)
    _plot_deflection(ax, x0, mf, ls, down=down)
    ax.set_title(TITLE)
    _save(fig, stem)


def plot_both(x0, mf, ls, *, down: bool, stem: str) -> None:
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(180 / 25.4, 70 / 25.4), constrained_layout=True)
    fig.suptitle(TITLE, fontsize=10)

    _plot_deflection(ax0, x0, mf, ls, down=down)
    ax0.set_title("(a) 挠度曲线")

    ax1.plot(x0, ls - mf, color="0.15", linestyle="-")
    _zero_line(ax1)
    _style_ax(ax1)
    if down:
        ax1.set_ylabel(r"位移差 $\Delta v$ (mm)")
        ax1.set_title(r"(b) 沿梁误差 $\Delta v$")
        _footnote(fig, r"$\Delta v = v_{\mathrm{LS\text{-}DYNA}} - v_{\mathrm{MultiFracS}}$；Y 轴向下为正")
    else:
        ax1.set_ylabel(r"位移差 $\Delta u_y$ (mm)")
        ax1.set_title(r"(b) 沿梁误差 $\Delta u_y$")
        _footnote(fig, r"$\Delta u_y = u_{y,\mathrm{LS\text{-}DYNA}} - u_{y,\mathrm{MultiFracS}}$；Y 轴向上为正")
    _save(fig, stem)


def plot_theory(x0, ela, mf, ls) -> tuple[np.ndarray, np.ndarray]:
    v_ref = ela[-1]
    e_mf = (mf - ela) / v_ref * 100.0
    e_ls = (ls - ela) / v_ref * 100.0

    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(180 / 25.4, 70 / 25.4), constrained_layout=True)
    fig.suptitle(TITLE, fontsize=10)

    _plot_deflection(ax0, x0, mf, ls, down=True, ela=ela)
    ax0.set_title("(a) 挠度曲线")

    ax1.plot(x0, e_mf, color=C_MF, linestyle="-", label="MultiFracS")
    ax1.plot(x0, e_ls, color=C_LS, linestyle="--", label="LS-DYNA")
    _zero_line(ax1)
    ax1.set_ylabel("相对理论解误差 (%)")
    ax1.set_title("(b) 相对理论解误差")
    ax1.legend(loc="lower left")
    _style_ax(ax1)

    _footnote(
        fig,
        r"$e(x) = [v_{\mathrm{num}}(x) - v_{\mathrm{Elastica}}(x)] / v_{\mathrm{Elastica}}(L) \times 100\%$；"
        r"Y 轴向下为正",
    )
    _save(fig, STEM_DOWN_THEORY)
    return e_mf, e_ls


def main() -> None:
    df = pd.read_csv(CSV)
    x0 = df["X0_m"].to_numpy(dtype=float) * 1000.0
    v_mf = df["y_down_fe_lc0040_m"].to_numpy(dtype=float) * 1000.0
    v_ls = df["LSDYNA_y_down_mm"].to_numpy(dtype=float)
    v_ela = df["y_down_elastica_m"].to_numpy(dtype=float) * 1000.0

    _apply_style()
    plot_overlay(x0, -v_mf, -v_ls, down=False, stem=STEM_UP_OVERLAY)
    plot_both(x0, -v_mf, -v_ls, down=False, stem=STEM_UP_BOTH)
    plot_overlay(x0, v_mf, v_ls, down=True, stem=STEM_DOWN_OVERLAY)
    plot_both(x0, v_mf, v_ls, down=True, stem=STEM_DOWN_BOTH)
    e_mf, e_ls = plot_theory(x0, v_ela, v_mf, v_ls)

    dv = v_ls - v_mf
    print(
        {
            "v_Elastica_tip_mm": float(v_ela[-1]),
            "v_MultiFracS_tip_mm": float(v_mf[-1]),
            "v_LSDYNA_tip_mm": float(v_ls[-1]),
            "dv_tip_mm": float(dv[-1]),
            "dv_max_abs_mm": float(np.abs(dv).max()),
            "dv_rms_mm": float(np.sqrt((dv**2).mean())),
            "e_MF_tip_pct": float(e_mf[-1]),
            "e_LS_tip_pct": float(e_ls[-1]),
            "e_MF_max_abs_pct": float(np.abs(e_mf).max()),
            "e_LS_max_abs_pct": float(np.abs(e_ls).max()),
            "e_MF_rms_pct": float(np.sqrt((e_mf**2).mean())),
            "e_LS_rms_pct": float(np.sqrt((e_ls**2).mean())),
        }
    )


if __name__ == "__main__":
    main()
