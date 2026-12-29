"""C3 cantilever: MultiFracS (pure FEM) vs LS-DYNA centerline overlay + error.

Source: lsdyna_悬臂梁复现/C3_centerline_PureFEM_vs_LSDYNA.xlsx
Y upward: uy_up = -y_down. Units: mm.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
XLSX = ROOT / "lsdyna_悬臂梁复现" / "C3_centerline_PureFEM_vs_LSDYNA.xlsx"
OUT_DIR = ROOT / "lsdyna_悬臂梁复现"
STEM_BOTH = "fig_c3_centerline_multifracs_vs_lsdyna"
STEM_OVERLAY = "fig_c3_uy_overlay_multifracs_vs_lsdyna"

# Okabe–Ito (color + linestyle redundancy)
C_MF = "#0072B2"
C_LS = "#D55E00"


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


def _save(fig, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out = OUT_DIR / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight")
        print(out)


def plot_overlay(x0, uy_mf, uy_ls) -> None:
    fig, ax = plt.subplots(figsize=(90 / 25.4, 70 / 25.4), constrained_layout=True)
    ax.plot(x0, uy_mf, color=C_MF, linestyle="-", label="MultiFracS")
    ax.plot(x0, uy_ls, color=C_LS, linestyle="--", label="LS-DYNA")
    ax.set_title("悬臂梁大变形响应")
    ax.set_xlabel("变形前梁轴线坐标 (mm)")
    ax.set_ylabel(r"竖向位移 $u_y$ (mm)")
    ax.legend(loc="best")
    ax.set_xlim(0, 450)
    ax.axhline(0.0, color="0.5", lw=0.5, zorder=0)
    _style_ax(ax)
    _save(fig, STEM_OVERLAY)
    plt.close(fig)


def plot_both(x0, uy_mf, uy_ls, duy) -> None:
    fig, (ax0, ax1) = plt.subplots(
        1,
        2,
        figsize=(180 / 25.4, 70 / 25.4),
        constrained_layout=True,
    )
    fig.suptitle("悬臂梁大变形响应", fontsize=10)

    ax0.plot(x0, uy_mf, color=C_MF, linestyle="-", label="MultiFracS")
    ax0.plot(x0, uy_ls, color=C_LS, linestyle="--", label="LS-DYNA")
    ax0.set_xlabel("变形前梁轴线坐标 (mm)")
    ax0.set_ylabel(r"竖向位移 $u_y$ (mm)")
    ax0.set_title("(a) 挠度曲线")
    ax0.legend(loc="best")
    ax0.set_xlim(0, 450)
    ax0.axhline(0.0, color="0.5", lw=0.5, zorder=0)

    ax1.plot(x0, duy, color="0.15", linestyle="-")
    ax1.axhline(0.0, color="0.5", lw=0.5, zorder=0)
    ax1.set_xlabel("变形前梁轴线坐标 (mm)")
    ax1.set_ylabel(r"位移差 $\Delta u_y$ (mm)")
    ax1.set_title(r"(b) 沿梁误差 $\Delta u_y$")
    ax1.set_xlim(0, 450)
    fig.text(
        0.5,
        -0.02,
        r"$\Delta u_y = u_{y,\mathrm{LS\text{-}DYNA}} - u_{y,\mathrm{MultiFracS}}$；Y 轴向上为正",
        ha="center",
        va="top",
        fontsize=7,
        color="0.25",
    )

    for ax in (ax0, ax1):
        _style_ax(ax)

    _save(fig, STEM_BOTH)
    plt.close(fig)


def main() -> None:
    df = pd.read_excel(XLSX, sheet_name="C3_centerline")
    x0 = df["X0_mm"].to_numpy(dtype=float)
    uy_mf = (-df["PureFEM_y_down_mm"].to_numpy(dtype=float))
    uy_ls = (-df["LSDYNA_y_down_mm"].to_numpy(dtype=float))
    duy = uy_ls - uy_mf

    _apply_style()
    plot_overlay(x0, uy_mf, uy_ls)
    plot_both(x0, uy_mf, uy_ls, duy)

    print(
        {
            "uy_MultiFracS_tip_mm": float(uy_mf[-1]),
            "uy_LSDYNA_tip_mm": float(uy_ls[-1]),
            "duy_tip_mm": float(duy[-1]),
            "duy_max_abs_mm": float(abs(duy).max()),
            "duy_rms_mm": float((duy**2).mean() ** 0.5),
        }
    )


if __name__ == "__main__":
    main()
