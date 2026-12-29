# Forces versus mechanical time for the 250000-step pair.
# The gray band is the same predeclared Ux window, marked by its recorded times.
from __future__ import annotations

import sys
import zipfile
from pathlib import Path

import numpy as np

SKILL_SCRIPTS = Path(r"C:\Users\multifracs\.claude\skills\scientific-visualization\scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))

from figure_export import export_figure  # noqa: E402
from style_presets import style_context  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "cutter_full_250k"
SYM_ZIP = ROOT / "disc_cutter_roll_sym_iface2_e104_100k_st158_collect.zip"
DEM_ZIP = ROOT / "disc_cutter_roll_dem_formal_100k_st158_collect.zip"
UX0 = 0.083
UX1 = 0.240
BLUE = "#0072B2"
VERMILLION = "#D55E00"


def read_monitor(zpath: Path) -> np.ndarray:
    with zipfile.ZipFile(zpath) as archive:
        raw = archive.read("zMonitor-Node-cutter.csv").decode("utf-8-sig")
    rows = []
    for line in raw.splitlines()[1:]:
        cols = [item.strip() for item in line.split(",")]
        if len(cols) < 18 or not cols[0]:
            continue
        rows.append(
            (
                float(cols[0]),
                float(cols[2]),
                float(cols[3]),
                float(cols[15]) / 1000.0,
                float(cols[16]) / 1000.0,
                float(cols[17]) / 1000.0,
            )
        )
    return np.asarray(rows, dtype=float)


def main() -> None:
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    OUT.mkdir(parents=True, exist_ok=True)
    sym = read_monitor(SYM_ZIP)
    dem = read_monitor(DEM_ZIP)
    if len(sym) != len(dem) or not np.allclose(sym[:, 1], dem[:, 1]):
        raise SystemExit("mechanical time samples differ")
    if not np.allclose(sym[:, 2], dem[:, 2]):
        raise SystemExit("Ux samples differ")
    step_gap = np.diff(sym[:, 0])
    if sym[0, 0] != 1 or step_gap[0] != 199 or not np.all(step_gap[1:] == 200):
        raise SystemExit("unexpected monitor spacing")

    window = (sym[:, 2] >= UX0) & (sym[:, 2] <= UX1)
    t0 = float(sym[window, 1][0])
    t1 = float(sym[window, 1][-1])
    lines = ["step,t_s,ux_m,sym_fx_kN,sym_fy_kN,sym_fz_kN,dem_fx_kN,dem_fy_kN,dem_fz_kN"]
    for i in range(len(sym)):
        lines.append(
            ",".join(
                f"{value:.8e}"
                for value in (
                    sym[i, 0],
                    sym[i, 1],
                    sym[i, 2],
                    sym[i, 3],
                    sym[i, 4],
                    sym[i, 5],
                    dem[i, 3],
                    dem[i, 4],
                    dem[i, 5],
                )
            )
        )
    (OUT / "monitor_time_kN.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    yahei = any("YaHei" in font.name for font in font_manager.fontManager.ttflist)
    with style_context("default", palette_name="okabe_ito_on_white"):
        if yahei:
            plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Arial", "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
        fig, axes = plt.subplots(
            3, 1, figsize=(180 / 25.4, 156 / 25.4), sharex=True, layout="constrained"
        )
        series = (
            (axes[0], 4, "竖向力 $F_y$ (kN)", (0, 75)),
            (axes[1], 3, "水平约束力 $F_x$ (kN)", None),
            (axes[2], 5, "侧向力 $F_z$ (kN)", None),
        )
        for ax, column, ylabel, limits in series:
            ax.axvspan(t0, t1, color="#000000", alpha=0.08, linewidth=0, zorder=0)
            ax.plot(sym[:, 1], sym[:, column], color=BLUE, linestyle="-", label="共生 FEM–DEM")
            ax.plot(dem[:, 1], dem[:, column], color=VERMILLION, linestyle="--", label="纯 DEM")
            ax.axhline(0, color="#000000", linewidth=0.4, zorder=0)
            ax.set_ylabel(ylabel)
            if limits is not None:
                ax.set_ylim(*limits)
        axes[0].legend(loc="upper right")
        axes[0].text((t0 + t1) / 2, 4, "对应 $U_x$ 0.083–0.240 m", ha="center", va="bottom", fontsize=7, color="#333333")
        axes[2].set_xlabel("机械时间 $t$ (s)")
        axes[2].set_xlim(0, 0.105)
        for ax, label in zip(axes, "abc"):
            ax.set_title(f"({label})", loc="left", fontweight="regular")
        report = export_figure(
            fig,
            OUT / "cutter_full250k_forces_time",
            formats=["pdf", "png"],
            dpi=600,
            bbox_inches=None,
            overwrite=True,
            mkdir=True,
            write_manifest=True,
            provenance={
                "raw_data": [str(SYM_ZIP), str(DEM_ZIP)],
                "transformations": [
                    "t_mech from the monitor; Fx, Fy, Fz divided by 1000",
                    "all 1251 rows; no smoothing",
                    "gray span is the recorded time of the predeclared Ux window 0.083-0.240 m",
                ],
                "uncertainty": "none drawn",
                "missing_data": "monitor every 200 outer steps after step 1",
                "publisher": "unspecified; 180 mm width is provisional",
            },
        )
        plt.close(fig)
    (OUT / "forces_time_caption.txt").write_text(
        "\n".join(
            [
                "250000 步监测力对机械时间。",
                f"灰带 t = {t0:.6f}–{t1:.6f} s，对应该跑次中 Ux = 0.083–0.240 m 的样本。",
                "横轴不是重新规定的时间验收窗口。",
                f"导出：{report['outputs']}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"t_window {t0:.6f} {t1:.6f}")
    print(f"t_end {sym[-1, 1]:.6f}")


if __name__ == "__main__":
    main()
