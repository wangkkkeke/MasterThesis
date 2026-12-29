# Contact-force monitor only. Every row of zMonitor-Node-cutter.csv.
# No smoothing. The gray band is the predeclared window, not a fit.
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

SKILL_SCRIPTS = Path(
    r"C:\Users\multifracs\.claude\skills\scientific-visualization\scripts"
)
sys.path.insert(0, str(SKILL_SCRIPTS))

from figure_export import export_figure  # noqa: E402
from style_presets import style_context  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SYM = ROOT / "out-disc_cutter_roll_sym_iface2_e104_100k_st158"
DEM = ROOT / "out-disc_cutter_roll_dem_formal_100k_st158"
OUT = ROOT / "figures" / "cutter_e104_8p4p80"


def read_monitor(folder: Path) -> dict[str, np.ndarray]:
    path = next(folder.glob("zMonitor-Node-cutter.csv"))
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines()[1:]:
        cols = [item.strip() for item in line.split(",")]
        if len(cols) < 18 or not cols[0]:
            continue
        rows.append(
            (
                float(cols[0]),
                float(cols[3]),
                float(cols[15]) / 1000.0,
                float(cols[16]) / 1000.0,
                float(cols[17]) / 1000.0,
            )
        )
    data = np.asarray(rows, dtype=float)
    return {
        "step": data[:, 0],
        "ux": data[:, 1],
        "fx": data[:, 2],
        "fy": data[:, 3],
        "fz": data[:, 4],
    }


def main() -> None:
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    OUT.mkdir(parents=True, exist_ok=True)
    sym = read_monitor(SYM)
    dem = read_monitor(DEM)
    if len(sym["ux"]) != len(dem["ux"]) or not np.allclose(sym["ux"], dem["ux"]):
        raise SystemExit("the two monitors do not share Ux samples")
    step_gap = np.diff(sym["step"])
    if sym["step"][0] != 1 or not np.all(step_gap[1:] == 200) or step_gap[0] != 199:
        raise SystemExit(f"unexpected monitor spacing: first {step_gap[:3]}")

    window = (sym["ux"] >= 0.06) & (sym["ux"] <= 0.12)
    summary = []
    for name, series in (("sym", sym), ("dem", dem)):
        for key in ("fx", "fy", "fz"):
            values = series[key][window]
            summary.append(
                f"{name}_{key}: n={int(window.sum())} "
                f"mean={values.mean():.6f} min={values.min():.6f} "
                f"max={values.max():.6f} sd={values.std(ddof=1):.6f} kN"
            )
    rel = abs(sym["fy"][window].mean() - dem["fy"][window].mean()) / abs(
        dem["fy"][window].mean()
    )
    summary.append(f"fy_rel_error={100 * rel:.4f} percent")

    table = OUT / "contact_monitor_kN.csv"
    lines = ["step,ux_m,sym_fx_kN,sym_fy_kN,sym_fz_kN,dem_fx_kN,dem_fy_kN,dem_fz_kN"]
    for i in range(len(sym["ux"])):
        lines.append(
            ",".join(
                f"{value:.8e}"
                for value in (
                    sym["step"][i],
                    sym["ux"][i],
                    sym["fx"][i],
                    sym["fy"][i],
                    sym["fz"][i],
                    dem["fx"][i],
                    dem["fy"][i],
                    dem["fz"][i],
                )
            )
        )
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")

    blue = "#0072B2"
    vermillion = "#D55E00"
    yahei = any("YaHei" in font.name for font in font_manager.fontManager.ttflist)
    with style_context("default", palette_name="okabe_ito_on_white"):
        if yahei:
            plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Arial", "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
        fig, axes = plt.subplots(
            3,
            1,
            figsize=(180 / 25.4, 150 / 25.4),
            sharex=True,
            layout="constrained",
        )
        series = (
            (axes[0], "fy", "竖向力 $F_y$ (kN)", (0, 75)),
            (axes[1], "fx", "水平约束力 $F_x$ (kN)", (-10, 1)),
            (axes[2], "fz", "侧向力 $F_z$ (kN)", None),
        )
        for ax, key, ylabel, limits in series:
            ax.axvspan(0.06, 0.12, color="#000000", alpha=0.08, linewidth=0, zorder=0)
            ax.plot(sym["ux"], sym[key], color=blue, linestyle="-", label="共生 FEM–DEM")
            ax.plot(dem["ux"], dem[key], color=vermillion, linestyle="--", label="纯 DEM")
            ax.set_ylabel(ylabel)
            if limits is not None:
                ax.set_ylim(*limits)
            ax.axhline(0, color="#000000", linewidth=0.4, zorder=0)
        axes[0].legend(loc="upper left")
        axes[0].text(0.09, 3.5, "稳定段", ha="center", va="bottom", fontsize=7, color="#333333")
        axes[2].set_xlabel("刀具位移 $U_x$ (m)")
        axes[2].set_xlim(0, 0.125)
        for ax, label in zip(axes, "abc"):
            ax.set_title(f"({label})", loc="left", fontweight="regular")
        report = export_figure(
            fig,
            OUT / "cutter_contact_monitor",
            formats=["pdf", "png"],
            dpi=600,
            bbox_inches=None,
            overwrite=True,
            mkdir=True,
            write_manifest=True,
            provenance={
                "raw_data": [
                    str(next(SYM.glob("zMonitor-Node-cutter.csv"))),
                    str(next(DEM.glob("zMonitor-Node-cutter.csv"))),
                ],
                "transformations": [
                    "columns Ux, Fx, Fy, Fz; forces divided by 1000 to kN",
                    "all 501 monitor rows; sample interval is 200 outer steps",
                    "no smoothing, interpolation, or row exclusion",
                ],
                "uncertainty": "none drawn; window SD is a time-series sample SD, not a replicate SE",
                "missing_data": "no gaps in the recorded 200-step monitor sequence",
                "publisher": "unspecified; 180 mm width is provisional",
            },
        )
        plt.close(fig)
    (OUT / "cutter_contact_monitor_caption.txt").write_text(
        "\n".join(
            [
                "图. 刀具节点接触力监测曲线，8.4.80。",
                "数据为 zMonitor-Node-cutter.csv 的全部 501 行，外层步间隔 200，未平滑。",
                "灰带为 Ux = 0.060–0.120 m。Fx 是强制平动和转动下的约束反力。",
                *summary,
                "期刊尚未指定。",
                f"导出：{report['outputs']}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print("\n".join(summary))


if __name__ == "__main__":
    main()
