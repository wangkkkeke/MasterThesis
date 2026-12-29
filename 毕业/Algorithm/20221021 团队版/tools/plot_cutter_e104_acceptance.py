# Provisional manuscript figure. No target journal has been specified.
# Plots every monitor sample. No smoothing. Window shading is the predeclared
# acceptance interval Ux = 0.060-0.120 m, not a fitted region.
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
Y0 = 0.0162
DY = 0.0056
LAYERS = Y0 + np.arange(11) * DY


def read_monitor(folder: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    path = next(folder.glob("zMonitor-Node-cutter.csv"))
    ux, fx, fy = [], [], []
    lines = path.read_text(encoding="utf-8").splitlines()[1:]
    for line in lines:
        cols = [item.strip() for item in line.split(",")]
        if len(cols) < 18 or not cols[0]:
            continue
        ux.append(float(cols[3]))
        fx.append(float(cols[15]) / 1000.0)
        fy.append(float(cols[16]) / 1000.0)
    return np.asarray(ux), np.asarray(fx), np.asarray(fy)


def load_broken_points(path: Path) -> np.ndarray:
    points: list[tuple[float, float, float]] = []
    flags: list[int] = []
    mode = ""
    n_points = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("POINTS "):
                n_points = int(line.split()[1])
                mode = "pts"
                continue
            if line.startswith("SCALARS broken"):
                mode = "lookup"
                continue
            if mode == "lookup":
                mode = "flags"
                continue
            if mode == "pts":
                if line[:1].isalpha():
                    mode = ""
                    continue
                parts = line.split()
                if len(parts) >= 3:
                    points.append(tuple(map(float, parts[:3])))
                    if len(points) >= n_points:
                        mode = ""
                continue
            if mode == "flags":
                text = line.strip()
                if not text:
                    continue
                if text[0].isalpha():
                    break
                flags.append(int(float(text)))
                if len(flags) >= n_points // 2:
                    break
    coords = np.asarray(points, dtype=float)
    broken = np.flatnonzero(np.asarray(flags) == 1)
    ends = np.vstack((coords[2 * broken], coords[2 * broken + 1]))
    return np.unique(np.round(ends, 5), axis=0)


def layer_counts(points: np.ndarray) -> tuple[np.ndarray, int]:
    if len(points) == 0:
        return np.zeros(len(LAYERS), dtype=int), 0
    index = np.rint((points[:, 1] - Y0) / DY).astype(int)
    distance = np.abs(points[:, 1] - (Y0 + index * DY))
    assigned = (index >= 0) & (index < len(LAYERS)) & (distance <= DY / 2)
    counts = np.bincount(index[assigned], minlength=len(LAYERS))
    return counts, int((~assigned).sum())


def x_counts(points: np.ndarray, edges: np.ndarray) -> tuple[int, np.ndarray, int]:
    below = int(np.count_nonzero(points[:, 0] < edges[0]))
    above = int(np.count_nonzero(points[:, 0] >= edges[-1]))
    inside = (points[:, 0] >= edges[0]) & (points[:, 0] < edges[-1])
    counts, _ = np.histogram(points[inside, 0], bins=edges)
    return below, counts.astype(int), above


def main() -> None:
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    OUT.mkdir(parents=True, exist_ok=True)
    sym_ux, sym_fx, sym_fy = read_monitor(SYM)
    dem_ux, dem_fx, dem_fy = read_monitor(DEM)
    sym_pts = load_broken_points(
        SYM / "disc_cutter_roll_sym_iface2_e104_100k_st158-dem-bonds-100000.vtk"
    )
    dem_pts = load_broken_points(
        DEM / "disc_cutter_roll_dem_formal_100k_st158-dem-bonds-100000.vtk"
    )
    sym_layers, sym_unassigned = layer_counts(sym_pts)
    dem_layers, dem_unassigned = layer_counts(dem_pts)
    edges = np.arange(0.0, 0.14 + 1e-12, 0.02)
    sym_below, sym_x, sym_above = x_counts(sym_pts, edges)
    dem_below, dem_x, dem_above = x_counts(dem_pts, edges)

    window = (sym_ux >= 0.06) & (sym_ux <= 0.12)
    dem_window = (dem_ux >= 0.06) & (dem_ux <= 0.12)
    stats = {
        "sym_n": int(window.sum()),
        "dem_n": int(dem_window.sum()),
        "sym_fy_mean": float(sym_fy[window].mean()),
        "dem_fy_mean": float(dem_fy[dem_window].mean()),
        "sym_fy_min": float(sym_fy[window].min()),
        "sym_fy_max": float(sym_fy[window].max()),
        "dem_fy_min": float(dem_fy[dem_window].min()),
        "dem_fy_max": float(dem_fy[dem_window].max()),
        "sym_fy_sd": float(sym_fy[window].std(ddof=1)),
        "dem_fy_sd": float(dem_fy[dem_window].std(ddof=1)),
        "sym_fx_mean": float(sym_fx[window].mean()),
        "dem_fx_mean": float(dem_fx[dem_window].mean()),
        "sym_fx_sd": float(sym_fx[window].std(ddof=1)),
        "dem_fx_sd": float(dem_fx[dem_window].std(ddof=1)),
        "sym_broken_particles": int(len(sym_pts)),
        "dem_broken_particles": int(len(dem_pts)),
        "sym_unassigned": sym_unassigned,
        "dem_unassigned": dem_unassigned,
        "sym_x_below_0": sym_below,
        "dem_x_below_0": dem_below,
        "sym_x_above_0p14": sym_above,
        "dem_x_above_0p14": dem_above,
    }
    rel = abs(stats["sym_fy_mean"] - stats["dem_fy_mean"]) / abs(stats["dem_fy_mean"])
    stats["fy_rel_error"] = float(rel)

    series_path = OUT / "monitor_kN.csv"
    header = "ux_m,sym_fx_kN,sym_fy_kN,dem_fx_kN,dem_fy_kN"
    rows = [header]
    if len(sym_ux) != len(dem_ux) or not np.allclose(sym_ux, dem_ux):
        raise SystemExit("monitor displacement samples do not match")
    for i in range(len(sym_ux)):
        rows.append(
            f"{sym_ux[i]:.8e},{sym_fx[i]:.8e},{sym_fy[i]:.8e},{dem_fx[i]:.8e},{dem_fy[i]:.8e}"
        )
    series_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    bond_path = OUT / "broken_particles_step100000.csv"
    bond_lines = ["layer_y_m,sym_n,dem_n"]
    for y, a, b in zip(LAYERS, sym_layers, dem_layers):
        bond_lines.append(f"{y:.4f},{int(a)},{int(b)}")
    bond_lines.append("x_bin_left_m,sym_n,dem_n")
    for left, a, b in zip(edges[:-1], sym_x, dem_x):
        bond_lines.append(f"{left:.2f},{int(a)},{int(b)}")
    bond_path.write_text("\n".join(bond_lines) + "\n", encoding="utf-8")

    blue = "#0072B2"
    vermillion = "#D55E00"
    width_in = 180 / 25.4
    height_in = 148 / 25.4
    yahei = any("YaHei" in font.name for font in font_manager.fontManager.ttflist)

    with style_context("default", palette_name="okabe_ito_on_white"):
        if yahei:
            plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Arial", "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
        fig, axes = plt.subplots(
            2,
            2,
            figsize=(width_in, height_in),
            layout="constrained",
        )
        ax_fy, ax_fx, ax_depth, ax_x = axes.ravel()
        for ax in (ax_fy, ax_fx):
            ax.axvspan(0.06, 0.12, color="#000000", alpha=0.08, linewidth=0, zorder=0)
        ax_fy.plot(sym_ux, sym_fy, color=blue, linestyle="-", label="共生 FEM–DEM")
        ax_fy.plot(dem_ux, dem_fy, color=vermillion, linestyle="--", label="纯 DEM")
        ax_fx.plot(sym_ux, sym_fx, color=blue, linestyle="-")
        ax_fx.plot(dem_ux, dem_fx, color=vermillion, linestyle="--")
        ax_fy.set(xlabel="刀具位移 $U_x$ (m)", ylabel="竖向力 $F_y$ (kN)")
        ax_fx.set(xlabel="刀具位移 $U_x$ (m)", ylabel="水平约束力 $F_x$ (kN)")
        ax_fy.set_xlim(0, 0.125)
        ax_fx.set_xlim(0, 0.125)
        ax_fy.set_ylim(0, 75)
        ax_fx.set_ylim(-10, 1)
        ax_fy.legend(loc="upper left")
        ax_fy.text(0.09, 4, "稳定段", ha="center", va="bottom", fontsize=7, color="#333333")

        y_mm = LAYERS * 1000
        ypos = np.arange(len(LAYERS))
        ax_depth.barh(ypos - 0.18, sym_layers, height=0.36, color=blue, label="共生 FEM–DEM")
        ax_depth.barh(
            ypos + 0.18,
            dem_layers,
            height=0.36,
            color=vermillion,
            hatch="//",
            label="纯 DEM",
        )
        ax_depth.set_yticks(ypos, [f"{value:.1f}" for value in y_mm])
        ax_depth.set(xlabel="断键颗粒数", ylabel="层中心 $y$ (mm)")
        ax_depth.set_xlim(0, 90)
        ax_depth.legend(loc="lower right")

        x_pos = np.arange(len(sym_x))
        ax_x.bar(x_pos - 0.18, sym_x, width=0.36, color=blue, label="共生 FEM–DEM")
        ax_x.bar(
            x_pos + 0.18,
            dem_x,
            width=0.36,
            color=vermillion,
            hatch="//",
            label="纯 DEM",
        )
        ax_x.set_xticks(x_pos, [f"{value:.2f}" for value in edges[:-1]])
        ax_x.set(xlabel="分箱左端 $x$ (m)", ylabel="断键颗粒数")
        ax_x.set_ylim(0, max(int(sym_x.max()), int(dem_x.max())) + 12)
        ax_x.legend(loc="upper right")

        for ax, label in zip(axes.ravel(), "abcd"):
            ax.set_title(f"({label})", loc="left", fontweight="regular")

        report = export_figure(
            fig,
            OUT / "cutter_force_bonds",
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
                    str(SYM / "disc_cutter_roll_sym_iface2_e104_100k_st158-dem-bonds-100000.vtk"),
                    str(DEM / "disc_cutter_roll_dem_formal_100k_st158-dem-bonds-100000.vtk"),
                ],
                "transformations": [
                    "Fx and Fy divided by 1000 to convert N to kN; every monitor row retained",
                    "no smoothing or interpolation",
                    "broken particle = unique endpoint of a bond with broken=1 at step 100000",
                    "layer assignment: nearest center 0.0162+i*0.0056 m within 0.0028 m",
                    "x bins [0,0.14) m, width 0.02 m, left-closed right-open",
                ],
                "uncertainty": "window SD is the sample standard deviation of consecutive monitor samples, not a replicate SE",
                "missing_data": "no monitor rows excluded; particles outside the layer or x grid are counted in the caption, not dropped silently",
                "publisher": "unspecified; 180 mm width is a provisional double-column size",
            },
        )
        plt.close(fig)

    caption = OUT / "cutter_force_bonds_caption.txt"
    caption.write_text(
        "\n".join(
            [
                "图. 8.4.80 正式滚刀算例的力时程与终态断键分布。",
                "灰带为预先规定的稳定段 Ux = 0.060–0.120 m。曲线使用监测表的全部样本，未平滑。",
                f"稳定段样本数：共生 {stats['sym_n']}，纯 DEM {stats['dem_n']}。",
                (
                    f"Fy 均值 {stats['sym_fy_mean']:.3f} kN 对 {stats['dem_fy_mean']:.3f} kN，"
                    f"相对误差 {100 * stats['fy_rel_error']:.2f}%。"
                ),
                (
                    f"Fy 范围：共生 {stats['sym_fy_min']:.3f}–{stats['sym_fy_max']:.3f} kN，"
                    f"纯 DEM {stats['dem_fy_min']:.3f}–{stats['dem_fy_max']:.3f} kN。"
                ),
                (
                    f"Fy 的时间序列样本标准差：共生 {stats['sym_fy_sd']:.3f} kN，"
                    f"纯 DEM {stats['dem_fy_sd']:.3f} kN。这不是重复试验的标准误。"
                ),
                (
                    f"Fx 窗口均值：共生 {stats['sym_fx_mean']:.3f} kN，"
                    f"纯 DEM {stats['dem_fx_mean']:.3f} kN。Fx 是强制运动的约束反力。"
                ),
                (
                    f"第 100000 步断键颗粒：共生 {stats['sym_broken_particles']}，"
                    f"纯 DEM {stats['dem_broken_particles']}。"
                ),
                (
                    f"未能归入 16.2–72.2 mm 层的断键颗粒：共生 {stats['sym_unassigned']}，"
                    f"纯 DEM {stats['dem_unassigned']}。"
                ),
                (
                    f"x < 0 的断键颗粒：共生 {stats['sym_x_below_0']}，纯 DEM {stats['dem_x_below_0']}；"
                    f"x ≥ 0.14 m：共生 {stats['sym_x_above_0p14']}，纯 DEM {stats['dem_x_above_0p14']}。"
                ),
                "期刊、栏宽和投稿阶段尚未指定。180 mm 宽度只是暂定的双栏尺寸。",
                f"导出：{report['outputs']}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print("rel_error", f"{100 * rel:.4f}")
    print("unassigned", sym_unassigned, dem_unassigned)
    print("x_below", sym_below, dem_below, "x_above", sym_above, dem_above)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
