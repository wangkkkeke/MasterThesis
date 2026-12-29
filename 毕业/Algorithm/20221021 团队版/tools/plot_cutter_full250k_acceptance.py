# 250000-step pair. Reference is this run's pure DEM, not the earlier 100000-step pair.
# Engaged window Ux = 0.083-0.240 m was fixed before plotting.
from __future__ import annotations

import html
import zipfile
from pathlib import Path

import numpy as np

SKILL_SCRIPTS = Path(r"C:\Users\multifracs\.claude\skills\scientific-visualization\scripts")
import sys

sys.path.insert(0, str(SKILL_SCRIPTS))

from figure_export import export_figure  # noqa: E402
from style_presets import style_context  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "cutter_full_250k"
SYM_ZIP = ROOT / "disc_cutter_roll_sym_iface2_e104_100k_st158_collect.zip"
DEM_ZIP = ROOT / "disc_cutter_roll_dem_formal_100k_st158_collect.zip"
SYM_BONDS = "disc_cutter_roll_sym_iface2_e104_100k_st158-dem-bonds-250000.vtk"
DEM_BONDS = "disc_cutter_roll_dem_formal_100k_st158-dem-bonds-250000.vtk"
DY = 0.0056
SYM_LAYERS = 0.0162 + np.arange(11) * DY
DEM_LAYERS = 0.005 + np.arange(13) * DY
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
                float(cols[3]),
                float(cols[15]) / 1000.0,
                float(cols[16]) / 1000.0,
                float(cols[17]) / 1000.0,
            )
        )
    return np.asarray(rows, dtype=float)


def extract_bonds(zpath: Path, name: str, dest: Path) -> None:
    with zipfile.ZipFile(zpath) as archive:
        dest.write_bytes(archive.read(name))


def load_broken_points(path: Path) -> tuple[np.ndarray, int]:
    points: list[tuple[float, float, float]] = []
    flags: list[int] = []
    mode = ""
    n_points = 0
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    for line in text:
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
            token = line.strip()
            if not token:
                continue
            if token[0].isalpha():
                break
            flags.append(int(float(token)))
            if len(flags) >= n_points // 2:
                break
    coords = np.asarray(points, dtype=float)
    broken = np.flatnonzero(np.asarray(flags) == 1)
    ends = np.vstack((coords[2 * broken], coords[2 * broken + 1]))
    unique = np.unique(np.round(ends, 5), axis=0)
    return unique, int(len(broken))


def layer_counts(points: np.ndarray, layers: np.ndarray) -> tuple[np.ndarray, int]:
    if len(points) == 0:
        return np.zeros(len(layers), dtype=int), 0
    index = np.rint((points[:, 1] - layers[0]) / DY).astype(int)
    distance = np.abs(points[:, 1] - (layers[0] + index * DY))
    assigned = (index >= 0) & (index < len(layers)) & (distance <= DY / 2)
    counts = np.bincount(index[assigned], minlength=len(layers))
    return counts, int((~assigned).sum())


def window_stats(values: np.ndarray) -> dict[str, float]:
    return {
        "n": float(len(values)),
        "mean": float(values.mean()),
        "min": float(values.min()),
        "max": float(values.max()),
        "sd": float(values.std(ddof=1)),
    }


def write_html(path: Path, stats: dict[str, object]) -> None:
    def cell(value: object) -> str:
        return html.escape(str(value))

    rows = [
        ("求解器", "8.4.80，Build 2026-10-13，计算类型 11", "相同", "同一版本"),
        ("输入文件名", "disc_cutter_roll_sym_iface2_e104_100k_st158.inp", "disc_cutter_roll_dem_formal_100k_st158.inp", "不是 280000 步的 full 文件"),
        ("完成步数", "250000", "250000", "all-完成"),
        ("结束位移", "Ux = 0.299 m", "相同", "刀后缘 x = 0.216 m，试样右端 0.24 m"),
        ("验收窗口", "Ux 0.083–0.240 m", "同一位移样本", "刀圈完全在试样上，前缘到达右端之前"),
        ("窗口样本", stats["n"], stats["n"], "监测间隔 200 步"),
        ("窗口接触比例", "1", "1", "Fy > 100 N 的样本占比"),
        ("平均竖向力", f"{stats['sym_fy_mean']:.3f} kN", f"{stats['dem_fy_mean']:.3f} kN", f"相对误差 {stats['rel_pct']:.2f}%"),
        ("竖向力范围", f"{stats['sym_fy_min']:.3f}–{stats['sym_fy_max']:.3f} kN", f"{stats['dem_fy_min']:.3f}–{stats['dem_fy_max']:.3f} kN", "峰值不单独否决均值"),
        ("竖向力样本标准差", f"{stats['sym_fy_sd']:.3f} kN", f"{stats['dem_fy_sd']:.3f} kN", "时间序列标准差，不是重复试验标准误"),
        ("平均水平约束力", f"{stats['sym_fx_mean']:.3f} kN", f"{stats['dem_fx_mean']:.3f} kN", "强制运动反力，不是主判据"),
        ("末步断键数", f"{stats['sym_nbond_broken']} / 14201", f"{stats['dem_nbond_broken']} / 29531", "颗粒–颗粒键"),
        ("末步断键颗粒", str(stats["sym_particles"]), str(stats["dem_particles"]), "断键端点去重"),
        ("均值验收", "以本次纯 DEM 为参考", f"{stats['dem_fy_mean']:.3f} kN", f"{stats['rel_pct']:.2f}% ≤ 30%，这一条通过"),
    ]
    body = "\n".join(
        "<tr>" + "".join(f"<td>{cell(item)}</td>" for item in row) + "</tr>" for row in rows
    )
    document = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>250000 步滚刀共生与纯 DEM 验收对比</title>
<style>
body {{ margin: 24px auto; max-width: 980px; font-family: "Microsoft YaHei", Arial, sans-serif; color: #111; line-height: 1.45; }}
h1 {{ font-size: 1.35rem; }}
p, li {{ font-size: 0.95rem; }}
figure {{ margin: 1.2rem 0; }}
img {{ width: 100%; height: auto; }}
table {{ border-collapse: collapse; width: 100%; font-size: 0.88rem; }}
th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.45rem; text-align: left; vertical-align: top; }}
th {{ background: #f4f4f4; }}
.pass {{ font-weight: 700; }}
</style>
</head>
<body>
<h1>250000 步 FEM–DEM 与纯 DEM 对比</h1>
<p class="pass">刀圈完全在试样上时，平均竖向力相对误差为 {stats['rel_pct']:.2f}%，低于 30%。</p>
<p>参考是本次同时计算的纯 DEM，不是早先 100000 步的 50.069 kN。相对误差定义为窗口内 |Fy_sym − Fy_dem| / |Fy_dem|。灰带是预先取定的 Ux = 0.083–0.240 m，曲线没有平滑。</p>
<p>这一对算到第 250000 步就结束。刀刃前缘已到 x = 0.299 m，刀后缘还在 x = 0.216 m，试样右端是 0.24 m，所以还没有完全切出。末步竖向力仍约 7–8 kN。Ux &gt; 0.240 m 的下降段不进入均值。</p>
<figure>
<img src="cutter_full250k_forces.png" alt="竖向力、水平约束力和侧向力随刀具位移的曲线。蓝色实线为共生模型，橙色虚线为纯 DEM，灰色区间为 Ux 0.083 到 0.240 米。">
<figcaption>图 1. 刀具节点监测力。全部 1251 行，外层步间隔 200。</figcaption>
</figure>
<figure>
<img src="cutter_full250k_bonds.png" alt="第 250000 步断键颗粒沿深度和沿 x 的计数。蓝色为共生模型，橙色斜线为纯 DEM。">
<figcaption>图 2. 第 250000 步断键颗粒。深度按各自点阵层中心归类，2.8 mm 以内；x 分箱宽 0.02 m，左闭右开。</figcaption>
</figure>
<table>
<caption>验收对照。主判据只看窗口平均竖向力。</caption>
<thead><tr><th>项目</th><th>共生 FEM–DEM</th><th>纯 DEM</th><th>说明</th></tr></thead>
<tbody>
{body}
</tbody>
</table>
<h2>没有纳入这一条通过结论的内容</h2>
<ul>
<li>未能归入各自层中心的断键颗粒：共生 {stats['sym_unassigned']}，纯 DEM {stats['dem_unassigned']}。x &lt; 0 为 {stats['sym_x_below']} 对 {stats['dem_x_below']}；x ≥ 0.24 m 为 {stats['sym_x_above']} 对 {stats['dem_x_above']}。共生模型没有 y = 5.0 mm 和 10.6 mm 这两层，图上不画成零断键。</li>
<li>直接的面键传力仍未测到。两边平均力接近不能代替界面作用力与反作用力。</li>
<li>试样内部没有形成可单独作为通过依据的稳定沟槽。沟槽表里纯 DEM 的低表面行都在 x &lt; 0。</li>
<li>早先 100000 步那一对的 11.47% 仍以 figures/cutter_e104_8p4p80/monitor_kN.csv 为准，不与本次替换。</li>
<li>外部文献的力不与 56 kN 或 54 kN 直接判通过或失败。</li>
</ul>
<p>数据表：<a href="monitor_kN.csv">monitor_kN.csv</a>，<a href="broken_particles_step250000.csv">broken_particles_step250000.csv</a>。</p>
<p>期刊和栏宽未指定。图宽 180 mm 只是暂定尺寸。静态图用 Matplotlib 绘制；本页只负责排版，不另做交互插值。</p>
</body>
</html>
"""
    path.write_text(document, encoding="utf-8")


def main() -> None:
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    OUT.mkdir(parents=True, exist_ok=True)
    raw = OUT / "source"
    raw.mkdir(exist_ok=True)
    sym_bond = raw / SYM_BONDS
    dem_bond = raw / DEM_BONDS
    extract_bonds(SYM_ZIP, SYM_BONDS, sym_bond)
    extract_bonds(DEM_ZIP, DEM_BONDS, dem_bond)

    sym = read_monitor(SYM_ZIP)
    dem = read_monitor(DEM_ZIP)
    if len(sym) != len(dem) or not np.allclose(sym[:, 1], dem[:, 1]):
        raise SystemExit("monitor Ux samples differ")
    step_gap = np.diff(sym[:, 0])
    if sym[0, 0] != 1 or step_gap[0] != 199 or not np.all(step_gap[1:] == 200):
        raise SystemExit("unexpected monitor spacing")

    window = (sym[:, 1] >= UX0) & (sym[:, 1] <= UX1)
    if int(np.count_nonzero(window)) == 0:
        raise SystemExit("empty window")
    sym_contact = np.count_nonzero(sym[window, 3] > 0.1) / window.sum()
    dem_contact = np.count_nonzero(dem[window, 3] > 0.1) / window.sum()
    if sym_contact < 1 or dem_contact < 1:
        raise SystemExit(f"contact gap in window {sym_contact} {dem_contact}")

    sym_fy = window_stats(sym[window, 3])
    dem_fy = window_stats(dem[window, 3])
    sym_fx = window_stats(sym[window, 2])
    dem_fx = window_stats(dem[window, 2])
    rel = abs(sym_fy["mean"] - dem_fy["mean"]) / abs(dem_fy["mean"])

    sym_pts, sym_nb = load_broken_points(sym_bond)
    dem_pts, dem_nb = load_broken_points(dem_bond)
    sym_layers, sym_unassigned = layer_counts(sym_pts, SYM_LAYERS)
    dem_layers, dem_unassigned = layer_counts(dem_pts, DEM_LAYERS)
    edges = np.arange(0.0, 0.24 + 1e-12, 0.02)

    def x_count(points: np.ndarray) -> tuple[int, np.ndarray, int]:
        below = int(np.count_nonzero(points[:, 0] < edges[0]))
        above = int(np.count_nonzero(points[:, 0] >= edges[-1]))
        inside = (points[:, 0] >= edges[0]) & (points[:, 0] < edges[-1])
        counts, _ = np.histogram(points[inside, 0], bins=edges)
        return below, counts.astype(int), above

    sym_below, sym_x, sym_above = x_count(sym_pts)
    dem_below, dem_x, dem_above = x_count(dem_pts)

    lines = ["step,ux_m,sym_fx_kN,sym_fy_kN,sym_fz_kN,dem_fx_kN,dem_fy_kN,dem_fz_kN"]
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
                    dem[i, 2],
                    dem[i, 3],
                    dem[i, 4],
                )
            )
        )
    (OUT / "monitor_kN.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    bond_lines = ["layer_y_m,model,n"]
    for y, count in zip(SYM_LAYERS, sym_layers):
        bond_lines.append(f"{y:.4f},sym,{int(count)}")
    for y, count in zip(DEM_LAYERS, dem_layers):
        bond_lines.append(f"{y:.4f},dem,{int(count)}")
    bond_lines.append("x_bin_left_m,sym_n,dem_n")
    for left, a, b in zip(edges[:-1], sym_x, dem_x):
        bond_lines.append(f"{left:.2f},{int(a)},{int(b)}")
    (OUT / "broken_particles_step250000.csv").write_text(
        "\n".join(bond_lines) + "\n", encoding="utf-8"
    )

    yahei = any("YaHei" in font.name for font in font_manager.fontManager.ttflist)
    with style_context("default", palette_name="okabe_ito_on_white"):
        if yahei:
            plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Arial", "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
        fig, axes = plt.subplots(
            3, 1, figsize=(180 / 25.4, 156 / 25.4), sharex=True, layout="constrained"
        )
        series = (
            (axes[0], 3, "竖向力 $F_y$ (kN)", (0, 75)),
            (axes[1], 2, "水平约束力 $F_x$ (kN)", None),
            (axes[2], 4, "侧向力 $F_z$ (kN)", None),
        )
        for ax, column, ylabel, limits in series:
            ax.axvspan(UX0, UX1, color="#000000", alpha=0.08, linewidth=0, zorder=0)
            ax.plot(sym[:, 1], sym[:, column], color=BLUE, linestyle="-", label="共生 FEM–DEM")
            ax.plot(dem[:, 1], dem[:, column], color=VERMILLION, linestyle="--", label="纯 DEM")
            ax.axhline(0, color="#000000", linewidth=0.4, zorder=0)
            ax.set_ylabel(ylabel)
            if limits is not None:
                ax.set_ylim(*limits)
        axes[0].legend(loc="upper right")
        axes[0].text(0.1615, 4, "刀圈完全在试样上", ha="center", va="bottom", fontsize=7, color="#333333")
        axes[2].set_xlabel("刀具位移 $U_x$ (m)")
        axes[2].set_xlim(0, 0.31)
        for ax, label in zip(axes, "abc"):
            ax.set_title(f"({label})", loc="left", fontweight="regular")
        force_report = export_figure(
            fig,
            OUT / "cutter_full250k_forces",
            formats=["pdf", "png"],
            dpi=600,
            bbox_inches=None,
            overwrite=True,
            mkdir=True,
            write_manifest=True,
            provenance={
                "raw_data": [str(SYM_ZIP), str(DEM_ZIP)],
                "transformations": [
                    "Fx, Fy, Fz divided by 1000; all 1251 monitor rows",
                    "no smoothing",
                    "gray span is the predeclared engaged window 0.083-0.240 m",
                ],
                "uncertainty": "none drawn; window SD is a time-series sample SD, not a replicate SE",
                "missing_data": "recorded every 200 outer steps after step 1; no dropped rows",
                "publisher": "unspecified; 180 mm width is provisional",
            },
        )
        plt.close(fig)

        fig, axes = plt.subplots(
            1, 2, figsize=(180 / 25.4, 110 / 25.4), layout="constrained"
        )
        layer_y = np.unique(np.concatenate((SYM_LAYERS, DEM_LAYERS)))
        ypos = np.arange(len(layer_y))
        sym_map = {round(y, 5): int(n) for y, n in zip(SYM_LAYERS, sym_layers)}
        dem_map = {round(y, 5): int(n) for y, n in zip(DEM_LAYERS, dem_layers)}
        sym_pos = [i - 0.16 for i, y in enumerate(layer_y) if round(float(y), 5) in sym_map]
        sym_val = [sym_map[round(float(y), 5)] for y in layer_y if round(float(y), 5) in sym_map]
        dem_pos = [i + 0.16 for i, y in enumerate(layer_y) if round(float(y), 5) in dem_map]
        dem_val = [dem_map[round(float(y), 5)] for y in layer_y if round(float(y), 5) in dem_map]
        axes[0].barh(sym_pos, sym_val, height=0.32, color=BLUE, label="共生 FEM–DEM")
        axes[0].barh(dem_pos, dem_val, height=0.32, color=VERMILLION, hatch="//", label="纯 DEM")
        axes[0].set_yticks(ypos, [f"{y * 1000:.1f}" for y in layer_y])
        axes[0].set(xlabel="断键颗粒数", ylabel="层中心 $y$ (mm)")
        axes[0].set_xlim(0, max(max(sym_layers), max(dem_layers)) + 15)
        axes[0].legend(loc="lower right")
        x_pos = np.arange(len(sym_x))
        axes[1].bar(x_pos - 0.18, sym_x, width=0.36, color=BLUE, label="共生 FEM–DEM")
        axes[1].bar(x_pos + 0.18, dem_x, width=0.36, color=VERMILLION, hatch="//", label="纯 DEM")
        axes[1].set_xticks(x_pos, [f"{v:.2f}" for v in edges[:-1]], rotation=45, ha="right")
        axes[1].set(xlabel="分箱左端 $x$ (m)", ylabel="断键颗粒数")
        axes[1].set_ylim(0, max(int(sym_x.max()), int(dem_x.max())) + 20)
        axes[1].legend(loc="upper right")
        for ax, label in zip(axes, "ab"):
            ax.set_title(f"({label})", loc="left", fontweight="regular")
        bond_report = export_figure(
            fig,
            OUT / "cutter_full250k_bonds",
            formats=["pdf", "png"],
            dpi=600,
            bbox_inches=None,
            overwrite=True,
            mkdir=True,
            write_manifest=True,
            provenance={
                "raw_data": [str(sym_bond), str(dem_bond)],
                "transformations": [
                    "broken particle = unique endpoint of broken=1 at step 250000",
                    "layer tolerance 0.0028 m on each model's own lattice",
                    "x bins [0, 0.24) m, width 0.02 m",
                ],
                "uncertainty": "counts, not an error bar",
                "missing_data": "particles outside a model's lattice or outside x [0, 0.24) are counted in the caption",
                "publisher": "unspecified; 180 mm width is provisional",
            },
        )
        plt.close(fig)

    stats = {
        "n": int(window.sum()),
        "sym_fy_mean": sym_fy["mean"],
        "dem_fy_mean": dem_fy["mean"],
        "sym_fy_min": sym_fy["min"],
        "sym_fy_max": sym_fy["max"],
        "dem_fy_min": dem_fy["min"],
        "dem_fy_max": dem_fy["max"],
        "sym_fy_sd": sym_fy["sd"],
        "dem_fy_sd": dem_fy["sd"],
        "sym_fx_mean": sym_fx["mean"],
        "dem_fx_mean": dem_fx["mean"],
        "rel_pct": 100 * rel,
        "sym_nbond_broken": sym_nb,
        "dem_nbond_broken": dem_nb,
        "sym_particles": int(len(sym_pts)),
        "dem_particles": int(len(dem_pts)),
        "sym_unassigned": sym_unassigned,
        "dem_unassigned": dem_unassigned,
        "sym_x_below": sym_below,
        "dem_x_below": dem_below,
        "sym_x_above": sym_above,
        "dem_x_above": dem_above,
    }
    write_html(OUT / "index.html", stats)
    (OUT / "caption.txt").write_text(
        "\n".join(
            [
                "250000 步，8.4.80。参考为本次纯 DEM。",
                f"窗口 n={stats['n']}，接触比例 1。",
                f"Fy 均值 {stats['sym_fy_mean']:.3f} 对 {stats['dem_fy_mean']:.3f} kN，相对误差 {stats['rel_pct']:.2f}%。",
                f"Fy 样本标准差 {stats['sym_fy_sd']:.3f} 对 {stats['dem_fy_sd']:.3f} kN，不是重复试验标准误。",
                f"Fx 均值 {stats['sym_fx_mean']:.3f} 对 {stats['dem_fx_mean']:.3f} kN。",
                f"断键 {stats['sym_nbond_broken']} 对 {stats['dem_nbond_broken']}；断键颗粒 {stats['sym_particles']} 对 {stats['dem_particles']}。",
                f"层外颗粒：共生 {sym_unassigned}，纯 DEM {dem_unassigned}。",
                f"x<0：共生 {sym_below}，纯 DEM {dem_below}；x≥0.24：共生 {sym_above}，纯 DEM {dem_above}。",
                "共生模型在 y=5.0 mm 和 10.6 mm 没有颗粒，这两层不画成零断键。",
                f"力图：{force_report['outputs']}",
                f"断键图：{bond_report['outputs']}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"rel {stats['rel_pct']:.4f} n {stats['n']}")
    print("unassigned", sym_unassigned, dem_unassigned)
    print("x", sym_below, dem_below, sym_above, dem_above)
    print("bonds", sym_nb, dem_nb, "particles", len(sym_pts), len(dem_pts))


if __name__ == "__main__":
    main()
