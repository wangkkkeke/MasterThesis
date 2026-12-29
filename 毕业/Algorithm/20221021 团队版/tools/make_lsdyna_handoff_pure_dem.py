# Build the LS-DYNA comparison handoff for the pure-DEM full traverse.
from __future__ import annotations

import csv
import html
import shutil
import zipfile
from pathlib import Path

import numpy as np

SKILL_SCRIPTS = Path(r"C:\Users\multifracs\.claude\skills\scientific-visualization\scripts")
import sys

sys.path.insert(0, str(SKILL_SCRIPTS))

from figure_export import export_figure  # noqa: E402
from style_presets import style_context  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "handoff_lsdyna_pure_dem_full250k"
ZIP = ROOT / "disc_cutter_roll_dem_formal_100k_st158_collect.zip"
HEALTH = ROOT / "disc_cutter_roll_dem_formal_100k_st158_health.txt"
INP_FULL = ROOT / "disc_cutter_roll_dem_formal_full_st158.inp"
INP_RUN = ROOT / "disc_cutter_roll_dem_formal_100k_st158.inp"
BLUE = "#0072B2"
UX0 = 0.083
UX1 = 0.240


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


def write_lattice(path: Path) -> None:
    xs = 0.0052 + np.arange(42) * 0.0056
    ys = 0.005 + np.arange(13) * 0.0056
    zs = -0.0504 + np.arange(19) * 0.0056
    lines = ["id,x_m,y_m,z_m,r_m,ifix"]
    pid = 0
    for y in ys:
        for z in zs:
            for x in xs:
                ifix = 1 if abs(y - 0.005) < 1e-12 else 0
                lines.append(f"{pid},{x:.10f},{y:.10f},{z:.10f},0.0028,{ifix}")
                pid += 1
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if pid != 10374:
        raise SystemExit(f"lattice count {pid}")


def main() -> None:
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    data_dir = OUT / "01_data"
    fig_dir = OUT / "02_figures"
    src_dir = OUT / "03_source"
    data_dir.mkdir()
    fig_dir.mkdir()
    src_dir.mkdir()

    dem = read_monitor(ZIP)
    window = (dem[:, 2] >= UX0) & (dem[:, 2] <= UX1)
    contact = dem[window, 4] > 0.1
    if not np.all(contact):
        raise SystemExit("window has contact gaps")
    fy = dem[window, 4]
    fx = dem[window, 3]
    fz = dem[window, 5]
    t0 = float(dem[window, 1][0])
    t1 = float(dem[window, 1][-1])
    stats = {
        "n": int(window.sum()),
        "fy_mean": float(fy.mean()),
        "fy_min": float(fy.min()),
        "fy_max": float(fy.max()),
        "fy_sd": float(fy.std(ddof=1)),
        "fx_mean": float(fx.mean()),
        "fx_min": float(fx.min()),
        "fx_max": float(fx.max()),
        "fx_sd": float(fx.std(ddof=1)),
        "fz_mean": float(fz.mean()),
        "t0": t0,
        "t1": t1,
        "ux_end": float(dem[-1, 2]),
        "t_end": float(dem[-1, 1]),
        "step_end": int(dem[-1, 0]),
        "fy_end": float(dem[-1, 4]),
        "fx_end": float(dem[-1, 3]),
    }

    # monitor tables
    with (data_dir / "dem_monitor_force.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "step",
                "t_mech_s",
                "Ux_m",
                "Fx_kN",
                "Fy_kN",
                "Fz_kN",
                "in_engaged_window",
            ]
        )
        for row in dem:
            writer.writerow(
                [
                    f"{row[0]:.0f}",
                    f"{row[1]:.8e}",
                    f"{row[2]:.8e}",
                    f"{row[3]:.8e}",
                    f"{row[4]:.8e}",
                    f"{row[5]:.8e}",
                    int(UX0 <= row[2] <= UX1),
                ]
            )
    with (data_dir / "dem_window_summary.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["item", "value", "unit", "note"])
        rows = [
            ("solver", "FemDem 8.4.80 Build 2026-10-13", "", "type 11, Tesla V100"),
            ("run_input_name", "disc_cutter_roll_dem_formal_100k_st158.inp", "", "actual console input"),
            ("completed_outer_steps", stats["step_end"], "", "all-完成"),
            ("window_Ux_min", UX0, "m", "cutter fully on specimen"),
            ("window_Ux_max", UX1, "m", "before leading edge exits xmax"),
            ("window_t_min", stats["t0"], "s", "recorded t_mech of first window sample"),
            ("window_t_max", stats["t1"], "s", "recorded t_mech of last window sample"),
            ("window_n", stats["n"], "", "monitor every 200 steps"),
            ("window_contact_frac", 1.0, "", "Fy > 0.1 kN"),
            ("Fy_mean", stats["fy_mean"], "kN", "PRIMARY reference"),
            ("Fy_min", stats["fy_min"], "kN", ""),
            ("Fy_max", stats["fy_max"], "kN", "peak is auxiliary only"),
            ("Fy_sample_sd", stats["fy_sd"], "kN", "time-series SD, not replicate SE"),
            ("Fx_mean", stats["fx_mean"], "kN", "kinematic constraint reaction"),
            ("Fx_min", stats["fx_min"], "kN", ""),
            ("Fx_max", stats["fx_max"], "kN", ""),
            ("Fx_sample_sd", stats["fx_sd"], "kN", ""),
            ("Fz_mean", stats["fz_mean"], "kN", ""),
            ("end_Ux", stats["ux_end"], "m", "not full exit"),
            ("end_t", stats["t_end"], "s", ""),
            ("end_Fy", stats["fy_end"], "kN", "still in contact"),
            ("end_Fx", stats["fx_end"], "kN", ""),
            ("pass_band", 0.30, "", "|mean_LS-DYNA - mean_DEM|/|mean_DEM|"),
        ]
        writer.writerows(rows)

    write_lattice(data_dir / "particle_lattice_centers.csv")
    shutil.copy2(HEALTH, data_dir / "dem_health.txt")
    with zipfile.ZipFile(ZIP) as archive:
        archive.extract("zMonitor-Node-cutter.csv", path=data_dir)
        (data_dir / "zMonitor-Node-cutter.csv").replace(
            data_dir / "zMonitor-Node-cutter_raw.csv"
        )
        for name in archive.namelist():
            if name.startswith("zConsolePrint"):
                archive.extract(name, path=data_dir)
                break

    # compact parameter sheet
    params = """LS-DYNA 对比包：纯 DEM 滚刀破岩（cutter_full_250k 中的纯离散元侧）
生成目录：handoff_lsdyna_pure_dem_full250k
请勿与共生 FEM–DEM 混淆。

一、本次参考结果（FemDem）
求解器：8.4.80，Build 2026-10-13，CalulationType 11，Tesla V100
实际输入文件名：disc_cutter_roll_dem_formal_100k_st158.inp
完成外层步：250000（console all-完成）
结束位移：Ux = 0.299094 m；机械时间 t = 0.100 s
主参考：窗口 Ux = 0.083–0.240 m 内平均竖向力 Fy = 53.913 kN
窗口样本：n = 657，接触比例 = 1
同窗 Fx 均值 = -2.437 kN（强制运动约束反力，不是主判据）
同窗 Fy 范围 = 46.544–63.397 kN；时间序列样本标准差 = 3.749 kN（不是重复试验标准误）
相对误差定义：|Fy_bar_LSDYNA - Fy_bar_DEM| / |Fy_bar_DEM|
建议通过线：相对误差 ≤ 30%（仅对窗口平均 Fy）
说明：刀圈尚未完全切出试样；Ux > 0.240 m 的下降段不要并进均值。

二、试样与颗粒
试样包围盒：x ∈ [0, 0.24] m，y ∈ [0, 0.075] m，z ∈ [-0.055, 0.055] m
点阵：规则简单立方，d = 5.6 mm，r = 2.8 mm
颗粒数：10374 = 42 × 13 × 19
x 中心：0.0052 … 0.2348 m，步长 0.0056 m
y 中心：0.005 … 0.0722 m，步长 0.0056 m；顶面恰好 0.075 m
z 中心：-0.0504 … 0.0504 m，步长 0.0056 m
边界：仅底面颗粒层 ifix = 1（y = 0.005 m）；四周未固定
颗粒中心表：01_data/particle_lattice_centers.csv

三、滚刀运动（必须一致）
刀圈半径 R = 0.216 m
初始运动中心：(-0.04136895172, 0.28699442388, 0) m
平动速度：vx = +3 m/s，vy = vz = 0
角速度：omega = -13.888889 rad/s（绕 z，纯滚动关系 omega = -vx/R）
贯入深度：约 4.006 mm（试样顶面 y = 0.075 相对刀缘）
接触半宽（几何）：约 41.4 mm
边界卡：*FixBoundary=cutter 行
4,-13.888889,-0.04136895172,0.28699442388,0,3,-1,3,
刀具材料（连续体网格）：rho = 7800，E = 2e9 Pa，nu = 0.3
坐标系：x 沿推进，y 向上，z 横向；Fy 向上为正的监测分量

四、DEM 材料与粘结
*MaterialParticle：
3,2300,1.0,-3,0.0056,3.2e8,-6,1.6e7,0.577,-9,0.2,1.5811e7,0.2,-13,...
含义：
rho = 2300 kg/m3
v = 1.0（仅颗粒–颗粒粘结，无 FEM 面键）
d = 0.0056 m
kn = 3.2e8 N/m
kt = 1.6e7 N/m
mu = 0.577
zeta = 0.2
sig_t = 1.5811e7 Pa
cfl = 0.2
tau_s = sig_t（列 -13）
粘结法向刚度：k_bond = kn * pi * d / 4
抗拉极限：Ft,c = sig_t * A，A = pi * d^2 / 4
刀–颗粒接触使用同一 kn、kt、mu（罚接触路径）
节点阻尼卡：*DampNode 2,0,0.25,（不是节点 2）

五、时间积分
外层 TimeStepSize 中物理 dt = 4e-7 s（第 8 列）
DEM 子步：内部 CFL 自动；本算例约 3.25e-7 s
监测频率：每 200 外层步
本参考跑到 250000 步；另有完整切出输入 disc_cutter_roll_dem_formal_full_st158.inp（*step 280000），未作为本包参考均值

六、请 LS-DYNA 侧对齐的建模约定
1. 使用粘结球颗粒 DEM，或声明并量化与粘结 DEM 的等效关系；不要用无标定的连续体直接对 53.913 kN。
2. 刀为刚体或近似刚体，强制同样的 vx 与 omega，不要改成恒定推力加载。
3. 试样尺寸、点阵间距、底面固定与四周自由保持一致。
4. 输出刀上合力 Fx、Fy、Fz 与位移 Ux 或机械时间 t；符号约定与本包一致。
5. 主对比只用窗口平均 Fy；同时提交完整 Fy(Ux) 或 Fy(t) 曲线。
6. 峰值、Fz、沟槽深度为辅助信息。
7. 若时间步或接触刚度必须改，请在报告中单列，并说明是否仍声称参数等价。

七、本包文件
00_readme.txt（本文件）
01_data/dem_monitor_force.csv
01_data/dem_window_summary.csv
01_data/particle_lattice_centers.csv
01_data/dem_health.txt
01_data/zMonitor-Node-cutter_raw.csv
01_data/zConsolePrint-*.dat
02_figures/dem_forces_Ux.*
02_figures/dem_forces_time.*
03_source/disc_cutter_roll_dem_formal_100k_st158.inp（实际计算输入的副本）
03_source/disc_cutter_roll_dem_formal_full_st158.inp（280000 步完整切出输入，可选）
index.html
"""
    (OUT / "00_readme.txt").write_text(params, encoding="utf-8")

    # copy inps (may be large; copy)
    shutil.copy2(INP_RUN, src_dir / INP_RUN.name)
    if INP_FULL.exists():
        shutil.copy2(INP_FULL, src_dir / INP_FULL.name)

    yahei = any("YaHei" in font.name for font in font_manager.fontManager.ttflist)
    with style_context("default", palette_name="okabe_ito_on_white"):
        if yahei:
            plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Arial", "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False

        def plot_force(x, xlabel, span, span_label, stem):
            fig, axes = plt.subplots(
                3, 1, figsize=(180 / 25.4, 156 / 25.4), sharex=True, layout="constrained"
            )
            series = (
                (axes[0], dem[:, 4], "竖向力 $F_y$ (kN)", (0, 75)),
                (axes[1], dem[:, 3], "水平约束力 $F_x$ (kN)", None),
                (axes[2], dem[:, 5], "侧向力 $F_z$ (kN)", None),
            )
            for ax, y, ylabel, limits in series:
                ax.axvspan(span[0], span[1], color="#000000", alpha=0.08, linewidth=0, zorder=0)
                ax.plot(x, y, color=BLUE, linestyle="-")
                ax.axhline(0, color="#000000", linewidth=0.4, zorder=0)
                ax.set_ylabel(ylabel)
                if limits is not None:
                    ax.set_ylim(*limits)
            axes[0].text(
                (span[0] + span[1]) / 2,
                4,
                span_label,
                ha="center",
                va="bottom",
                fontsize=7,
                color="#333333",
            )
            axes[2].set_xlabel(xlabel)
            for ax, label in zip(axes, "abc"):
                ax.set_title(f"({label})", loc="left", fontweight="regular")
            report = export_figure(
                fig,
                fig_dir / stem,
                formats=["pdf", "png"],
                dpi=600,
                bbox_inches=None,
                overwrite=True,
                mkdir=True,
                write_manifest=True,
                provenance={
                    "raw_data": [str(ZIP)],
                    "transformations": [
                        "pure DEM only; forces /1000 to kN",
                        "no smoothing",
                        "gray span is predeclared engaged window",
                    ],
                    "uncertainty": "none",
                    "missing_data": "monitor every 200 outer steps after step 1",
                    "publisher": "unspecified; 180 mm provisional",
                },
            )
            plt.close(fig)
            return report

        plot_force(
            dem[:, 2],
            "刀具位移 $U_x$ (m)",
            (UX0, UX1),
            "验收窗 $U_x$ 0.083–0.240 m",
            "dem_forces_Ux",
        )
        plot_force(
            dem[:, 1],
            "机械时间 $t$ (s)",
            (t0, t1),
            f"对应 $U_x$ 0.083–0.240 m",
            "dem_forces_time",
        )

    page = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<title>LS-DYNA 对比包：纯 DEM 滚刀</title>
<style>
body {{ max-width: 960px; margin: 24px auto; font-family: "Microsoft YaHei", Arial, sans-serif; line-height: 1.45; color: #111; }}
table {{ border-collapse: collapse; width: 100%; font-size: 0.9rem; }}
th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; text-align: left; vertical-align: top; }}
th {{ background: #f4f4f4; }}
img {{ width: 100%; height: auto; }}
code {{ font-size: 0.9em; }}
</style>
</head>
<body>
<h1>LS-DYNA 对比包：纯 DEM</h1>
<p>本包只含 <strong>纯离散元</strong>滚刀算例，用于与 LS-DYNA 对齐验证。不要与共生 FEM–DEM 混用。</p>
<p><strong>主参考：</strong>窗口 Ux = 0.083–0.240 m 平均竖向力
<strong>{stats['fy_mean']:.3f} kN</strong>（FemDem 8.4.80，250000 步）。</p>
<table>
<thead><tr><th>项目</th><th>数值</th></tr></thead>
<tbody>
<tr><td>求解器 / 硬件</td><td>8.4.80 Build 2026-10-13，type 11，Tesla V100</td></tr>
<tr><td>实际输入</td><td><code>disc_cutter_roll_dem_formal_100k_st158.inp</code></td></tr>
<tr><td>完成步 / 结束 Ux / t</td><td>{stats['step_end']} / {stats['ux_end']:.6f} m / {stats['t_end']:.6f} s</td></tr>
<tr><td>窗口样本 / 接触比例</td><td>{stats['n']} / 1</td></tr>
<tr><td>Fy 均值 / 范围 / 样本标准差</td><td>{stats['fy_mean']:.3f} / {stats['fy_min']:.3f}–{stats['fy_max']:.3f} / {stats['fy_sd']:.3f} kN</td></tr>
<tr><td>Fx 均值</td><td>{stats['fx_mean']:.3f} kN（约束反力）</td></tr>
<tr><td>相对误差通过线</td><td>≤ 30%（仅窗口平均 Fy）</td></tr>
</tbody>
</table>
<figure>
<img src="02_figures/dem_forces_Ux.png" alt="纯 DEM 竖向力、水平力和侧向力随刀具位移">
<figcaption>图 1. 对位移。灰带为验收窗。</figcaption>
</figure>
<figure>
<img src="02_figures/dem_forces_time.png" alt="纯 DEM 力随机械时间">
<figcaption>图 2. 对机械时间。灰带 t = {stats['t0']:.5f}–{stats['t1']:.5f} s。</figcaption>
</figure>
<h2>请对方回传</h2>
<ul>
<li>LS-DYNA 模型说明：单元/颗粒类型、刀约束方式、时间步、接触与粘结参数。</li>
<li>刀合力时程：至少 Fy 与 Ux 或 t；最好含 Fx、Fz。</li>
<li>窗口平均 Fy 及相对误差（相对本包 53.913 kN）。</li>
<li>若参数有改动，单独列表说明。</li>
</ul>
<p>详细参数见 <a href="00_readme.txt">00_readme.txt</a>。数据表见 <a href="01_data/dem_monitor_force.csv">dem_monitor_force.csv</a>。</p>
</body>
</html>
"""
    (OUT / "index.html").write_text(page, encoding="utf-8")

    # zip the handoff
    zip_path = ROOT / "handoff_lsdyna_pure_dem_full250k.zip"
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in OUT.rglob("*"):
            if path.is_file():
                archive.write(path, path.relative_to(OUT.parent).as_posix())
    print("OUT", OUT)
    print("ZIP", zip_path, "MB", round(zip_path.stat().st_size / 1e6, 2))
    print("Fy_mean", stats["fy_mean"])


if __name__ == "__main__":
    main()
