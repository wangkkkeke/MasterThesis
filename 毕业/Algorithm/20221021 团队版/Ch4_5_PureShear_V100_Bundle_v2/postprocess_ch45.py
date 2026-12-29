# -*- coding: utf-8 -*-
"""Curves, stills, Origin workbook and GIF for Chapter 4.5 shear transfer (v2)."""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Font, PatternFill
import pyvista as pv

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(BASE / "Thesis_Master_Package" / "scripts"))
from build_all_thesis_gifs import render_generic_gif  # noqa: E402

BUNDLE = BASE / "Ch4_5_PureShear_V100_Bundle_v2"
FIG = BASE / "Thesis_Figures_Archive" / "09_Ch4_5_PureShear"
SINGLE = FIG / "single"
ORIG = BASE / "Thesis_Origin_Data"
CSV_DIR = ORIG / "csv"
FIG.mkdir(parents=True, exist_ok=True)
SINGLE.mkdir(parents=True, exist_ok=True)
CSV_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
pv.OFF_SCREEN = True

CASES = [
    ("SH0_PureFEM_ct11", "SH0 纯 FEM", "#1565C0"),
    ("SH1_Sym_Raw_ct11", "SH1 共生未标定", "#C62828"),
    ("SH2_Sym_Match_ct11", "SH2 降低 kn/kt", "#EF6C00"),
]
V_ANA = 12902.4


def load_csv(path: Path):
    rows = list(csv.reader(path.open(encoding="utf-8", errors="ignore")))
    header = [c.strip() for c in rows[0]]
    data = []
    for row in rows[1:]:
        if len(row) != len(header):
            continue
        try:
            data.append([float(v) for v in row])
        except ValueError:
            continue
    return header, np.asarray(data, dtype=float)


def monitor(case: str):
    d = BUNDLE / f"out-{case}"
    ht, top = load_csv(d / "zMonitor-Node-top_shear.csv")
    hb, bot = load_csv(d / "zMonitor-Node-bot_fix.csv")
    return {
        "ux_um": top[:, ht.index("Ux(m)")] * 1e6,
        "fx_top": top[:, ht.index("Fx(N)")],
        "fy_top": top[:, ht.index("Fy(N)")],
        "fx_bot": bot[:, hb.index("Fx(N)")],
    }


def ux_profile(case: str, nbins: int = 24):
    d = BUNDLE / f"out-{case}"
    steps = sorted(int(p.name.split("-")[-1].replace(".vtk", "")) for p in d.glob(f"{case}-M-*.vtk"))
    m0 = pv.read(d / f"{case}-M-{steps[0]}.vtk")
    m1 = pv.read(d / f"{case}-M-{steps[-1]}.vtk")
    y = m0.points[:, 1] * 1e3
    ux = (m1.points[:, 0] - m0.points[:, 0]) * 1e6
    edges = np.linspace(0.0, 60.0, nbins + 1)
    centers, means = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (y >= a) & (y < b if b < 60 else y <= b)
        if sel.sum() < 3:
            continue
        centers.append(0.5 * (a + b))
        means.append(float(ux[sel].mean()))
    dem_c, dem_u = [], []
    p0p = d / f"{case}-dem-particles-{steps[0]}.vtk"
    if p0p.exists():
        p0 = pv.read(p0p)
        p1 = pv.read(d / f"{case}-dem-particles-{steps[-1]}.vtk")
        yp = p0.points[:, 1] * 1e3
        uxp = (p1.points[:, 0] - p0.points[:, 0]) * 1e6
        for a, b in zip(edges[:-1], edges[1:]):
            sel = (yp >= a) & (yp < b)
            if sel.sum() < 3:
                continue
            dem_c.append(0.5 * (a + b))
            dem_u.append(float(uxp[sel].mean()))
    return np.asarray(centers), np.asarray(means), np.asarray(dem_c), np.asarray(dem_u)


def broken_count(case: str) -> int:
    d = BUNDLE / f"out-{case}"
    files = sorted(d.glob(f"{case}-dem-bonds-*.vtk"))
    if not files:
        return 0
    mesh = pv.read(files[-1])
    key = "broken" if "broken" in mesh.cell_data else None
    if key is None:
        return 0
    return int(np.sum(np.asarray(mesh.cell_data[key]) > 0.5))


def draw_geometry():
    fig, ax = plt.subplots(figsize=(4.6, 6.2), dpi=220)
    ax.set_xlim(-30, 30)
    ax.set_ylim(-2, 66)
    ax.add_patch(plt.Rectangle((-24, 0), 48, 20, fc="#BBDEFB", ec="#1565C0", lw=1.2))
    ax.add_patch(plt.Rectangle((-24, 20), 48, 17.75, fc="#F3E5D0", ec="#8D6E63", lw=1.2))
    ax.add_patch(plt.Rectangle((-24, 37.75), 48, 22.25, fc="#BBDEFB", ec="#1565C0", lw=1.2))
    ax.annotate("顶面 ux = 30 μm\nuy = uz = 0", xy=(0, 60), xytext=(0, 63.2),
                ha="center", va="bottom", fontsize=9, color="#B71C1C",
                arrowprops=dict(arrowstyle="->", color="#B71C1C"))
    ax.text(0, 49, "顶部 FEM\n37.75–60 mm", ha="center", va="center", fontsize=9, color="#0D47A1")
    ax.text(0, 28.8, "HCP DEM\n1,845 球，r = 1.5 mm", ha="center", va="center", fontsize=9, color="#4E342E")
    ax.text(0, 10, "底部 FEM\n0–20 mm", ha="center", va="center", fontsize=9, color="#0D47A1")
    ax.plot([-24, 24], [20, 20], color="#C62828", lw=1.4)
    ax.plot([-24, 24], [37.75, 37.75], color="#C62828", lw=1.4)
    ax.text(25.2, 20, "下界面\n间隙 25 μm", fontsize=8, color="#C62828", va="center")
    ax.text(25.2, 37.75, "上界面\n间隙 25 μm", fontsize=8, color="#C62828", va="center")
    ax.annotate("底面固定", xy=(0, 0), xytext=(0, -1.6), ha="center", va="top", fontsize=9)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("三层剪切传力构型（v2 上界面落座）", fontsize=11)
    ax.set_xticks([-24, 0, 24])
    fig.tight_layout()
    fig.savefig(SINGLE / "Ch4_5_01_geometry_schematic.png", facecolor="white")
    plt.close(fig)


def render_still(case: str, out_png: Path, title: str):
    d = BUNDLE / f"out-{case}"
    steps = sorted(int(p.stem.split("-")[-1]) for p in d.glob(f"{case}-M-*.vtk"))
    m0 = pv.read(d / f"{case}-M-{steps[0]}.vtk")
    m1 = pv.read(d / f"{case}-M-{steps[-1]}.vtk")
    m1["ux"] = (m1.points[:, 0] - m0.points[:, 0]) * 1e6
    pl = pv.Plotter(off_screen=True, window_size=(900, 1100))
    pl.set_background("white")
    pl.add_mesh(
        m1, scalars="ux", cmap="coolwarm", clim=[0, 30],
        show_edges=True, edge_color="#90A4AE", line_width=0.25,
        scalar_bar_args={"title": "ux (um)", "vertical": True, "height": 0.55,
                         "position_x": 0.82, "position_y": 0.22, "title_font_size": 14, "label_font_size": 12},
    )
    p_path = d / f"{case}-dem-particles-{steps[-1]}.vtk"
    if p_path.exists():
        p0 = pv.read(d / f"{case}-dem-particles-{steps[0]}.vtk")
        p1 = pv.read(p_path)
        if p1.n_points > 0 and p0.n_points == p1.n_points:
            p1["ux"] = (p1.points[:, 0] - p0.points[:, 0]) * 1e6
            rad = np.asarray(p1["radius"]) if "radius" in p1.point_data else np.full(p1.n_points, 0.0015)
            p1["dia"] = rad * 2.0
            sphere = pv.Sphere(radius=0.5, theta_resolution=8, phi_resolution=8)
            glyph = p1.glyph(geom=sphere, scale="dia", orient=False)
            if "ux" not in glyph.point_data:
                glyph["ux"] = np.repeat(np.asarray(p1["ux"]), sphere.n_points)
            pl.add_mesh(glyph, scalars="ux", cmap="coolwarm", clim=[0, 30], show_scalar_bar=False, smooth_shading=True)
    center = m0.center
    pl.camera_position = [(center[0], center[1], center[2] + 0.16), center, (0, 1, 0)]
    pl.camera.zoom(1.25)
    pl.add_text(title, font_size=12, color="black")
    pl.screenshot(str(out_png))
    pl.close()


def write_origin(series: dict):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "ShearForce"
    names = []
    units = []
    comments = []
    cols = []
    for case, label, _ in CASES:
        s = series[case]
        names += [f"{label} 顶面位移", f"{label} 顶面剪力"]
        units += ["um", "N"]
        comments += ["Ux of top_shear", "Fx of top_shear, compression of the sign is the reaction"]
        cols += [s["ux_um"], s["fx_top"]]
    for case, label, _ in CASES[1:]:
        s = series[case]
        names += [f"{label} 顶面位移", f"{label} 顶面法向力"]
        units += ["um", "N"]
        comments += ["same Ux", "Fy caused by locked uy"]
        cols += [s["ux_um"], s["fy_top"]]
    ws.append(names)
    ws.append(units)
    ws.append(comments)
    fills = [
        PatternFill("solid", fgColor="D9E1F2"),
        PatternFill("solid", fgColor="EDEDED"),
        PatternFill("solid", fgColor="FFF2CC"),
    ]
    for r, fill in enumerate(fills, start=1):
        for c in range(1, len(names) + 1):
            cell = ws.cell(r, c)
            cell.fill = fill
            cell.font = Font(name="Microsoft YaHei", size=10, bold=(r == 1))
    n = max(len(c) for c in cols)
    csv_rows = [names, units, comments]
    for i in range(n):
        row = [float(c[i]) if i < len(c) else "" for c in cols]
        ws.append(row)
        csv_rows.append(row)
    xlsx = ORIG / "Origin_Ch4_5_PureShear.xlsx"
    wb.save(xlsx)
    (CSV_DIR / "Origin_Ch4_5_PureShear_ShearForce.csv").write_text(
        "\n".join(",".join(str(v) for v in row) for row in csv_rows), encoding="utf-8-sig"
    )
    print("Saved", xlsx)


def main():
    draw_geometry()
    series = {case: monitor(case) for case, _, _ in CASES}
    profiles = {case: ux_profile(case) for case, _, _ in CASES}
    broken = {case: broken_count(case) for case, _, _ in CASES if case != "SH0_PureFEM_ct11"}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6), dpi=240)
    for case, label, color in CASES:
        s = series[case]
        ax1.plot(s["ux_um"], -s["fx_top"] / 1e3, color=color, lw=2.1, label=label)
    ax1.axhline(V_ANA / 1e3, color="#78909C", ls="--", lw=1.2, label="名义 GAγ = 12.90 kN")
    ax1.set_xlabel("顶面切向位移 Ux (μm)")
    ax1.set_ylabel("顶面剪力 |Fx| (kN)")
    ax1.set_title("(a) 剪力–位移：以纯 FEM 为对照")
    ax1.grid(True, ls="--", alpha=0.4)
    ax1.legend(fontsize=8.5)

    for case, label, color in CASES:
        yc, uf, yd, ud = profiles[case]
        ax2.plot(uf, yc, color=color, lw=2.0, label=label)
        if len(yd):
            ax2.plot(ud, yd, color=color, ls="none", marker="o", ms=3.5, alpha=0.85)
    ax2.axhline(20.0, color="#C62828", ls=":", lw=1.0)
    ax2.axhline(37.75, color="#C62828", ls=":", lw=1.0)
    ax2.set_xlabel("水平位移 ux (μm)")
    ax2.set_ylabel("高度 y (mm)")
    ax2.set_title("(b) 末态 ux(y)，圆点为 DEM")
    ax2.set_xlim(0, 34)
    ax2.set_ylim(0, 60)
    ax2.grid(True, ls="--", alpha=0.4)
    ax2.legend(fontsize=8.0)
    fig.tight_layout()
    fig.savefig(FIG / "Ch4_5_shear_validation_curves.png", facecolor="white")
    plt.close(fig)

    stills = {
        "SH0_PureFEM_ct11": SINGLE / "Ch4_5_02_vtk_SH0.png",
        "SH1_Sym_Raw_ct11": SINGLE / "Ch4_5_03_vtk_SH1.png",
        "SH2_Sym_Match_ct11": SINGLE / "Ch4_5_04_vtk_SH2.png",
    }
    titles = {
        "SH0_PureFEM_ct11": "SH0 pure FEM  step 20000",
        "SH1_Sym_Raw_ct11": "SH1 symbiotic  step 20000",
        "SH2_Sym_Match_ct11": "SH2 reduced kn/kt  step 20000",
    }
    for case, path in stills.items():
        print("still", case, flush=True)
        render_still(case, path, titles[case])

    combo = plt.figure(figsize=(12.2, 7.2), dpi=160)
    gs = combo.add_gridspec(1, 4, width_ratios=[1.05, 1, 1, 1])
    axg = combo.add_subplot(gs[0, 0])
    axg.imshow(plt.imread(SINGLE / "Ch4_5_01_geometry_schematic.png"))
    axg.axis("off")
    axg.set_title("几何", fontsize=11)
    for i, case in enumerate(stills):
        ax = combo.add_subplot(gs[0, i + 1])
        ax.imshow(plt.imread(stills[case]))
        ax.axis("off")
        ax.set_title(case.split("_")[0], fontsize=11)
    combo.tight_layout()
    combo.savefig(FIG / "combo_Ch4_5_geom_and_vtk.png", facecolor="white")
    plt.close(combo)

    print("gif", flush=True)
    render_generic_gif(
        BUNDLE / "out-SH1_Sym_Raw_ct11",
        "SH1_Sym_Raw_ct11",
        "11_Ch4_5_PureShear.gif",
        lambda s: f"Ch4.5 shear transfer SH1 | step {s}",
        mode="disp",
        max_frames=12,
        scalar_axis=0,
        scalar_scale=1e6,
        scalar_label="ux (um)",
        fixed_clim=[0.0, 30.0],
        win_size=(860, 1040),
        cam_fn=lambda pl, m: (
            setattr(pl, "camera_position", [(m.center[0], m.center[1], m.center[2] + 0.16), m.center, (0, 1, 0)]),
            pl.camera.zoom(1.22),
        ),
    )
    write_origin(series)

    summary = {}
    for case, label, _ in CASES:
        s = series[case]
        fx, fb = float(s["fx_top"][-1]), float(s["fx_bot"][-1])
        summary[case] = {
            "label": label,
            "ux_um": float(s["ux_um"][-1]),
            "fx_top_N": fx,
            "fy_top_N": float(s["fy_top"][-1]),
            "fx_bot_N": fb,
            "closure_pct": abs(fx + fb) / abs(fx) * 100.0,
            "vs_sh0_pct": None,
            "vs_ana_pct": abs(fx) / V_ANA * 100.0,
            "broken": broken.get(case, 0),
        }
    fx0 = summary["SH0_PureFEM_ct11"]["fx_top_N"]
    for case in summary:
        summary[case]["vs_sh0_pct"] = (summary[case]["fx_top_N"] - fx0) / fx0 * 100.0
    (BUNDLE / "ch45_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
