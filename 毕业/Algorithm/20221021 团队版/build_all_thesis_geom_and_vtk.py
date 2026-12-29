"""
Master builder for ALL thesis benchmark geometry schematics & PyVista 3D VTK renderings.
Strictly saves BOTH combined overview figures AND individual standalone high-res PNGs
(under each case's `single/` folder) for direct Word/LaTeX thesis layout.

Covers all 6 thesis benchmarks:
  01_Ch4_2_Cantilever     (§4.2 Cantilever beam large-deflection bending: C1 / C2 / C3)
  02_Ch4_3_StressWave_P0  (§4.3 1D elastic stress wave across FEM-DEM interface: 30/60/90 us)
  03_Ch5_2_BrazilSplit    (§5.2 Brazilian disc splitting: init / prop / split)
  04_Ch5_2b_CornejoSkew   (§5.2b Skew-interface 3-point bending beam: Cornejo)
  05_Ch5_3_ModeI_Plate    (§5.3-5.4 Mode-I dynamic cracked plate: W60 evolution + W40/W60/W80/FullDEM)
  06_Ch5_5_DiscCutter     (§5.5 TBM disc cutter rock-cutting: Symbiotic vs. FullDEM)
"""
from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pyvista as pv
from PIL import Image

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
ARCH = BASE / "Thesis_Figures_Archive"


def save_img_arr(arr: np.ndarray, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(arr).save(out_path)


def compose_row_or_grid(
    panels: list[tuple[str, np.ndarray]],
    out_path: Path,
    suptitle: str,
    nrows: int,
    ncols: int,
    figsize: tuple[float, float],
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, dpi=220)
    axes_flat = np.atleast_1d(axes).ravel()
    for ax, (title, img) in zip(axes_flat, panels):
        ax.imshow(img)
        ax.set_title(title, fontsize=10.2, fontweight="bold", loc="left", pad=4, color="#1a252f")
        ax.axis("off")
    for ax in axes_flat[len(panels):]:
        ax.axis("off")
    fig.suptitle(suptitle, fontsize=12.5, fontweight="bold", y=0.98)
    plt.subplots_adjust(left=0.015, right=0.985, top=0.91, bottom=0.02, wspace=0.05, hspace=0.15)
    fig.savefig(out_path, dpi=220)
    plt.close(fig)


# =============================================================================
# 01. §4.2 Cantilever Beam (L=450 mm, 40x40 mm, FEM [0,150] + DEM [150,300] + FEM [300,450])
# =============================================================================
def build_01_cantilever() -> None:
    d_out = ARCH / "01_Ch4_2_Cantilever"
    d_sin = d_out / "single"
    d_sin.mkdir(parents=True, exist_ok=True)

    # Geometry schematic
    fig, ax = plt.subplots(figsize=(12.2, 4.4), dpi=240)
    ax.set_xlim(-55, 510)
    ax.set_ylim(-55, 115)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(225, 102, "悬臂梁弯曲大变形 FEM–DEM 共生验证算例几何模型示意图（L = 450 mm，截面 40 × 40 mm）",
            ha="center", va="center", fontsize=11.5, fontweight="bold", color="#1a252f")

    # Clamped wall at x = 0
    ax.add_patch(patches.Rectangle((-18, -12), 18, 64, fc="#7f8c8d", ec="#2c3e50", lw=1.4, hatch="///"))
    ax.text(-24, 20, "左端固支\n(u=0)", ha="right", va="center", fontsize=9.0, fontweight="bold", color="#2c3e50")

    # Left FEM [0, 150], Mid DEM [150, 300], Right FEM [300, 450], y in [0, 40]
    ax.add_patch(patches.Rectangle((0, 0), 150, 40, fc="#d6eaf8", ec="#1f4e79", lw=1.6))
    ax.add_patch(patches.Rectangle((150, 0), 150, 40, fc="#fdebd0", ec="#b9770e", lw=1.6))
    ax.add_patch(patches.Rectangle((300, 0), 150, 40, fc="#d6eaf8", ec="#1f4e79", lw=1.6))

    for gx in np.linspace(15, 135, 9):
        ax.plot([gx, gx], [0, 40], color="#85c1e9", lw=0.6)
    for gx in np.linspace(315, 435, 9):
        ax.plot([gx, gx], [0, 40], color="#85c1e9", lw=0.6)
    for gy in [13.3, 26.7]:
        ax.plot([0, 150], [gy, gy], color="#85c1e9", lw=0.6)
        ax.plot([300, 450], [gy, gy], color="#85c1e9", lw=0.6)

    xs_p = np.linspace(158, 292, 16)
    ys_p = np.linspace(6, 34, 4)
    XX, YY = np.meshgrid(xs_p, ys_p)
    ax.scatter(XX, YY, s=28, fc="#f5b041", ec="#9c640c", lw=0.45)

    for xi in (150, 300):
        ax.plot([xi, xi], [-8, 52], color="#c0392b", ls="--", lw=1.8)
        ax.text(xi, 55, "FEM–DEM 界面", ha="center", va="bottom", fontsize=8.4, color="#c0392b", fontweight="bold")

    ax.text(75, 20, "左段 FEM\n(150 mm)", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#154360")
    ax.text(225, 20, "中段 DEM 颗粒\n(150 mm, 400 颗)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#7e5109",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#f5b041", alpha=0.88))
    ax.text(375, 20, "右段 FEM\n(150 mm)", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#154360")

    # Tip vertical downward load at x = 450
    ax.annotate("", xy=(450, 40), xytext=(450, 82), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.4))
    ax.text(456, 65, "自由端集中载荷 F\n(工况 C1 / C2 / C3)", ha="left", va="center", fontsize=8.8, fontweight="bold", color="#c0392b")

    # Dimension arrows
    ax.annotate("", xy=(0, -25), xytext=(450, -25), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.3))
    ax.text(225, -31, "总长 L = 450 mm（150 mm FEM + 150 mm DEM + 150 mm FEM，横截面 40 mm × 40 mm）",
            ha="center", va="top", fontsize=9.0, color="#2c3e50")

    geom_p = d_sin / "geom_cantilever_symbiotic.png"
    fig.savefig(geom_p, dpi=240, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(geom_p, d_out / "combo_cantilever_geometry.png")

    # PyVista VTK rendering for C1 / C2 / C3 final deformed state
    panels = []
    for tag, title in [
        ("C1", "(a) 工况 C1 轻载弯曲（自由端挠度 ≈ 23.8 mm）"),
        ("C2", "(b) 工况 C2 中载弯曲（自由端挠度 ≈ 70.7 mm）"),
        ("C3", "(c) 工况 C3 大变形弯曲（自由端挠度 ≈ 115.7 mm）"),
    ]:
        case_dir = BASE / f"out-cantilever_quasistatic_{tag}"
        pref = f"cantilever_quasistatic_{tag}"
        m = pv.read(case_dir / f"{pref}-M-2000000.vtk")
        p = pv.read(case_dir / f"{pref}-dem-particles-2000000.vtk")
        m["uy_mm"] = -m["U"][:, 1] * 1e3
        p["uy_mm"] = -p["displacement"][:, 1] * 1e3

        pl = pv.Plotter(off_screen=True, window_size=[1500, 560])
        pl.set_background("white")
        pl.add_mesh(m, scalars="uy_mm", cmap="viridis", clim=[0.0, 120.0], show_edges=True, edge_color="#2c3e50", line_width=0.45, show_scalar_bar=True,
                    scalar_bar_args={"title": "Uy (mm)", "vertical": True, "position_x": 0.89, "position_y": 0.15, "height": 0.70, "fmt": "%.0f"})
        sph = pv.Sphere(radius=1.0, theta_resolution=12, phi_resolution=12)
        pl.add_mesh(p.glyph(scale="radius", geom=sph, orient=False), scalars="uy_mm", cmap="viridis", clim=[0.0, 120.0], smooth_shading=True, show_scalar_bar=False)
        pl.camera_position = [(0.23, -0.02, 0.72), (0.225, -0.035, 0.02), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.55)
        img = pl.screenshot(return_img=True)
        pl.close()
        save_img_arr(img, d_sin / f"vtk_cantilever_{tag}.png")
        panels.append((title, img))

    compose_row_or_grid(panels, d_out / "combo_cantilever_vtk_C1_C2_C3.png",
                        "悬臂梁 FEM–DEM 共生模型三档载荷（C1 / C2 / C3）3D VTK 挠度云图", 3, 1, (12.8, 9.2))
    print("[01 Cantilever] DONE")


# =============================================================================
# 02. §4.3 P0 Stress Wave — copy combo + export individual single frames
# =============================================================================
def build_02_stress_wave() -> None:
    d_out = ARCH / "02_Ch4_3_StressWave_P0"
    d_sin = d_out / "single"
    d_sin.mkdir(parents=True, exist_ok=True)

    p0_figs = BASE / "P0_stress_wave_benchmark" / "figs"
    shutil.copy2(p0_figs / "P0_fig00_geometry_schematic.png", d_out / "combo_P0_geometry.png")
    shutil.copy2(p0_figs / "P0_fig00_geometry_schematic.png", d_sin / "geom_P0_ModelA_B_C.png")
    shutil.copy2(p0_figs / "P0_fig05_vtk_wave_propagation.png", d_out / "combo_P0_vtk_wave_3frames.png")

    # Export individual standalone VTK frames (30 / 60 / 90 us) with colorbar
    out_dir = BASE / "P0_stress_wave_benchmark" / "formal_46000" / "out-P0_C_match_coupled"
    m_ref = pv.read(out_dir / "P0_C_match_coupled-M-24000.vtk")
    v_max = max(float(np.percentile(np.abs(m_ref["V"][:, 1]), 99.5)), 1e-4)

    for step, tag in [(12000, "30us"), (24000, "60us"), (36000, "90us")]:
        m = pv.read(out_dir / f"P0_C_match_coupled-M-{step}.vtk")
        p = pv.read(out_dir / f"P0_C_match_coupled-dem-particles-{step}.vtk")
        m["v_mm_s"] = -m["V"][:, 1] * 1e3
        p["v_mm_s"] = -p["velocity"][:, 1] * 1e3
        sph = pv.Sphere(radius=1.0, theta_resolution=10, phi_resolution=10)
        pl = pv.Plotter(off_screen=True, window_size=[1800, 440])
        pl.set_background("white")
        pl.add_mesh(m, scalars="v_mm_s", cmap="turbo", clim=[-0.15 * v_max * 1e3, 1.05 * v_max * 1e3],
                    show_edges=True, edge_color="#34495e", line_width=0.35, show_scalar_bar=True,
                    scalar_bar_args={"title": "Vx (mm/s)", "vertical": True, "position_x": 0.90, "position_y": 0.12, "height": 0.76, "fmt": "%.1f"})
        pl.add_mesh(p.glyph(scale="radius", geom=sph, orient=False), scalars="v_mm_s", cmap="turbo",
                    clim=[-0.15 * v_max * 1e3, 1.05 * v_max * 1e3], smooth_shading=True, show_scalar_bar=False)
        pl.camera_position = [(-0.28, -0.20, 0.055), (0.0, -0.20, 0.0), (0.0, 0.0, 1.0)]
        pl.camera.zoom(3.1)
        save_img_arr(pl.screenshot(return_img=True), d_sin / f"vtk_P0_Cmatch_{tag}.png")
        pl.close()
    print("[02 StressWave P0] DONE")


# =============================================================================
# 03. §5.2 Brazilian Disc Splitting (D = 50 mm, T = 25 mm, central DEM strip)
# =============================================================================
def build_03_brazil() -> None:
    d_out = ARCH / "03_Ch5_2_BrazilSplit"
    d_sin = d_out / "single"
    d_sin.mkdir(parents=True, exist_ok=True)

    # Geometry schematic
    fig, ax = plt.subplots(figsize=(8.2, 7.6), dpi=240)
    ax.set_xlim(-46, 46)
    ax.set_ylim(-44, 48)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0, 44, "巴西劈裂 FEM–DEM 局部共生算例几何模型示意图（D = 50 mm，厚 T = 25 mm）",
            ha="center", va="center", fontsize=11.0, fontweight="bold", color="#1a252f")

    # Disc circle R = 25 mm
    R = 25.0
    theta = np.linspace(0, 2 * np.pi, 300)
    ax.fill(R * np.cos(theta), R * np.sin(theta), fc="#d6eaf8", ec="#1f4e79", lw=1.8)

    # Central DEM strip |x| <= 6 mm clipped inside circle
    w_half = 6.0
    xs_s = np.linspace(-w_half, w_half, 100)
    ys_top = np.sqrt(R**2 - xs_s**2)
    poly_x = np.concatenate([xs_s, xs_s[::-1]])
    poly_y = np.concatenate([ys_top, -ys_top[::-1]])
    ax.fill(poly_x, poly_y, fc="#fdebd0", ec="#b9770e", lw=1.6)

    # Stylized particles in central strip
    px = np.linspace(-4.8, 4.8, 6)
    py = np.linspace(-22.5, 22.5, 22)
    PX, PY = np.meshgrid(px, py)
    mask = (PX**2 + PY**2) <= (R - 1.5)**2
    ax.scatter(PX[mask], PY[mask], s=18, fc="#f5b041", ec="#9c640c", lw=0.4)

    # Symbiotic interfaces
    for xi in (-w_half, w_half):
        y_end = np.sqrt(R**2 - xi**2)
        ax.plot([xi, xi], [-y_end, y_end], color="#c0392b", ls="--", lw=1.8)

    # Top & bottom loading platens
    ax.add_patch(patches.Rectangle((-26, 25), 52, 5.5, fc="#5d6d7e", ec="#1b2631", lw=1.3))
    ax.add_patch(patches.Rectangle((-26, -30.5), 52, 5.5, fc="#5d6d7e", ec="#1b2631", lw=1.3))
    ax.annotate("", xy=(0, 30.5), xytext=(0, 39.5), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.3))
    ax.text(3, 35.5, "上加载板压载 v_y", ha="left", va="center", fontsize=9.0, fontweight="bold", color="#c0392b")
    ax.text(0, -34, "下支撑板固定 (u = 0)", ha="center", va="top", fontsize=9.0, fontweight="bold", color="#2c3e50")

    ax.text(-16, 0, "左侧\nFEM 翼", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360")
    ax.text(16, 0, "右侧\nFEM 翼", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360")
    ax.annotate("中央 DEM 劈裂条带\n(W = 12 mm, 5,168 颗)", xy=(3, 12), xytext=(27, 16),
                arrowprops=dict(arrowstyle="->", color="#b9770e", lw=1.2), fontsize=8.6, fontweight="bold", color="#7e5109")
    ax.annotate("FEM–DEM 共生界面", xy=(6, -12), xytext=(26, -16),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.2), fontsize=8.6, fontweight="bold", color="#c0392b")
    ax.annotate("", xy=(-25, -39), xytext=(25, -39), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.3))
    ax.text(0, -40.5, "圆盘直径 D = 50 mm（轴向厚度 T = 25 mm）", ha="center", va="top", fontsize=9.0, color="#2c3e50")

    geom_p = d_sin / "geom_brazil_symbiotic.png"
    fig.savefig(geom_p, dpi=240, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(geom_p, d_out / "combo_brazil_geometry.png")

    # PyVista VTK rendering for init / prop / split
    case_dir = BASE / "out-brazil_symbiotic_vy10"
    pref = "brazil_symbiotic"
    panels = []
    for step, tag, title in [
        (25000, "step25000_init", "(a) 步数 25,000（圆盘中心起裂，145 根粘结断裂）"),
        (35000, "step35000_prop", "(b) 步数 35,000（径向主裂纹上下扩展，659 根）"),
        (45000, "step45000_split", "(c) 步数 45,000（贯通径向劈裂破坏，2,242 根）"),
    ]:
        m = pv.read(case_dir / f"{pref}-M-{step}.vtk")
        p = pv.read(case_dir / f"{pref}-dem-particles-{step}.vtk")
        b = pv.read(case_dir / f"{pref}-dem-bonds-{step}.vtk")
        m["vm_MPa"] = m["von_mises_stress"] * 1e-6 if "von_mises_stress" in m.cell_data else np.zeros(m.n_cells)
        p["u_mm"] = np.linalg.norm(p["displacement"], axis=1) * 1e3
        brk = b.extract_cells(b["broken"] > 0.5) if np.any(b["broken"] > 0.5) else None

        pl = pv.Plotter(off_screen=True, window_size=[900, 880])
        pl.set_background("white")
        pl.add_mesh(m, scalars="vm_MPa", cmap="coolwarm", clim=[0.0, 25.0], show_edges=True, edge_color="#2c3e50", line_width=0.3, show_scalar_bar=False)
        sph = pv.Sphere(radius=1.0, theta_resolution=8, phi_resolution=8)
        pl.add_mesh(p.glyph(scale="radius", geom=sph, orient=False), scalars="u_mm", cmap="YlOrBr", clim=[0.0, 1.5], smooth_shading=True, opacity=0.86, show_scalar_bar=False)
        if brk is not None and brk.n_cells > 0:
            pts_b = brk.points.copy(); pts_b[:, 2] = 0.0268
            brk_f = brk.copy(); brk_f.points = pts_b
            pl.add_mesh(brk_f, color="#e74c3c", line_width=3.5, render_lines_as_tubes=True)
        pl.camera_position = [(0.012, 0.010, 0.145), (0.0, 0.0, 0.0125), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.22)
        img = pl.screenshot(return_img=True)
        pl.close()
        save_img_arr(img, d_sin / f"vtk_brazil_{tag}.png")
        panels.append((title, img))

    compose_row_or_grid(panels, d_out / "combo_brazil_vtk_evolution.png",
                        "巴西劈裂 FEM–DEM 共生模型径向起裂与贯通 3D VTK 演化图", 1, 3, (14.5, 5.2))
    print("[03 BrazilSplit] DONE")


# =============================================================================
# 04. §5.2b Cornejo Skew-Interface 3-Point Bending Beam
# =============================================================================
def build_04_cornejo_skew() -> None:
    d_out = ARCH / "04_Ch5_2b_CornejoSkew"
    d_sin = d_out / "single"
    d_sin.mkdir(parents=True, exist_ok=True)

    # Geometry schematic
    fig, ax = plt.subplots(figsize=(12.2, 4.6), dpi=240)
    ax.set_xlim(-140, 140)
    ax.set_ylim(-22, 82)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0, 76, "Cornejo 斜界面三点弯梁 FEM–DEM 共生断裂验证算例几何模型示意图（246 × 60 × 10 mm）",
            ha="center", va="center", fontsize=11.2, fontweight="bold", color="#1a252f")

    # Beam [-123, 123] x [0, 60], central DEM trapezoid/skew interface around [-28, 28]
    ax.add_patch(patches.Rectangle((-123, 0), 246, 60, fc="#d6eaf8", ec="#1f4e79", lw=1.6))
    # Skew DEM zone polygon
    skew_poly = np.array([[-28, 0], [20, 0], [28, 60], [-20, 60]])
    ax.add_patch(patches.Polygon(skew_poly, closed=True, fc="#fdebd0", ec="#b9770e", lw=1.6))
    ax.plot([-28, -20], [0, 60], color="#c0392b", ls="--", lw=2.0)
    ax.plot([20, 28], [0, 60], color="#c0392b", ls="--", lw=2.0)

    ax.text(-75, 30, "左侧 FEM 区域", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360")
    ax.text(75, 30, "右侧 FEM 区域", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360")
    ax.text(0, 30, "斜界面 DEM 断裂区\n(3,276 颗颗粒)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#7e5109",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#f5b041", alpha=0.88))
    ax.text(-30, 63, "非正交斜向 FEM–DEM 界面", ha="right", va="bottom", fontsize=8.4, fontweight="bold", color="#c0392b")

    # Supports & top load
    for sx in (-100, 100):
        ax.add_patch(patches.Polygon([[sx - 5, -6], [sx + 5, -6], [sx, 0]], closed=True, fc="#5d6d7e", ec="#1b2631"))
    ax.annotate("", xy=(0, 60), xytext=(0, 72), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.2))
    ax.annotate("", xy=(-123, -14), xytext=(123, -14), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.2))
    ax.text(0, -17, "梁长 L = 246 mm，高 H = 60 mm，厚 B = 10 mm", ha="center", va="top", fontsize=9.0, color="#2c3e50")

    geom_p = d_sin / "geom_cornejo_skew.png"
    fig.savefig(geom_p, dpi=240, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(geom_p, d_out / "combo_cornejo_geometry.png")

    # PyVista VTK rendering: initial/mid vs fractured
    case_dir = BASE / "out-Cornejo_skew_v01_stage3b_fracture_ct11"
    pref = "Cornejo_skew_v01_stage3b_fracture_ct11"
    steps = sorted(int(p.stem.split("-")[-1]) for p in case_dir.glob(f"{pref}-M-*.vtk"))
    s_mid, s_end = steps[len(steps) // 2], steps[-1]
    panels = []
    for st, tag, title in [
        (s_mid, "mid", f"(a) 步数 {s_mid:,}（斜界面区受弯起裂发展）"),
        (s_end, "fractured", f"(b) 步数 {s_end:,}（跨中弯拉裂纹贯通，斜界面完好）"),
    ]:
        m = pv.read(case_dir / f"{pref}-M-{st}.vtk")
        p = pv.read(case_dir / f"{pref}-dem-particles-{st}.vtk")
        b = pv.read(case_dir / f"{pref}-dem-bonds-{st}.vtk")
        m["vm_MPa"] = m["von_mises_stress"] * 1e-6 if "von_mises_stress" in m.cell_data else np.zeros(m.n_cells)
        p["u_mm"] = np.linalg.norm(p["displacement"], axis=1) * 1e3
        brk = b.extract_cells(b["broken"] > 0.5) if np.any(b["broken"] > 0.5) else None

        pl = pv.Plotter(off_screen=True, window_size=[1500, 560])
        pl.set_background("white")
        pl.add_mesh(m, scalars="vm_MPa", cmap="coolwarm", clim=[0.0, 20.0], show_edges=True, edge_color="#2c3e50", line_width=0.4, show_scalar_bar=False)
        sph = pv.Sphere(radius=1.0, theta_resolution=8, phi_resolution=8)
        pl.add_mesh(p.glyph(scale="radius", geom=sph, orient=False), scalars="u_mm", cmap="YlOrBr", clim=[0.0, 2.0], smooth_shading=True, opacity=0.88, show_scalar_bar=False)
        if brk is not None and brk.n_cells > 0:
            pts_b = brk.points.copy(); pts_b[:, 2] = 0.0062
            brk_f = brk.copy(); brk_f.points = pts_b
            pl.add_mesh(brk_f, color="#e74c3c", line_width=4.0, render_lines_as_tubes=True)
        pl.camera_position = [(0.01, 0.032, 0.30), (0.0, 0.030, 0.0), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.55)
        img = pl.screenshot(return_img=True)
        pl.close()
        save_img_arr(img, d_sin / f"vtk_cornejo_{tag}.png")
        panels.append((title, img))

    compose_row_or_grid(panels, d_out / "combo_cornejo_vtk_evolution.png",
                        "Cornejo 斜界面三点弯梁 FEM–DEM 共生断裂 3D VTK 效果图", 2, 1, (12.8, 7.2))
    print("[04 CornejoSkew] DONE")


# =============================================================================
# 05. §5.3-5.4 Mode-I Plate — copy combos + export ALL standalone single VTK frames
# =============================================================================
def build_05_mode1() -> None:
    d_out = ARCH / "05_Ch5_3_ModeI_Plate"
    d_sin = d_out / "single"
    d_sin.mkdir(parents=True, exist_ok=True)

    m1_dir = BASE / "ModeI_layered_plate"
    m1_figs = m1_dir / "figs"
    shutil.copy2(m1_figs / "M1_fig00_geometry_schematic.png", d_out / "combo_ModeI_geometry.png")
    shutil.copy2(m1_figs / "M1_fig00_geometry_schematic.png", d_sin / "geom_ModeI_plate.png")
    shutil.copy2(m1_figs / "M1_fig04_vtk_fracture_evolution.png", d_out / "combo_ModeI_vtk_evolution_W60.png")
    shutil.copy2(m1_figs / "M1_fig05_vtk_width_comparison.png", d_out / "combo_ModeI_vtk_width_compare.png")

    import sys
    sys.path.insert(0, str(m1_dir))
    import render_mode1_geom_and_vtk as rm1

    singles = [
        (m1_dir / "stage1_full" / "out-M1_W60_v2p0_800us", "M1_W60_v2p0_800us", 10000, "vtk_ModeI_W60_400us.png"),
        (m1_dir / "stage1_full" / "out-M1_W60_v2p0_800us", "M1_W60_v2p0_800us", 15200, "vtk_ModeI_W60_608us.png"),
        (m1_dir / "stage1_full" / "out-M1_W60_v2p0_800us", "M1_W60_v2p0_800us", 19200, "vtk_ModeI_W60_768us.png"),
        (m1_dir / "stage2_width" / "out-M1_W40_v2p0_800us", "M1_W40_v2p0_800us", 20000, "vtk_ModeI_W40_800us.png"),
        (m1_dir / "stage1_full" / "out-M1_W60_v2p0_800us", "M1_W60_v2p0_800us", 20000, "vtk_ModeI_W60_800us.png"),
        (m1_dir / "stage2_width" / "out-M1_W80_v2p0_800us", "M1_W80_v2p0_800us", 20000, "vtk_ModeI_W80_800us.png"),
        (m1_dir / "stage2_width" / "out-M1_FullDEM_v2p0_800us", "M1_FullDEM_v2p0_800us", 20000, "vtk_ModeI_FullDEM_800us.png"),
    ]
    for odir, pref, st, fname in singles:
        img = rm1.render_single_plate_scene(odir, pref, st, zoom=1.55)
        save_img_arr(img, d_sin / fname)
    print("[05 ModeI Plate] DONE")


# =============================================================================
# 06. §5.5 TBM Disc Cutter Rock-Cutting (Symbiotic vs FullDEM)
# =============================================================================
def build_06_disc_cutter() -> None:
    d_out = ARCH / "06_Ch5_5_DiscCutter"
    d_sin = d_out / "single"
    d_sin.mkdir(parents=True, exist_ok=True)

    # Geometry schematic
    fig, ax = plt.subplots(figsize=(12.2, 5.2), dpi=240)
    ax.set_xlim(-60, 560)
    ax.set_ylim(-55, 290)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(250, 275, "TBM 滚刀滚压破岩 FEM–DEM 局部共生工程算例几何模型示意图",
            ha="center", va="center", fontsize=11.5, fontweight="bold", color="#1a252f")

    # Rock block: bottom FEM support [0, 500] x [0, 80], upper DEM cutting zone [0, 500] x [80, 145]
    ax.add_patch(patches.Rectangle((0, 0), 500, 80, fc="#d6eaf8", ec="#1f4e79", lw=1.6))
    ax.add_patch(patches.Rectangle((0, 80), 500, 65, fc="#fdebd0", ec="#b9770e", lw=1.6))
    ax.plot([0, 500], [80, 80], color="#c0392b", ls="--", lw=2.0)

    xs_p = np.linspace(12, 488, 34)
    ys_p = np.linspace(90, 136, 4)
    XX, YY = np.meshgrid(xs_p, ys_p)
    ax.scatter(XX, YY, s=18, fc="#f5b041", ec="#9c640c", lw=0.4)

    # Disc cutter circle centered above rock
    cx, cy, r_cut = 135, 200, 62
    ax.add_patch(patches.Circle((cx, cy), r_cut, fc="#85929e", ec="#1b2631", lw=2.0))
    ax.add_patch(patches.Circle((cx, cy), 14, fc="#d5dbdb", ec="#1b2631", lw=1.2))
    # Rolling velocity arrow + rotation arc
    ax.annotate("", xy=(cx + 120, cy), xytext=(cx + 68, cy), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.4))
    ax.text(cx + 125, cy, "滚刀平动滚压速度 v\n+ 绕轴自转 ω", ha="left", va="center", fontsize=9.0, fontweight="bold", color="#c0392b")
    ax.annotate("", xy=(cx, cy - r_cut - 1), xytext=(cx, cy - r_cut - 30), arrowprops=dict(arrowstyle="<-", color="#c0392b", lw=1.8))

    ax.text(250, 40, "远场 FEM 连续体岩基（C3D4 四面体网格，底部与侧面固定约束）", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360")
    ax.text(380, 112, "近刀面 DEM 破岩剥落区（5,082 颗颗粒）", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#7e5109",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#f5b041", alpha=0.9))
    ax.text(508, 80, "FEM–DEM\n共生界面", ha="left", va="center", fontsize=8.6, fontweight="bold", color="#c0392b")
    ax.text(250, -18, "底面固定约束 (u_x = u_y = u_z = 0)", ha="center", va="top", fontsize=9.0, color="#2c3e50")

    geom_p = d_sin / "geom_cutter_symbiotic.png"
    fig.savefig(geom_p, dpi=240, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(geom_p, d_out / "combo_cutter_geometry.png")

    # PyVista VTK rendering: Symbiotic (mid & final) vs FullDEM (final)
    def render_cutter(case_dir: Path, pref: str, step: int) -> np.ndarray:
        m = pv.read(case_dir / f"{pref}-M-{step}.vtk")
        p = pv.read(case_dir / f"{pref}-dem-particles-{step}.vtk")
        # Filter extreme flying debris far outside ROI so camera stays locked on rock+cutter
        pts = p.points
        roi = (pts[:, 0] > -0.15) & (pts[:, 0] < 0.70) & (pts[:, 1] > -0.05) & (pts[:, 1] < 0.45) & (pts[:, 2] > -0.15) & (pts[:, 2] < 0.15)
        p_roi = p.extract_points(roi)
        m["vm_MPa"] = m["von_mises_stress"] * 1e-6 if "von_mises_stress" in m.cell_data else np.zeros(m.n_cells)
        spd = p_roi["speed"] if "speed" in p_roi.point_data else np.zeros(p_roi.n_points)
        p_roi["spd"] = spd

        pl = pv.Plotter(off_screen=True, window_size=[1400, 800])
        pl.set_background("white")
        pl.add_mesh(m, scalars="vm_MPa", cmap="coolwarm", clim=[0.0, 40.0], show_edges=False, smooth_shading=True, show_scalar_bar=False)
        sph = pv.Sphere(radius=1.0, theta_resolution=8, phi_resolution=8)
        pl.add_mesh(p_roi.glyph(scale="radius", geom=sph, orient=False), scalars="spd", cmap="YlOrRd", clim=[0.0, 1.5], smooth_shading=True, show_scalar_bar=False)
        pl.camera_position = [(0.36, 0.36, 1.15), (0.24, 0.24, 0.0), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.12)
        img = pl.screenshot(return_img=True)
        pl.close()
        return img

    sym_dir = BASE / "out-disc_cutter_roll_sym_iface2_e104_full_st158"
    sym_pref = "disc_cutter_roll_sym_iface2_e104_full_st158"
    dem_dir = BASE / "out-disc_cutter_roll_dem_formal_full_st158"
    dem_pref = "disc_cutter_roll_dem_formal_full_st158"

    img_sym_mid = render_cutter(sym_dir, sym_pref, 140000)
    img_sym_end = render_cutter(sym_dir, sym_pref, 280000)
    img_dem_end = render_cutter(dem_dir, dem_pref, 280000)

    save_img_arr(img_sym_mid, d_sin / "vtk_cutter_sym_mid.png")
    save_img_arr(img_sym_end, d_sin / "vtk_cutter_sym_final.png")
    save_img_arr(img_dem_end, d_sin / "vtk_cutter_dem_final.png")

    compose_row_or_grid(
        [
            ("(a) 局部共生滚刀破岩（中期 140k 步）", img_sym_mid),
            ("(b) 局部共生滚刀破岩（末期 280k 步，岩屑剥落）", img_sym_end),
            ("(c) 全域纯 DEM 参照（末期 280k 步）", img_dem_end),
        ],
        d_out / "combo_cutter_vtk_sym_vs_dem.png",
        "TBM 滚刀滚压破岩局部 FEM–DEM 共生 vs. 全域纯 DEM 3D VTK 效果图",
        1, 3, (15.5, 4.8),
    )
    print("[06 DiscCutter] DONE")


if __name__ == "__main__":
    build_01_cantilever()
    build_02_stress_wave()
    build_03_brazil()
    build_04_cornejo_skew()
    build_05_mode1()
    build_06_disc_cutter()
    print("\nALL 6 THESIS BENCHMARK GEOMETRY + VTK ARCHIVES COMPLETED!")
