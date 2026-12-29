"""
Generate publication-grade geometry schematic & PyVista 3D VTK fracture renderings for
Mode-I Dynamic Cracked Plate (Thesis §5.3 & §5.4).
Outputs:
  - figs/M1_fig00_geometry_schematic.png
  - figs/M1_fig04_vtk_fracture_evolution.png
  - figs/M1_fig05_vtk_width_comparison.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pyvista as pv

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

M1_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\ModeI_layered_plate")
FIG_DIR = M1_DIR / "figs"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def draw_geometry_schematic() -> None:
    fig = plt.figure(figsize=(13.5, 7.6), dpi=240)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.55, 1.0], hspace=0.22)

    # Top panel: detailed 3-point bending Mode-I plate schematic
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(-132, 132)
    ax.set_ylim(-22, 74)
    ax.set_aspect("equal")
    ax.axis("off")

    ax.text(0, 70, "(a) Mode-I 动态裂纹板三点弯冲击几何模型与局部 FEM–DEM 共生分区（对标 Zhou et al., 2022, PMMA）",
            ha="center", va="center", fontsize=11.5, fontweight="bold", color="#1a252f")

    # Left FEM wing [-110, -30], Center DEM [-30, +30], Right FEM wing [+30, +110], H = 50 mm
    ax.add_patch(patches.Rectangle((-110, 0), 80, 50, fc="#d6eaf8", ec="#1f4e79", lw=1.6))
    ax.add_patch(patches.Rectangle((30, 0), 80, 50, fc="#d6eaf8", ec="#1f4e79", lw=1.6))
    ax.add_patch(patches.Rectangle((-30, 0), 60, 50, fc="#fdebd0", ec="#b9770e", lw=1.6))

    # Subtle FEM mesh lines
    for gx in np.linspace(-110, -30, 11):
        ax.plot([gx, gx], [0, 50], color="#85c1e9", lw=0.55)
    for gx in np.linspace(30, 110, 11):
        ax.plot([gx, gx], [0, 50], color="#85c1e9", lw=0.55)
    for gy in np.linspace(0, 50, 7):
        ax.plot([-110, -30], [gy, gy], color="#85c1e9", lw=0.55)
        ax.plot([30, 110], [gy, gy], color="#85c1e9", lw=0.55)

    # Stylized HCP particles in center DEM strip
    xs_p = np.linspace(-27.5, 27.5, 19)
    ys_p = np.linspace(2.5, 47.5, 16)
    XX, YY = np.meshgrid(xs_p, ys_p)
    mask_notch = (np.abs(XX) <= 1.2) & (YY <= 6.0)
    ax.scatter(XX[~mask_notch], YY[~mask_notch], s=14, fc="#f5b041", ec="#9c640c", lw=0.35, alpha=0.82)

    # Sharp vertical pre-notch (5.0 mm)
    ax.add_patch(patches.Rectangle((-0.9, 0), 1.8, 5.5, fc="white", ec="#c0392b", lw=1.5, zorder=5))
    ax.annotate(r"预制竖直切口 $a_0$ = 5.0 mm", xy=(1.0, 3.0), xytext=(15, -10.5),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.2),
                fontsize=8.5, fontweight="bold", color="#c0392b", ha="left", va="center")

    # Symbiotic interfaces at x = +-30 mm
    for xi in (-30, 30):
        ax.plot([xi, xi], [-3, 53], color="#c0392b", ls="--", lw=1.8)
    ax.text(-34, 54.0, "FEM–DEM 界面", ha="right", va="bottom", fontsize=8.2, color="#c0392b", fontweight="bold")
    ax.text(34, 54.0, "FEM–DEM 界面", ha="left", va="bottom", fontsize=8.2, color="#c0392b", fontweight="bold")

    # Supports at x = +-90 mm
    for sx, slbl in [(-90, "左钢支座\n(固定铰)"), (90, "右钢支座\n(滚动铰)")]:
        ax.add_patch(patches.Rectangle((sx - 3, -5), 6, 5, fc="#5d6d7e", ec="#1b2631", lw=1.2))
        ax.text(sx, -7.5, slbl, ha="center", va="top", fontsize=8.0, color="#2c3e50")

    # Impact head at x = 0, y in [50, 55]
    ax.add_patch(patches.Rectangle((-3, 50), 6, 5, fc="#5d6d7e", ec="#1b2631", lw=1.2))
    ax.annotate("", xy=(0, 55), xytext=(0, 65), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.2))
    ax.text(4, 62.5, "刚体冲击压头  v = 1.5 / 2.0 / 2.5 m/s", ha="left", va="center", fontsize=8.8, fontweight="bold", color="#c0392b")

    # Region labels
    ax.text(-70, 25, "左侧 FEM 弹性翼\n(C3D4 四面体)", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#85c1e9", alpha=0.88))
    ax.text(70, 25, "右侧 FEM 弹性翼\n(C3D4 四面体)", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#85c1e9", alpha=0.88))
    ax.text(0, 28, "中央 HCP-DEM\n动态断裂区\nW_DEM = 40/60/80 mm\n(r = 0.625 mm, 4层厚)", ha="center", va="center", fontsize=8.4, fontweight="bold", color="#7e5109",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#f5b041", alpha=0.90))

    # Dimension arrows
    ax.annotate("", xy=(-90, -16), xytext=(90, -16), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.2))
    ax.text(0, -17.5, "支座跨距 S = 180 mm（板总长 L = 220 mm，厚度 B = 5.0 mm）", ha="center", va="top", fontsize=8.8, color="#2c3e50")
    ax.annotate("", xy=(118, 0), xytext=(118, 50), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.2))
    ax.text(121, 25, "H = 50 mm", ha="left", va="center", fontsize=8.8, color="#2c3e50", rotation=90)

    # Bottom panel: 4 partitioning configurations (W40 / W60 / W80 / FullDEM)
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 28)
    ax2.axis("off")
    ax2.text(50, 26.2, "(b) DEM 条带宽度敏感性与 §5.4 计算效能对照矩阵（相同总尺寸 220×50×5 mm）",
             ha="center", va="center", fontsize=11.0, fontweight="bold", color="#1a252f")

    configs = [
        ("W40 (共生)\nDEM: 5,867 颗", 40.0, 2),
        ("W60 (基准共生)\nDEM: 9,047 颗", 60.0, 27),
        ("W80 (共生)\nDEM: 12,227 颗", 80.0, 52),
        ("FullDEM (全域参照)\nDEM: 34,173 颗", 220.0, 77),
    ]
    bw, bh = 21.0, 9.5
    for lbl, w_mm, x_left in configs:
        frac = min(w_mm / 220.0, 1.0)
        dem_w = bw * frac
        fem_w = 0.5 * (bw - dem_w)
        y_b = 11.0
        if fem_w > 0:
            ax2.add_patch(patches.Rectangle((x_left, y_b), fem_w, bh, fc="#d6eaf8", ec="#1f4e79", lw=1.1))
            ax2.add_patch(patches.Rectangle((x_left + fem_w + dem_w, y_b), fem_w, bh, fc="#d6eaf8", ec="#1f4e79", lw=1.1))
        ax2.add_patch(patches.Rectangle((x_left + fem_w, y_b), dem_w, bh, fc="#f8c471", ec="#b9770e", lw=1.2))
        # Notch tick
        ax2.plot([x_left + bw / 2, x_left + bw / 2], [y_b, y_b + 1.8], color="#c0392b", lw=1.8)
        ax2.text(x_left + bw / 2, y_b - 2.0, lbl, ha="center", va="top", fontsize=8.6, fontweight="bold", color="#2c3e50")

    fig.savefig(FIG_DIR / "M1_fig00_geometry_schematic.png", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", FIG_DIR / "M1_fig00_geometry_schematic.png")


def render_single_plate_scene(out_dir: Path, prefix: str, step: int, zoom: float = 1.48) -> np.ndarray:
    m = pv.read(out_dir / f"{prefix}-M-{step}.vtk")
    p = pv.read(out_dir / f"{prefix}-dem-particles-{step}.vtk")
    b = pv.read(out_dir / f"{prefix}-dem-bonds-{step}.vtk")

    # Convert von Mises stress to MPa
    if "von_mises_stress" in m.cell_data:
        m["vm_MPa"] = m["von_mises_stress"] * 1e-6
    else:
        m["vm_MPa"] = np.zeros(m.n_cells)

    # Particle displacement magnitude (mm) for subtle color shading
    u_mag = np.linalg.norm(p["displacement"], axis=1) * 1e3
    p["u_mm"] = u_mag

    # Extract broken bonds only
    broken_mask = b["broken"] > 0.5
    broken_bonds = b.extract_cells(broken_mask) if np.any(broken_mask) else None

    pl = pv.Plotter(off_screen=True, window_size=[1500, 620])
    pl.set_background("white")

    # Render FEM mesh with von Mises stress (MPa)
    pl.add_mesh(
        m,
        scalars="vm_MPa",
        cmap="coolwarm",
        clim=[0.0, 28.0],
        show_edges=True,
        edge_color="#2c3e50",
        line_width=0.45,
        show_scalar_bar=False,
    )

    # Render DEM particles as 3D spheres
    sphere = pv.Sphere(radius=1.0, theta_resolution=8, phi_resolution=8)
    p_glyph = p.glyph(scale="radius", geom=sphere, orient=False)
    pl.add_mesh(
        p_glyph,
        scalars="u_mm",
        cmap="YlOrBr",
        clim=[0.0, 1.8],
        smooth_shading=True,
        opacity=0.88,
        show_scalar_bar=False,
    )

    # Render broken bonds in vivid crimson red (slightly in front of Z=+0.0028 so crack is crystal clear)
    if broken_bonds is not None and broken_bonds.n_cells > 0:
        pts_b = broken_bonds.points.copy()
        pts_b[:, 2] = 0.0032
        broken_front = broken_bonds.copy()
        broken_front.points = pts_b
        pl.add_mesh(
            broken_front,
            color="#e74c3c",
            line_width=4.0,
            render_lines_as_tubes=True,
        )

    # Slight 3D perspective from front-top-right to show real 3D plate thickness + full span
    pl.camera_position = [
        (0.015, 0.032, 0.275),
        (0.0, 0.025, 0.0),
        (0.0, 1.0, 0.0),
    ]
    pl.camera.zoom(zoom)
    img = pl.screenshot(return_img=True)
    pl.close()
    return img


def render_vtk_fracture_evolution() -> None:
    out_dir = M1_DIR / "stage1_full" / "out-M1_W60_v2p0_800us"
    prefix = "M1_W60_v2p0_800us"
    frames = [
        (10000, "(a) t = 400 μs（峰值载荷附近，缺口尖端起裂）"),
        (15200, "(b) t = 608 μs（Mode-I 主裂纹高速向上扩展，y_tip ≈ 22.4 mm）"),
        (19200, "(c) t = 768 μs（裂纹贯通全板至压头下方止裂，界面零虚裂）"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(13.0, 9.6), dpi=220)
    for ax, (step, title) in zip(axes, frames):
        img = render_single_plate_scene(out_dir, prefix, step, zoom=1.55)
        ax.imshow(img)
        ax.set_title(title, fontsize=10.8, fontweight="bold", loc="left", pad=4, color="#1a252f")
        ax.axis("off")

    fig.suptitle("Mode-I 动态裂纹板（W=60 mm, v=2.0 m/s）3D VTK 动态起裂与贯通演化图",
                 fontsize=12.5, fontweight="bold", y=0.985)
    plt.subplots_adjust(left=0.02, right=0.98, top=0.93, bottom=0.02, hspace=0.14)
    fig.savefig(FIG_DIR / "M1_fig04_vtk_fracture_evolution.png", dpi=220)
    plt.close(fig)
    print("Saved:", FIG_DIR / "M1_fig04_vtk_fracture_evolution.png")


def render_vtk_width_comparison() -> None:
    cases = [
        (M1_DIR / "stage2_width" / "out-M1_W40_v2p0_800us", "M1_W40_v2p0_800us", 20000, "(a) W = 40 mm 共生（5,867 颗 | 加速 3.24×）"),
        (M1_DIR / "stage1_full"  / "out-M1_W60_v2p0_800us", "M1_W60_v2p0_800us", 20000, "(b) W = 60 mm 基准共生（9,047 颗 | 加速 2.63×）"),
        (M1_DIR / "stage2_width" / "out-M1_W80_v2p0_800us", "M1_W80_v2p0_800us", 20000, "(c) W = 80 mm 共生（12,227 颗 | 加速 2.23×）"),
        (M1_DIR / "stage2_width" / "out-M1_FullDEM_v2p0_800us", "M1_FullDEM_v2p0_800us", 20000, "(d) FullDEM = 220 mm 全域参照（34,173 颗 | 1.00×）"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 6.8), dpi=220)
    for ax, (odir, pref, step, title) in zip(axes.flat, cases):
        img = render_single_plate_scene(odir, pref, step, zoom=1.52)
        ax.imshow(img)
        ax.set_title(title, fontsize=10.2, fontweight="bold", loc="left", pad=4, color="#1a252f")
        ax.axis("off")

    fig.suptitle("不同 DEM 条带宽度（W40 / W60 / W80）与全域纯 DEM 最终贯通裂纹 3D VTK 实景对比（t = 800 μs）",
                 fontsize=12.5, fontweight="bold", y=0.98)
    plt.subplots_adjust(left=0.015, right=0.985, top=0.91, bottom=0.02, wspace=0.05, hspace=0.14)
    fig.savefig(FIG_DIR / "M1_fig05_vtk_width_comparison.png", dpi=220)
    plt.close(fig)
    print("Saved:", FIG_DIR / "M1_fig05_vtk_width_comparison.png")


if __name__ == "__main__":
    draw_geometry_schematic()
    render_vtk_fracture_evolution()
    render_vtk_width_comparison()
