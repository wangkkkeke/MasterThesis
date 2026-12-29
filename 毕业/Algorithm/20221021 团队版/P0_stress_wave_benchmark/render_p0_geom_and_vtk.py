"""
Generate publication-grade geometry schematic & PyVista 3D VTK rendering for
P0 1D Elastic Stress Wave Benchmark (Thesis §4.3).
Outputs:
  - figs/P0_fig00_geometry_schematic.png
  - figs/P0_fig05_vtk_wave_propagation.png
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

P0_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
FIG_DIR = P0_DIR / "figs"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def draw_geometry_schematic() -> None:
    fig, ax = plt.subplots(figsize=(13.8, 6.8), dpi=240)
    ax.set_xlim(-38, 465)
    ax.set_ylim(-22, 275)
    ax.axis("off")

    ax.text(195, 263, "一维弹性应力波跨 FEM–DEM 界面验证算例几何模型与测点布置示意图（杆长 L=400 mm，截面 12×12 mm）",
            ha="center", va="center", fontsize=12.2, fontweight="bold", color="#1a252f")

    models = [
        ("Model A\n纯 FEM 基准杆", 185, "fem_only"),
        ("Model B (raw / match)\n纯 DEM 标定杆", 112, "dem_only"),
        ("Model C (raw / match)\nFEM–DEM 共生耦合杆", 38, "coupled"),
    ]

    bar_h = 28
    for label, y0, kind in models:
        ax.text(-35, y0 + bar_h / 2, label, ha="left", va="center", fontsize=9.5, fontweight="bold", color="#1f4e79")
        x0 = 40
        L = 336  # maps 0..400 mm -> x0..x0+L (0.84 px per mm)

        if kind == "fem_only":
            rect = patches.Rectangle((x0, y0), L, bar_h, fc="#d6eaf8", ec="#1f4e79", lw=1.6)
            ax.add_patch(rect)
            for gx in np.linspace(x0 + 16, x0 + L - 16, 19):
                ax.plot([gx, gx], [y0, y0 + bar_h], color="#85c1e9", lw=0.6)
            ax.plot([x0, x0 + L], [y0 + bar_h / 2, y0 + bar_h / 2], color="#85c1e9", lw=0.6)
            ax.text(x0 + L / 2, y0 + bar_h / 2, r"FEM 连续体区域（C3D4 四面体网格，E=28 GPa, $\nu$=0.20, $\rho$=2400 $\mathrm{kg/m^3}$）",
                    ha="center", va="center", fontsize=8.8, color="#154360")

        elif kind == "dem_only":
            rect = patches.Rectangle((x0, y0), L, bar_h, fc="#fdebd0", ec="#b9770e", lw=1.6)
            ax.add_patch(rect)
            xs_c = np.linspace(x0 + 6, x0 + L - 6, 46)
            for row, ry in enumerate([y0 + 7, y0 + 14, y0 + 21]):
                off = 3.2 if row % 2 else 0.0
                ax.scatter(xs_c + off * 0.5, np.full_like(xs_c, ry), s=17, facecolors="#f5b041", edgecolors="#9c640c", lw=0.45, alpha=0.85)
            ax.text(x0 + L / 2, y0 + bar_h + 7.5, r"DEM 密排颗粒区（HCP 球径 r=0.7468 mm；B-match 经等效密度 $\rho_{\mathrm{eff}}$ 与波速 $c_2$ 双标定）",
                    ha="center", va="bottom", fontsize=8.5, color="#7e5109")

        elif kind == "coupled":
            r_fem = patches.Rectangle((x0, y0), L / 2, bar_h, fc="#d6eaf8", ec="#1f4e79", lw=1.6)
            ax.add_patch(r_fem)
            for gx in np.linspace(x0 + 16, x0 + L / 2 - 16, 9):
                ax.plot([gx, gx], [y0, y0 + bar_h], color="#85c1e9", lw=0.6)
            ax.plot([x0, x0 + L / 2], [y0 + bar_h / 2, y0 + bar_h / 2], color="#85c1e9", lw=0.6)
            ax.text(x0 + L / 4, y0 + bar_h + 7.5, "左侧 FEM 域 (0 ~ 200 mm)", ha="center", va="bottom", fontsize=8.6, color="#154360", fontweight="bold")

            r_dem = patches.Rectangle((x0 + L / 2, y0), L / 2, bar_h, fc="#fdebd0", ec="#b9770e", lw=1.6)
            ax.add_patch(r_dem)
            xs_c = np.linspace(x0 + L / 2 + 6, x0 + L - 6, 23)
            for row, ry in enumerate([y0 + 7, y0 + 14, y0 + 21]):
                off = 3.2 if row % 2 else 0.0
                ax.scatter(xs_c + off * 0.5, np.full_like(xs_c, ry), s=17, facecolors="#f5b041", edgecolors="#9c640c", lw=0.45, alpha=0.85)
            ax.text(x0 + 3 * L / 4, y0 + bar_h + 7.5, "右侧 DEM 域 (200 ~ 400 mm)", ha="center", va="bottom", fontsize=8.6, color="#7e5109", fontweight="bold")

            ax.plot([x0 + L / 2, x0 + L / 2], [y0 - 6, y0 + bar_h + 8], color="#c0392b", lw=2.2, ls="--")
            ax.text(x0 + L / 2 + 4, y0 - 8, "FEM–DEM 界面\n(s=200 mm)", ha="left", va="top", fontsize=8.2, fontweight="bold", color="#c0392b")

        ax.annotate("", xy=(x0, y0 + bar_h / 2), xytext=(x0 - 20, y0 + bar_h / 2),
                    arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.0))
        ax.text(x0 - 10, y0 + bar_h + 3, r"脉冲 $v_0(t)$", ha="center", va="bottom", fontsize=8.0, color="#c0392b")

        if kind == "coupled":
            stations = [
                (0.0, "Load\n(0)", "center"),
                (100.0, "M1\n(100)", "center"),
                (175.0, "M1b\n(175)", "right"),
                (200.0, "", "center"),
                (300.0, "M2m\n(300)", "center"),
            ]
            for s_mm, s_lbl, ha_mode in stations:
                sx = x0 + s_mm * 0.84
                ax.plot(sx, y0 + bar_h / 2, "o", ms=5.5, mfc="#e74c3c", mec="white", mew=0.9, zorder=6)
                if s_lbl:
                    dx_off = -3 if ha_mode == "right" else 0
                    ax.text(sx + dx_off, y0 - 7, s_lbl, ha=ha_mode, va="top", fontsize=7.9, color="#2c3e50")

    ax.annotate("", xy=(40, -10), xytext=(376, -10), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.3))
    ax.text(208, -14, "总杆长 L = 400 mm（FEM 段 200 mm + DEM 段 200 mm，截面 12 mm × 12 mm）",
            ha="center", va="top", fontsize=9.2, color="#2c3e50")

    # Inset pulse shape placed cleanly in right margin with zero overlap
    ax_in = fig.add_axes([0.81, 0.34, 0.16, 0.28])
    t_p = np.linspace(0, 60, 200)
    v_p = np.where(t_p < 10, 0.5 * (1 - np.cos(np.pi * t_p / 10)), 1.0)
    ax_in.plot(t_p, v_p, color="#c0392b", lw=1.8)
    ax_in.fill_between(t_p, 0, v_p, color="#f5b7b1", alpha=0.45)
    ax_in.set_title("左端入射速度脉冲", fontsize=8.5, pad=4)
    ax_in.set_xlabel("t (μs)", fontsize=7.8)
    ax_in.set_ylabel(r"$v / v_0$", fontsize=8.0)
    ax_in.tick_params(labelsize=7.2)
    ax_in.grid(alpha=0.3)

    fig.savefig(FIG_DIR / "P0_fig00_geometry_schematic.png", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Saved:", FIG_DIR / "P0_fig00_geometry_schematic.png")


def render_vtk_wave_propagation() -> None:
    out_dir = P0_DIR / "formal_46000" / "out-P0_C_match_coupled"
    # dt = 2.5e-9 s -> step 12000 = 30 us, 24000 = 60 us (crossing interface!), 36000 = 90 us (in DEM!)
    frames = [
        (12000, "t = 30.0 μs（入射波在左侧 FEM 段传播）"),
        (24000, "t = 60.0 μs（应力波跨越 FEM–DEM 界面瞬间）"),
        (36000, "t = 90.0 μs（透射波进入右侧 DEM 颗粒段传播）"),
    ]

    imgs = []
    # Determine unified velocity scale from step 24000
    m_ref = pv.read(out_dir / "P0_C_match_coupled-M-24000.vtk")
    v_scale = float(np.percentile(np.abs(m_ref["V"][:, 1]), 99.5))
    v_max = max(v_scale, 1e-4)

    for step, title in frames:
        m = pv.read(out_dir / f"P0_C_match_coupled-M-{step}.vtk")
        p = pv.read(out_dir / f"P0_C_match_coupled-dem-particles-{step}.vtk")

        # Axial velocity along -Y propagation direction: v_prop = -Vy (positive forward)
        m["v_axial"] = -m["V"][:, 1]
        p["v_axial"] = -p["velocity"][:, 1]

        # Build 3D sphere glyphs for DEM particles
        sphere = pv.Sphere(radius=1.0, theta_resolution=10, phi_resolution=10)
        p_glyph = p.glyph(scale="radius", geom=sphere, orient=False)

        pl = pv.Plotter(off_screen=True, window_size=[1800, 420])
        pl.set_background("white")
        pl.add_mesh(
            m,
            scalars="v_axial",
            cmap="turbo",
            clim=[-0.15 * v_max, 1.05 * v_max],
            show_edges=True,
            edge_color="#34495e",
            line_width=0.35,
            show_scalar_bar=False,
        )
        pl.add_mesh(
            p_glyph,
            scalars="v_axial",
            cmap="turbo",
            clim=[-0.15 * v_max, 1.05 * v_max],
            smooth_shading=True,
            show_scalar_bar=False,
        )

        # Camera along -X so Y=0 (FEM) is on the LEFT and Y=-0.40 (DEM) is on the RIGHT (wave propagates left -> right)
        pl.camera_position = [
            (-0.28, -0.20, 0.055),
            (0.0, -0.20, 0.0),
            (0.0, 0.0, 1.0),
        ]
        pl.camera.zoom(3.2)
        img = pl.screenshot(return_img=True)
        pl.close()
        imgs.append((title, img))

    # Compose clean 3-row figure with unified colorbar & interface annotation
    fig, axes = plt.subplots(3, 1, figsize=(13.5, 6.8), dpi=220)
    for ax, (title, img) in zip(axes, imgs):
        ax.imshow(img)
        ax.set_title(title, fontsize=10.5, fontweight="bold", loc="left", pad=4, color="#1a252f")
        ax.axis("off")
        # Mark interface at exact horizontal center
        h, w = img.shape[:2]
        ax.axvline(w * 0.50, color="#c0392b", ls="--", lw=1.3, alpha=0.85)
        ax.text(w * 0.25, h * 0.14, "FEM 连续体段 (C3D4)", color="#154360", fontsize=9, fontweight="bold",
                ha="center", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#85c1e9", alpha=0.85))
        ax.text(w * 0.75, h * 0.14, "DEM 密排颗粒段 (HCP 3D 球体)", color="#7e5109", fontsize=9, fontweight="bold",
                ha="center", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#f5b041", alpha=0.85))

    # Shared colorbar on the right
    sm = plt.cm.ScalarMappable(cmap="turbo", norm=plt.Normalize(vmin=-0.15 * v_max * 1e3, vmax=1.05 * v_max * 1e3))
    cbar_ax = fig.add_axes([0.92, 0.12, 0.018, 0.76])
    cbar = fig.colorbar(sm, cax=cbar_ax)
    cbar.set_label("轴向质点速度 v_axial (mm/s)", fontsize=10)

    fig.suptitle("Model C-match 一维弹性应力波跨 FEM–DEM 界面传播 3D VTK 实时渲染图",
                 fontsize=12.5, fontweight="bold", y=0.98)
    plt.subplots_adjust(left=0.02, right=0.90, top=0.90, bottom=0.03, hspace=0.24)
    fig.savefig(FIG_DIR / "P0_fig05_vtk_wave_propagation.png", dpi=220)
    plt.close(fig)
    print("Saved:", FIG_DIR / "P0_fig05_vtk_wave_propagation.png")


if __name__ == "__main__":
    draw_geometry_schematic()
    render_vtk_wave_propagation()
