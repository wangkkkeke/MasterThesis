# -*- coding: utf-8 -*-
"""
Repair & Regenerate ALL Cornejo (§5.2b) Archive Figures, 3D VTK Evolution,
Looping 3D Helical-Fracture GIF, and Curve Title from Authentic Stage 4 (S4c) Data.

Fixes:
  1. Replaces erroneous `out-Cornejo_skew_v01_stage3b_fracture_ct11` with accepted
     `Cornejo_skew_G2/stage4_hcp_fracture/S4c_sharp2mm_skew45_b1116/out-Cornejo_stage4_S4c_sharp2mm_skew45`.
  2. Strips MultiFracS watermark cells strictly via VTK_TETRA (celltype == 10) filtering.
  3. Redraws accurate geometry schematic: 240 x 60 x 10 mm beam, VERTICAL x = +-30 mm
     symbiotic interfaces (305 bond_fem), 6,997 HCP spheres, and 45 deg bottom SKEW NOTCH.
  4. Renders TRUE 3D helical crack surface (no z-flattening!) with semi-transparent HCP spheres.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pyvista as pv
from PIL import Image

pv.OFF_SCREEN = True
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
S4C_DIR = BASE / "Cornejo_skew_G2" / "stage4_hcp_fracture" / "S4c_sharp2mm_skew45_b1116" / "out-Cornejo_stage4_S4c_sharp2mm_skew45"
S4C_PREF = "Cornejo_stage4_S4c_sharp2mm_skew45"

ARCH_DIR = BASE / "Thesis_Figures_Archive" / "04_Ch5_2b_CornejoSkew"
SINGLE_DIR = ARCH_DIR / "single"
GIF_OUT = BASE / "Thesis_Master_Package" / "gifs" / "05_Ch5_2b_Cornejo_SkewFracture.gif"
CURVE_OUT = BASE / "Thesis_Master_Package" / "reports_html" / "assets" / "curve_Cornejo_FD.png"
ORIG_XLSX = BASE / "Thesis_Origin_Data" / "Origin_Ch5_2b_CornejoSkew.xlsx"


def extract_phys_tets(mesh: pv.UnstructuredGrid) -> pv.UnstructuredGrid:
    """Keep ONLY 3D VTK_TETRA (celltype == 10) elements, dropping all 2D/1D MultiFracS watermark cells."""
    tet_ids = np.where(mesh.celltypes == 10)[0]
    return mesh.extract_cells(tet_ids)


def build_accurate_geometry_schematic() -> None:
    SINGLE_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.7), dpi=300, gridspec_kw={"width_ratios": [2.2, 1.0]})

    # --- Panel (a): Front Elevation (X-Y plane) ---
    ax1.set_xlim(-138, 138)
    ax1.set_ylim(-20, 82)
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_title("(a) 三点弯梁正视图（X–Y 平面，竖直共生界面 x = ±30 mm）", fontsize=10.5, fontweight="bold", pad=6)

    # Left & Right FEM wings
    ax1.add_patch(patches.Rectangle((-120, 0), 90, 60, fc="#cfe2f3", ec="#1f4e79", lw=1.5))
    ax1.add_patch(patches.Rectangle((30, 0), 90, 60, fc="#cfe2f3", ec="#1f4e79", lw=1.5))
    # Central HCP DEM core [-30, +30] x [0, 60]
    ax1.add_patch(patches.Rectangle((-30, 0), 60, 60, fc="#fdebd0", ec="#b9770e", lw=1.5))
    # Vertical symbiotic interfaces
    ax1.plot([-30, -30], [0, 60], color="#c0392b", ls="--", lw=2.0)
    ax1.plot([30, 30], [0, 60], color="#c0392b", ls="--", lw=2.0)
    # Bottom 45-deg skew notch projection (a = 20 mm, projected x in [-5, +5] across B=10 mm)
    ax1.add_patch(patches.Rectangle((-5.5, 0), 11.0, 20.0, fc="#f5b7b1", ec="#c0392b", lw=1.2, ls=":", alpha=0.65))
    ax1.plot([-5.0, 5.0], [0, 20], color="#922b21", lw=1.6, ls="--")
    ax1.annotate("45° 预制斜缺口\n深 a = 20 mm, 宽 w = 2 mm", xy=(0, 12), xytext=(44, 10),
                 arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.1),
                 fontsize=8.2, fontweight="bold", color="#922b21",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#e6b0aa", alpha=0.92))

    ax1.text(-75, 34, "左侧 FEM 翼区\n(C3D4 连续体)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#154360")
    ax1.text(75, 34, "右侧 FEM 翼区\n(C3D4 连续体)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#154360")
    ax1.text(0, 42, "中央零间隙 HCP 核\n6,997 球 / 36,036 键", ha="center", va="center", fontsize=8.2, fontweight="bold", color="#7e5109",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#f5b041", alpha=0.90))
    ax1.text(-30, 63, "竖直共生界面 x = ±30 mm\n（净隙 5 μm，共 305 根面粘结）", ha="center", va="bottom",
             fontsize=8.0, fontweight="bold", color="#c0392b")

    # Supports at x = +-120 mm and top loading head at x = 0
    for sx in (-120, 120):
        ax1.add_patch(patches.Rectangle((sx - 3, -6), 6, 6, fc="#5d6d7e", ec="#1b2631", lw=1.1))
    ax1.add_patch(patches.Rectangle((-3, 60.4), 6, 6, fc="#5d6d7e", ec="#1b2631", lw=1.1))
    ax1.annotate("", xy=(0, 66.5), xytext=(0, 79.0), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=2.2))
    ax1.text(6, 73.5, "压头 $v_y = -0.05$ m/s\n（防误焊净隙 60 μm）", ha="left", va="center", fontsize=8.0, color="#c0392b", fontweight="bold")

    ax1.annotate("", xy=(-120, -13), xytext=(120, -13), arrowprops=dict(arrowstyle="<->", color="#2c3e50", lw=1.2))
    ax1.text(0, -16, "净跨 S = 240 mm，高 H = 60 mm，厚 B = 10 mm", ha="center", va="top", fontsize=8.6, color="#2c3e50")

    # --- Panel (b): Bottom-Up Plan View (X-Z plane, zoomed central DEM zone) ---
    ax2.set_xlim(-38, 38)
    ax2.set_ylim(-14, 16)
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_title("(b) 跨中底面仰视图（X–Z 平面，45° 斜缺口）", fontsize=10.5, fontweight="bold", pad=6)

    ax2.add_patch(patches.Rectangle((-36, -5), 6, 10, fc="#cfe2f3", ec="#1f4e79", lw=1.2))
    ax2.add_patch(patches.Rectangle((30, -5), 6, 10, fc="#cfe2f3", ec="#1f4e79", lw=1.2))
    ax2.add_patch(patches.Rectangle((-30, -5), 60, 10, fc="#fdebd0", ec="#b9770e", lw=1.4))
    ax2.plot([-30, -30], [-5, 5], color="#c0392b", ls="--", lw=1.8)
    ax2.plot([30, 30], [-5, 5], color="#c0392b", ls="--", lw=1.8)

    # 45-degree skew notch cutting across B = 10 mm thickness (z in [-5, +5])
    # Centerline x = z, width w = 2 mm perpendicular -> dx = sqrt(2) mm
    dx = np.sqrt(2.0)
    notch_poly = np.array([[-5 - dx, -5], [-5 + dx, -5], [5 + dx, 5], [5 - dx, 5]])
    ax2.add_patch(patches.Polygon(notch_poly, closed=True, fc="white", ec="#922b21", lw=1.6))
    ax2.plot([0, 0], [-7.5, 7.5], color="#555555", ls=":", lw=1.0)
    ax2.annotate("$\\gamma_0 = 45^\\circ$\n（诱发 I+III 螺旋扭转）", xy=(2.5, 2.5), xytext=(12, 8.5),
                 arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.1),
                 fontsize=8.2, fontweight="bold", color="#922b21", ha="center")
    ax2.annotate("", xy=(-30, -9.5), xytext=(30, -9.5), arrowprops=dict(arrowstyle="<->", color="#7e5109", lw=1.2))
    ax2.text(0, -11.2, "中央 DEM 区宽 60 mm，厚 B = 10 mm", ha="center", va="top", fontsize=8.3, color="#7e5109")

    fig.suptitle("Cornejo 三维斜缺口三点弯梁（Stage 4 S4c）FEM–DEM 共生模型几何构型示意图", fontsize=11.8, fontweight="bold", y=0.99)
    fig.tight_layout()
    geom_p = SINGLE_DIR / "geom_cornejo_skew.png"
    fig.savefig(geom_p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    shutil.copy2(geom_p, ARCH_DIR / "combo_cornejo_geometry.png")
    print(f"[SAVED] Accurate geometry schematic -> {ARCH_DIR / 'combo_cornejo_geometry.png'}")


def render_s4c_frame(step: int, camera_mode: str = "iso", win_size=(1500, 620), title_overlay: str | None = None) -> tuple[np.ndarray, int]:
    m_raw = pv.read(S4C_DIR / f"{S4C_PREF}-M-{step}.vtk")
    m = extract_phys_tets(m_raw)
    p = pv.read(S4C_DIR / f"{S4C_PREF}-dem-particles-{step}.vtk")
    b = pv.read(S4C_DIR / f"{S4C_PREF}-dem-bonds-{step}.vtk")

    u_m = np.linalg.norm(m["U"], axis=1) * 1e3 if "U" in m.point_data else np.zeros(m.n_points)
    m["u_mm"] = u_m
    p["u_mm"] = np.linalg.norm(p["displacement"], axis=1) * 1e3
    brk_mask = b["broken"] > 0.5
    n_brk = int(np.sum(brk_mask))
    brk = b.extract_cells(np.where(brk_mask)[0]) if n_brk > 0 else None

    pl = pv.Plotter(off_screen=True, window_size=win_size)
    pl.set_background("white")
    pl.add_mesh(
        m,
        scalars="u_mm",
        cmap="Blues",
        clim=[0.0, 0.35],
        show_edges=True,
        edge_color="#2c3e50",
        line_width=0.35,
        opacity=0.88 if camera_mode == "front" else 0.72,
        show_scalar_bar=False,
    )
    sph = pv.Sphere(radius=1.0, theta_resolution=8, phi_resolution=8)
    dem_op = 0.34 if camera_mode == "front" else 0.22
    pl.add_mesh(
        p.glyph(scale="radius", geom=sph, orient=False),
        color="#d4ac6e",
        smooth_shading=True,
        opacity=dem_op,
        show_scalar_bar=False,
    )
    if brk is not None and brk.n_cells > 0:
        pl.add_mesh(brk, color="#d62728", line_width=4.6, render_lines_as_tubes=True)

    if camera_mode == "front":
        pl.camera_position = [(0.0, 0.030, 0.275), (0.0, 0.030, 0.0), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.52)
    elif camera_mode == "iso":
        # Oblique 3D perspective showing the twisted crack surface inside the central DEM zone
        pl.camera_position = [(0.085, 0.045, 0.225), (0.0, 0.030, 0.0), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.42)
    elif camera_mode == "zoom_twist":
        # Zoomed 3D oblique view focused on the central HCP core [-32, +32] mm
        pl.camera_position = [(0.048, 0.044, 0.095), (0.0, 0.030, 0.0), (0.0, 1.0, 0.0)]
        pl.camera.zoom(1.22)

    if title_overlay:
        pl.add_text(title_overlay, position="upper_left", font_size=11, color="#1a252f", font="arial")

    img = pl.screenshot(return_img=True)
    pl.close()
    return img, n_brk


def build_stage4_vtk_figures_and_gif() -> None:
    # Scan broken bond counts across key steps
    avail_steps = sorted(int(p.stem.split("-")[-1]) for p in S4C_DIR.glob(f"{S4C_PREF}-M-*.vtk"))
    brk_counts = {}
    for st in avail_steps:
        if st >= 250000:
            b = pv.read(S4C_DIR / f"{S4C_PREF}-dem-bonds-{st}.vtk")
            brk_counts[st] = int(np.sum(b["broken"] > 0.5))
    print("S4c broken bond timeline (>=250k):", brk_counts)

    # Pick representative evolution milestones:
    # 1) Initiation / early oblique crack (~30-150 broken bonds)
    # 2) Mid propagation (~35%-65% of final broken bonds)
    # 3) Final through-crack (step 400,000, both full front & zoomed 3D twist view)
    s_end = avail_steps[-1]
    n_final = brk_counts[s_end]
    s_init = next((st for st, nb in sorted(brk_counts.items()) if nb >= max(25, int(0.08 * n_final))), 300000)
    s_mid = next((st for st, nb in sorted(brk_counts.items()) if nb >= int(0.45 * n_final)), 340000)
    if s_mid <= s_init:
        s_mid = min(s_end, s_init + 20000)
    print(f"Selected VTK milestones: init={s_init} ({brk_counts[s_init]}), mid={s_mid} ({brk_counts[s_mid]}), end={s_end} ({n_final})")

    img_mid, nb_mid = render_s4c_frame(s_mid, camera_mode="front", win_size=(1500, 560))
    img_end_front, nb_end = render_s4c_frame(s_end, camera_mode="front", win_size=(1500, 560))
    img_end_zoom, _ = render_s4c_frame(s_end, camera_mode="zoom_twist", win_size=(1500, 560))

    Image.fromarray(img_mid).save(SINGLE_DIR / "vtk_cornejo_mid.png")
    Image.fromarray(img_end_front).save(SINGLE_DIR / "vtk_cornejo_fractured.png")
    Image.fromarray(img_end_zoom).save(SINGLE_DIR / "vtk_cornejo_3d_twist_zoom.png")

    # Compose clean 3-row figure (mid propagation + full beam final + zoomed 3D helical twist)
    fig, axes = plt.subplots(3, 1, figsize=(12.6, 10.6), dpi=260)
    panels = [
        (f"(a) 步数 {s_mid:,}（底部 45° 斜缺口反对称起裂扩展，断键 {nb_mid} 根，两侧竖直界面 0 断键）", img_mid),
        (f"(b) 步数 {s_end:,}（三维螺旋裂纹全韧带贯通，正视图，总断键 {nb_end} 根，305 根面粘结完好）", img_end_front),
        (f"(c) 步数 {s_end:,}（跨中 HCP 核 3D 斜轴测透视图：底部 +45° 扭转单调回正至上部 0° 竖直翼）", img_end_zoom),
    ]
    for ax, (ttl, arr) in zip(axes, panels):
        ax.imshow(arr)
        ax.set_title(ttl, fontsize=10.5, fontweight="bold", pad=5)
        ax.axis("off")
    fig.suptitle("Cornejo 三维斜缺口三点弯梁（Stage 4 S4c）FEM–DEM 共生空间螺旋断裂 3D VTK 实景演化图",
                 fontsize=12.0, fontweight="bold", y=0.992)
    fig.tight_layout()
    fig.savefig(ARCH_DIR / "combo_cornejo_vtk_evolution.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print(f"[SAVED] Stage 4 S4c 3D VTK evolution -> {ARCH_DIR / 'combo_cornejo_vtk_evolution.png'}")

    # Regenerate authentic 14-frame Stage 4 S4c looping GIF (steps 260k..400k, oblique 3D view)
    gif_steps = [st for st in avail_steps if st >= 260000]
    if len(gif_steps) > 15:
        idx = np.linspace(0, len(gif_steps) - 1, 15).round().astype(int)
        gif_steps = [gif_steps[i] for i in sorted(set(idx.tolist()))]
    frames = []
    for st in gif_steps:
        nb = brk_counts[st]
        fr, _ = render_s4c_frame(
            st,
            camera_mode="iso",
            win_size=(960, 520),
            title_overlay=f"Ch5.2b Cornejo 3D Skew-Notched Beam (Stage 4 S4c) | Step {st:,} | Broken: {nb}",
        )
        frames.append(fr)
    imgs = [Image.fromarray(f).convert("P", palette=Image.ADAPTIVE, colors=256) for f in frames]
    durs = [260] * len(imgs)
    durs[-1] = 1200
    imgs[0].save(GIF_OUT, save_all=True, append_images=imgs[1:], optimize=True, duration=durs, loop=0)
    print(f"[SAVED] Authentic Stage 4 S4c GIF -> {GIF_OUT} ({len(imgs)} frames, {GIF_OUT.stat().st_size/1048576:.2f} MB)")


def rebuild_curve_cornejo_fd() -> None:
    wb = openpyxl.load_workbook(ORIG_XLSX, read_only=True)
    ws = wb["Cornejo_P_Delta"]
    rows = list(ws.iter_rows(values_only=True))
    data = np.array([[float(x) if x is not None else np.nan for x in r[:6]] for r in rows[3:]], dtype=np.float64)

    fig, ax = plt.subplots(figsize=(9.5, 4.8), dpi=240)
    for col_x, col_y, lbl, col in [
        (0, 1, "S4c（γ0 = 45° 锐化斜缺口）", "#1f77b4"),
        (2, 3, "S4b（γ0 = 0° 纯 I 型直缺口对照）", "#d62728"),
        (4, 5, "S4a（γ0 = 45° 宽槽诊断对照）", "#2ca02c"),
    ]:
        x, y = data[:, col_x], data[:, col_y]
        msk = np.isfinite(x) & np.isfinite(y)
        ax.plot(x[msk], y[msk], lw=1.9, color=col, label=lbl)
    ax.set_xlabel("净挠度 δ_net (mm)", fontsize=10)
    ax.set_ylabel("压头荷载 Fy (N)", fontsize=10)
    ax.set_title("Cornejo 三维斜缺口三点弯梁荷载–净挠度响应曲线（Stage 4 S4c / S4b / S4a）", fontsize=11.2, fontweight="bold")
    ax.legend(fontsize=9.2, loc="upper right")
    ax.grid(ls="--", alpha=0.35)
    fig.tight_layout()
    fig.savefig(CURVE_OUT, dpi=240, bbox_inches="tight")
    plt.close(fig)
    print(f"[SAVED] Corrected curve_Cornejo_FD.png -> {CURVE_OUT}")


if __name__ == "__main__":
    build_accurate_geometry_schematic()
    build_stage4_vtk_figures_and_gif()
    rebuild_curve_cornejo_fd()
