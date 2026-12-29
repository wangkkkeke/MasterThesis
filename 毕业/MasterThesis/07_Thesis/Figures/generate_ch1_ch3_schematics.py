# -*- coding: utf-8 -*-
"""
Generate all 13 pure-monochrome, publication-grade 300-DPI 3D wireframe &
flowchart schematic figures for Chapters 1, 2, and 3 (both PNG and SVG).

Style Rules (De-AI Scientific Monochrome Standard, matching CUG senior theses & CMAME/IJRMMS):
  1. Pure black-and-white / neutral grayscale only (#000000, #333333, #E0E0E0, #F2F2F2, #FFFFFF).
  2. Typography: Times New Roman + SimSun (宋体) + STIX math (zero sans-serif PPT look).
  3. Sharp right-angle boxes & Visio diamonds (zero pastel rounded bubbles).
  4. No redundant figure-top bold title (Word caption sits below); multi-panel labels (a), (b) sit below sub-panels.
  5. True 3D axonometric wireframes for tetrahedra (C3D4), 3D latitude-equator spheres, and 3D prismatic/box/hole topologies.
"""
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, FancyArrowPatch, Polygon, Rectangle

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["SimSun", "STSong"]
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["axes.unicode_minus"] = False

OUT_DIR = r"D:\WK\毕业\MasterThesis\07_Thesis\Figures\schematics"
os.makedirs(OUT_DIR, exist_ok=True)

BLK = "#000000"
DKG = "#333333"
MDG = "#666666"
G_HDR = "#DFDFDF"
G_SUB = "#EFEFEF"
G_FACET = "#E6E6E6"
WHT = "#FFFFFF"


def save(fig, name):
    png = os.path.join(OUT_DIR, f"{name}.png")
    svg = os.path.join(OUT_DIR, f"{name}.svg")
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    fig.savefig(svg, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    plt.close(fig)
    print(f"Saved {name}.png ({os.path.getsize(png):,} B)")


# ---------------- PRIMITIVE HELPERS ----------------

def box_rect(ax, x, y, w, h, text="", fc=WHT, ec=BLK, lw=1.0, dashed=False,
             fs=9.0, bold=False, ha="center", hatch=None, z=3):
    ls = (0, (4, 3)) if dashed else "solid"
    r = Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec, linewidth=lw,
                  linestyle=ls, hatch=hatch, zorder=z)
    ax.add_patch(r)
    if text:
        tx = (x + 0.035 * w) if ha == "left" else (x + w / 2.0)
        ax.text(tx, y + h / 2.0, text, ha=ha, va="center", color=BLK,
                fontsize=fs, fontweight="bold" if bold else "normal",
                linespacing=1.28, zorder=z + 2)
    return r


def box_diamond(ax, xc, yc, w, h, text="", fc=G_SUB, ec=BLK, lw=1.05, fs=8.6, bold=False, z=3):
    pts = [(xc, yc + h / 2), (xc + w / 2, yc), (xc, yc - h / 2), (xc - w / 2, yc)]
    p = Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=z)
    ax.add_patch(p)
    if text:
        ax.text(xc, yc, text, ha="center", va="center", color=BLK,
                fontsize=fs, fontweight="bold" if bold else "normal",
                linespacing=1.22, zorder=z + 2)
    return p


def arr_line(ax, p1, p2, lw=1.1, color=BLK, style="-|>", ms=11, dashed=False, rad=0.0, z=4):
    ls = (0, (3.5, 2.5)) if dashed else "solid"
    a = FancyArrowPatch(p1, p2, arrowstyle=style, mutation_scale=ms,
                        linewidth=lw, color=color, linestyle=ls,
                        connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0, zorder=z)
    ax.add_patch(a)


def ortho_arrow(ax, pts, lw=1.05, color=BLK, arrow=True, dashed=False, ms=10.5, z=4):
    ls = (0, (3.5, 2.5)) if dashed else "solid"
    if len(pts) > 2:
        ax.plot([p[0] for p in pts[:-1]], [p[1] for p in pts[:-1]],
                color=color, lw=lw, linestyle=ls, solid_joinstyle="miter", zorder=z)
    if arrow:
        arr_line(ax, pts[-2], pts[-1], lw=lw, color=color, ms=ms, dashed=dashed, z=z)
    else:
        ax.plot([p[0] for p in pts], [p[1] for p in pts],
                color=color, lw=lw, linestyle=ls, solid_joinstyle="miter", zorder=z)


def draw_double_hollow_arrow(ax, xc, yc, w=0.52, h=0.26, lw=1.1, z=5):
    """Classic CUG academic hollow double-headed equivalence arrow (<=>) like Liu Jianchao Fig 3.16."""
    hw = w / 2.0
    hh = h / 2.0
    bh = hh * 0.46
    tip = hw * 0.42
    pts = [
        (xc - hw, yc),
        (xc - hw + tip, yc + hh),
        (xc - hw + tip, yc + bh),
        (xc + hw - tip, yc + bh),
        (xc + hw - tip, yc + hh),
        (xc + hw, yc),
        (xc + hw - tip, yc - hh),
        (xc + hw - tip, yc - bh),
        (xc - hw + tip, yc - bh),
        (xc - hw + tip, yc - hh),
    ]
    ax.add_patch(Polygon(pts, closed=True, fc=WHT, ec=BLK, lw=lw, zorder=z))


def draw_3d_sphere(ax, cx, cy, r, fc="#F8F8F8", ec=BLK, lw=1.15, show_center=False, z=5):
    """Draw a 3D wireframe sphere with outer contour, front/back equator arcs, and meridian arc."""
    c = Circle((cx, cy), r, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=z)
    ax.add_patch(c)
    # Front equator (lower half ellipse) & back equator (upper dashed ellipse)
    ax.add_patch(Arc((cx, cy), 2 * r, 0.56 * r, angle=0, theta1=180, theta2=360,
                     edgecolor=ec, lw=lw * 0.65, zorder=z + 0.1))
    ax.add_patch(Arc((cx, cy), 2 * r, 0.56 * r, angle=0, theta1=0, theta2=180,
                     edgecolor=MDG, lw=lw * 0.55, ls=(0, (2.5, 2.5)), zorder=z + 0.1))
    # Front vertical meridian arc
    ax.add_patch(Arc((cx, cy), 0.62 * r, 2 * r, angle=12, theta1=-90, theta2=90,
                     edgecolor=MDG, lw=lw * 0.55, zorder=z + 0.1))
    if show_center:
        ax.plot([cx], [cy], "o", color=BLK, markersize=3.2, zorder=z + 0.3)


def iso_proj(X, Y, Z, ox=0.0, oy=0.0, sx=1.0, sy=1.0):
    """Clean 3D cabinet/axonometric projection: X right, Y up, Z depth oblique."""
    px = ox + sx * (X + 0.42 * Z)
    py = oy + sy * (Y + 0.28 * Z)
    return (px, py)


def draw_3d_fem_block(ax, x0, y0, dx, dy, dz, nx=2, ny=2, nz=1, ox=0, oy=0, s=1.0, fc="#F3F3F3", lw=0.85, z=2):
    """Draw a 3D hexahedral block subdivided into surface triangular C3D4 facets + dashed hidden edges."""
    # Front face (Z=0), Top face (Y=y0+dy), Right face (X=x0+dx)
    F = [iso_proj(x0, y0, 0, ox, oy, s, s), iso_proj(x0 + dx, y0, 0, ox, oy, s, s),
         iso_proj(x0 + dx, y0 + dy, 0, ox, oy, s, s), iso_proj(x0, y0 + dy, 0, ox, oy, s, s)]
    T = [iso_proj(x0, y0 + dy, 0, ox, oy, s, s), iso_proj(x0 + dx, y0 + dy, 0, ox, oy, s, s),
         iso_proj(x0 + dx, y0 + dy, dz, ox, oy, s, s), iso_proj(x0, y0 + dy, dz, ox, oy, s, s)]
    R = [iso_proj(x0 + dx, y0, 0, ox, oy, s, s), iso_proj(x0 + dx, y0, dz, ox, oy, s, s),
         iso_proj(x0 + dx, y0 + dy, dz, ox, oy, s, s), iso_proj(x0 + dx, y0 + dy, 0, ox, oy, s, s)]
    ax.add_patch(Polygon(F, closed=True, fc=fc, ec=BLK, lw=lw, zorder=z))
    ax.add_patch(Polygon(T, closed=True, fc="#EAEAEA", ec=BLK, lw=lw, zorder=z))
    ax.add_patch(Polygon(R, closed=True, fc="#E2E2E2", ec=BLK, lw=lw, zorder=z))

    # Subdivide front face into C3D4 triangles
    for i in range(nx):
        for j in range(ny):
            xa, xb = x0 + i * dx / nx, x0 + (i + 1) * dx / nx
            ya, yb = y0 + j * dy / ny, y0 + (j + 1) * dy / ny
            p00 = iso_proj(xa, ya, 0, ox, oy, s, s)
            p10 = iso_proj(xb, ya, 0, ox, oy, s, s)
            p11 = iso_proj(xb, yb, 0, ox, oy, s, s)
            p01 = iso_proj(xa, yb, 0, ox, oy, s, s)
            ax.plot([p10[0], p11[0]], [p10[1], p11[1]], color=BLK, lw=lw * 0.7, zorder=z + 0.1)
            ax.plot([p01[0], p11[0]], [p01[1], p11[1]], color=BLK, lw=lw * 0.7, zorder=z + 0.1)
            ax.plot([p00[0], p11[0]], [p00[1], p11[1]], color=DKG, lw=lw * 0.6, zorder=z + 0.1)

    # Subdivide top face into C3D4 triangles
    for i in range(nx):
        for k in range(nz):
            xa, xb = x0 + i * dx / nx, x0 + (i + 1) * dx / nx
            za, zb = k * dz / nz, (k + 1) * dz / nz
            p00 = iso_proj(xa, y0 + dy, za, ox, oy, s, s)
            p11 = iso_proj(xb, y0 + dy, zb, ox, oy, s, s)
            p10 = iso_proj(xb, y0 + dy, za, ox, oy, s, s)
            p01 = iso_proj(xa, y0 + dy, zb, ox, oy, s, s)
            ax.plot([p10[0], p11[0]], [p10[1], p11[1]], color=BLK, lw=lw * 0.65, zorder=z + 0.1)
            ax.plot([p01[0], p11[0]], [p01[1], p11[1]], color=BLK, lw=lw * 0.65, zorder=z + 0.1)
            ax.plot([p00[0], p11[0]], [p00[1], p11[1]], color=DKG, lw=lw * 0.55, zorder=z + 0.1)


def draw_fem_grid_2d(ax, x0, y0, w, h, nx=4, ny=3, fc="#F5F5F5", ec=BLK, lw=0.75):
    dx, dy = w / nx, h / ny
    for i in range(nx):
        for j in range(ny):
            xa, ya = x0 + i * dx, y0 + j * dy
            ax.add_patch(Polygon([[xa, ya], [xa + dx, ya], [xa + dx, ya + dy]], fc=fc, ec=ec, lw=lw))
            ax.add_patch(Polygon([[xa, ya], [xa + dx, ya + dy], [xa, ya + dy]], fc=fc, ec=ec, lw=lw))


def draw_hcp_spheres_2d(ax, x0, y0, w, h, r=0.024, lw=0.8, hole=None):
    dx = 2.0 * r
    dy = math.sqrt(3.0) * r
    ny = int((h - 2 * r) // dy) + 1
    for row in range(ny):
        yc = y0 + r + row * dy
        if yc + r > y0 + h + 1e-6:
            break
        xc = x0 + r + (r if row % 2 == 1 else 0.0)
        while xc + r <= x0 + w + 1e-6:
            if hole is None or math.hypot(xc - hole[0], yc - hole[1]) >= hole[2] + r * 0.85:
                draw_3d_sphere(ax, xc, yc, r, fc=WHT, ec=BLK, lw=lw)
            xc += dx


# ==============================================================================
# 1. Fig 1.1 Method Positioning & 3D Partitioning Concept
# ==============================================================================
def make_fig1_1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # (a) 2D positioning chart (monochrome scientific axes)
    ax1.set_xlim(0, 10.5); ax1.set_ylim(0, 10.5); ax1.axis("off")
    arr_line(ax1, (0.8, 1.1), (9.9, 1.1), lw=1.2)
    arr_line(ax1, (0.8, 1.1), (0.8, 9.7), lw=1.2)
    ax1.text(5.4, 0.45, "三维工程空间尺度与求解效率 $\\rightarrow$", ha="center", fontsize=9.8)
    ax1.text(0.28, 5.4, "三维多模式裂纹与碎块剥离表征能力 $\\rightarrow$", ha="center", va="center", rotation=90, fontsize=9.5)

    box_rect(ax1, 5.3, 1.85, 4.3, 2.35,
             "连续介质有限元法 (FEM)\n• 远场弹性与长波传播高效\n• 复杂裂纹受网格拓扑限制",
             fc=WHT, ec=BLK, lw=1.0, fs=7.6)
    box_rect(ax1, 1.15, 6.15, 3.85, 2.45,
             "全域颗粒离散元法 (DEM)\n• 自然表征空间多模式断裂\n• 工程尺度颗粒与接触开销大",
             fc=WHT, ec=BLK, lw=1.0, fs=7.6)
    box_rect(ax1, 5.35, 6.05, 4.45, 2.65,
             "静态预分区 FEM–DEM 局部共生\n(本文方法 · MultiFracS)\n• 远场无颗粒 C3D4 + 近场 HCP 核\n• 兼顾三维断裂保真与工程效率",
             fc=G_SUB, ec=BLK, lw=1.35, fs=7.65, bold=True)
    arr_line(ax1, (7.5, 4.25), (7.5, 6.00), lw=1.05, dashed=True)
    arr_line(ax1, (5.02, 7.4), (5.32, 7.4), lw=1.05, dashed=True)
    ax1.text(5.25, -0.35, "(a) 连续法、离散法与局部共生耦合方法定位", ha="center", fontsize=10.0)

    # (b) 3D Isometric Prismatic Specimen (FEM - DEM - FEM)
    ax2.set_xlim(-0.05, 1.15); ax2.set_ylim(-0.12, 1.02); ax2.set_aspect("equal"); ax2.axis("off")
    draw_3d_fem_block(ax2, 0.0, 0.22, 0.26, 0.34, 0.22, nx=2, ny=3, nz=2)
    # 3D spheres in middle zone
    for kz in [0.16, 0.08, 0.0]:
        for iy in range(4):
            for ix in range(4):
                sx = 0.31 + ix * 0.072 + (0.025 if iy % 2 else 0.0)
                sy = 0.26 + iy * 0.076
                px, py = iso_proj(sx, sy, kz)
                draw_3d_sphere(ax2, px, py, 0.033, fc=WHT, ec=BLK, lw=0.8, z=3 + (0.2 - kz))
    draw_3d_fem_block(ax2, 0.64, 0.22, 0.26, 0.34, 0.22, nx=2, ny=3, nz=2, z=6)

    # Dashed 3D interface planes
    for x_if in [0.275, 0.625]:
        p1 = iso_proj(x_if, 0.17, 0.0)
        p2 = iso_proj(x_if, 0.62, 0.0)
        p3 = iso_proj(x_if, 0.62, 0.22)
        ax2.plot([p1[0], p2[0], p3[0]], [p1[1], p2[1], p3[1]], ls=(0, (3.5, 2.5)), color=BLK, lw=1.3, zorder=8)

    ax2.text(0.16, 0.75, "远场连续体 $\\Omega_{\\mathrm{FEM}}$\n(C3D4 四面体网格)", ha="center", fontsize=8.7)
    ax2.text(0.52, 0.80, "局部离散核 $\\Omega_{\\mathrm{DEM}}$\n(三维粘结球颗粒)", ha="center", fontsize=8.7, fontweight="bold")
    ax2.text(0.86, 0.75, "远场连续体 $\\Omega_{\\mathrm{FEM}}$\n(无颗粒高效承载)", ha="center", fontsize=8.7)
    ax2.text(0.52, 0.04, "跨界面四面体三角面–球粘结 $\\Gamma_{\\mathrm{I}}$ (bond_fem)", ha="center", fontsize=8.8)
    ax2.text(0.54, -0.09, "(b) 同一连续部件内三维静态预分区局部共生构型", ha="center", fontsize=10.0)

    fig.subplots_adjust(wspace=0.08)
    save(fig, "fig1_1_method_positioning")


# ==============================================================================
# 2. Fig 1.2 Tech Roadmap (delegates to monochrome Visio + PNG/SVG generator)
# ==============================================================================
def make_fig1_2():
    import generate_fig1_2_roadmap_visio
    generate_fig1_2_roadmap_visio.main()


# ==============================================================================
# 3. Fig 2.1 Four Discretization Methods Scope Comparison
# ==============================================================================
def make_fig2_1():
    fig, axes = plt.subplots(1, 4, figsize=(11.0, 2.95))
    caps = [
        ("(a) 连续有限元法 (FEM)", "全域 C3D4 连续体网格\n远场高效 / 无裂纹分离"),
        ("(b) 粘结颗粒离散元 (BPM)", "全域刚性球与平行粘结\n裂纹自由 / 大尺度耗时高"),
        ("(c) 有限–离散元法 (FDEM)", "全域网格边界嵌内聚力面\n裂纹沿四面体边界面扩展"),
        ("(d) 局部共生耦合 (本文)", "远场 C3D4 + 局部颗粒核\n跨界面粘结 · 精度效率兼顾"),
    ]
    for i, ax in enumerate(axes):
        ax.set_xlim(0, 1); ax.set_ylim(-0.14, 0.96); ax.set_aspect("equal"); ax.axis("off")
        if i == 0:
            draw_fem_grid_2d(ax, 0.10, 0.28, 0.80, 0.56, nx=5, ny=4, fc="#F4F4F4", lw=0.8)
        elif i == 1:
            draw_hcp_spheres_2d(ax, 0.10, 0.28, 0.80, 0.56, r=0.044, lw=0.85)
        elif i == 2:
            draw_fem_grid_2d(ax, 0.10, 0.28, 0.80, 0.56, nx=4, ny=3, fc="#F4F4F4", lw=1.45)
        else:
            draw_fem_grid_2d(ax, 0.07, 0.28, 0.26, 0.56, nx=2, ny=4, fc="#F4F4F4", lw=0.8)
            draw_fem_grid_2d(ax, 0.67, 0.28, 0.26, 0.56, nx=2, ny=4, fc="#F4F4F4", lw=0.8)
            draw_hcp_spheres_2d(ax, 0.355, 0.28, 0.29, 0.56, r=0.036, lw=0.8)
            ax.plot([0.343, 0.343], [0.25, 0.87], ls=(0, (3, 2)), color=BLK, lw=1.3)
            ax.plot([0.657, 0.657], [0.25, 0.87], ls=(0, (3, 2)), color=BLK, lw=1.3)
        ax.text(0.50, 0.11, caps[i][1], ha="center", va="center", fontsize=8.4, linespacing=1.28)
        ax.text(0.50, -0.08, caps[i][0], ha="center", va="center", fontsize=9.3)
    fig.subplots_adjust(wspace=0.08)
    save(fig, "fig2_1_method_scope")


# ==============================================================================
# 4. Fig 2.2 Central Difference Leapfrog Time Integration
# ==============================================================================
def make_fig2_2():
    fig, ax = plt.subplots(figsize=(9.2, 2.95))
    ax.set_xlim(0.2, 10.2); ax.set_ylim(-0.08, 3.82); ax.axis("off")
    arr_line(ax, (0.6, 1.85), (9.6, 1.85), lw=1.3)
    ax.text(9.8, 1.85, "$t$", va="center", fontsize=11.5)

    for x, lb in zip([1.8, 5.0, 8.2], ["$t^{n-1}$", "$t^{n}$", "$t^{n+1}$"]):
        ax.plot([x, x], [1.70, 2.00], color=BLK, lw=1.5)
        ax.plot([x], [1.85], "o", color=BLK, markersize=5.5, zorder=5)
        ax.text(x, 1.35, lb, ha="center", fontsize=10.5)
        ax.text(x, 0.90, "$\\mathbf{u},\\,\\mathbf{f},\\,\\mathbf{a}$", ha="center", fontsize=9.5)

    for x, lb in zip([3.4, 6.6], ["$t^{n-1/2}$", "$t^{n+1/2}$"]):
        ax.plot([x, x], [1.73, 1.97], color=BLK, lw=1.1)
        ax.plot([x], [1.85], "s", mfc=WHT, mec=BLK, mew=1.2, markersize=5.5, zorder=5)
        ax.text(x, 2.25, lb, ha="center", fontsize=10.2)
        ax.text(x, 2.60, "$\\mathbf{v},\\,\\boldsymbol{\\omega}$", ha="center", fontsize=9.5)

    # Leapfrog step arcs
    arr_line(ax, (3.45, 2.86), (6.55, 2.86), lw=1.05, dashed=True, rad=-0.24)
    ax.text(5.0, 3.55, "$\\mathbf{v}^{n+1/2} = \\mathbf{v}^{n-1/2} + \\mathbf{a}^n \\Delta t$", ha="center", fontsize=9.8)
    arr_line(ax, (5.05, 0.72), (8.15, 0.72), lw=1.05, rad=0.24)
    ax.text(6.6, 0.04, "$\\mathbf{u}^{n+1} = \\mathbf{u}^{n} + \\mathbf{v}^{n+1/2} \\Delta t$", ha="center", fontsize=9.8)
    save(fig, "fig2_2_central_diff")


# ==============================================================================
# 5. Fig 2.3 Overlapping Domain vs Non-Overlapping Interface Coupling
# ==============================================================================
def make_fig2_3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.15))

    # (a) Overlapping Domain (Bridging / Arlequin)
    ax1.set_xlim(0, 1); ax1.set_ylim(-0.14, 1.02); ax1.set_aspect("equal"); ax1.axis("off")
    draw_fem_grid_2d(ax1, 0.08, 0.44, 0.56, 0.42, nx=4, ny=3, fc="#F3F3F3", lw=0.8)
    draw_hcp_spheres_2d(ax1, 0.38, 0.44, 0.54, 0.42, r=0.033, lw=0.8)
    ax1.add_patch(Rectangle((0.38, 0.42), 0.26, 0.46, fill=False, ec=BLK, lw=1.3, ls=(0, (4, 2.5))))
    # Weight curve alpha(x)
    ax1.plot([0.08, 0.92], [0.12, 0.12], color=BLK, lw=0.9)
    ax1.plot([0.08, 0.38, 0.64, 0.92], [0.33, 0.33, 0.12, 0.12], color=BLK, lw=1.2, label="$1-\\alpha(x)$")
    ax1.plot([0.08, 0.38, 0.64, 0.92], [0.12, 0.12, 0.33, 0.33], color=BLK, lw=1.2, ls="--", label="$\\alpha(x)$")
    ax1.text(0.22, 0.35, "$1-\\alpha(\\mathbf{x})$", ha="center", fontsize=8.8)
    ax1.text(0.79, 0.35, "$\\alpha(\\mathbf{x})$", ha="center", fontsize=8.8)
    ax1.text(0.51, 0.92, "重叠过渡带 $\\Omega_{\\mathrm{OV}}$ (拉格朗日乘子约束)", ha="center", fontsize=8.8)
    ax1.text(0.50, -0.07, "(a) 重叠域能量混合耦合（桥接域 / Arlequin 法）", ha="center", fontsize=9.6)

    # (b) Non-Overlapping Interface Bond Coupling
    ax2.set_xlim(0, 1); ax2.set_ylim(-0.14, 1.02); ax2.set_aspect("equal"); ax2.axis("off")
    draw_fem_grid_2d(ax2, 0.08, 0.30, 0.39, 0.54, nx=3, ny=4, fc="#F3F3F3", lw=0.85)
    draw_hcp_spheres_2d(ax2, 0.52, 0.30, 0.40, 0.54, r=0.036, lw=0.85)
    ax2.plot([0.495, 0.495], [0.24, 0.89], ls=(0, (4, 2.5)), color=BLK, lw=1.4)
    for ky in range(4):
        yy = 0.37 + ky * 0.128
        ax2.plot([0.47, 0.52], [yy, yy], color=BLK, lw=1.5)
    ax2.text(0.27, 0.90, "连续体子域 $\\Omega_{\\mathrm{FEM}}$", ha="center", fontsize=8.9)
    ax2.text(0.72, 0.90, "离散体子域 $\\Omega_{\\mathrm{DEM}}$", ha="center", fontsize=8.9)
    ax2.text(0.50, 0.12, "无重叠共同边界 $\\Gamma_{\\mathrm{I}}$：面–球粘结与接触双向解耦传力", ha="center", fontsize=8.7)
    ax2.text(0.50, -0.07, "(b) 非重叠界面粘结耦合（本文采用路线）", ha="center", fontsize=9.6)

    fig.subplots_adjust(wspace=0.08)
    save(fig, "fig2_3_coupling_compare")


# ==============================================================================
# 6. Fig 2.4 Wave Impedance & Dual-Source Interface Reflection
# ==============================================================================
def make_fig2_4():
    fig, ax = plt.subplots(figsize=(9.6, 3.7))
    ax.set_xlim(0, 10.2); ax.set_ylim(0.1, 4.1); ax.set_aspect("equal"); ax.axis("off")

    draw_fem_grid_2d(ax, 0.6, 1.35, 4.3, 1.35, nx=6, ny=3, fc="#F3F3F3", lw=0.8)
    draw_hcp_spheres_2d(ax, 5.10, 1.35, 4.4, 1.35, r=0.135, lw=0.85)
    ax.plot([5.00, 5.00], [1.05, 3.05], ls=(0, (4, 2.5)), color=BLK, lw=1.6)
    ax.text(5.00, 3.16, "耦合界面 $\\Gamma_{\\mathrm{I}}$", ha="center", fontsize=9.3)

    ax.text(2.75, 2.92, "连续体介质 1：波阻抗 $Z_1 = \\rho_1 c_1$", ha="center", fontsize=9.5)
    ax.text(7.30, 2.92, "离散体介质 2：有效波阻抗 $Z_2 = \\rho_{\\mathrm{eff}} c_2$", ha="center", fontsize=9.5)

    arr_line(ax, (1.1, 3.60), (4.45, 3.60), lw=1.35)
    ax.text(2.78, 3.78, "入射脉冲 $v_I,\\,\\sigma_I$", ha="center", fontsize=9.6)

    arr_line(ax, (5.55, 3.60), (8.90, 3.60), lw=1.35)
    ax.text(7.22, 3.78, "透射波 $v_T = T_v v_I = \\frac{2Z_1}{Z_1+Z_2}v_I$", ha="center", fontsize=9.6)

    arr_line(ax, (4.45, 0.85), (1.10, 0.85), lw=1.25, dashed=True)
    ax.text(5.10, 0.35,
            "界面总反射波 $v_R = R_v v_I$ 双源构成： ① 体相物理波阻抗失配 $(Z_1 \\neq Z_2)$  +  ② 界面有限柔度与晶格高频频散寄生反射",
            ha="center", fontsize=8.9)
    save(fig, "fig2_4_wave_impedance")


# ==============================================================================
# 7. Fig 3.1 Three 3D Static Pre-Partitioned Symbiotic Topologies
# ==============================================================================
def make_fig3_1():
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.55))

    # (a) 3D Tri-zone series prism
    ax = axes[0]; ax.set_xlim(-0.02, 1.08); ax.set_ylim(-0.12, 0.96); ax.set_aspect("equal"); ax.axis("off")
    draw_3d_fem_block(ax, 0.04, 0.28, 0.23, 0.32, 0.20, nx=2, ny=3, nz=2)
    for kz in [0.14, 0.07, 0.0]:
        for iy in range(4):
            for ix in range(4):
                px, py = iso_proj(0.31 + ix * 0.068 + (0.02 if iy % 2 else 0), 0.32 + iy * 0.072, kz)
                draw_3d_sphere(ax, px, py, 0.031, fc=WHT, ec=BLK, lw=0.75, z=3 + (0.2 - kz))
    draw_3d_fem_block(ax, 0.62, 0.28, 0.23, 0.32, 0.20, nx=2, ny=3, nz=2, z=6)
    for x_if in [0.28, 0.605]:
        p1, p2, p3 = iso_proj(x_if, 0.24, 0), iso_proj(x_if, 0.64, 0), iso_proj(x_if, 0.64, 0.20)
        ax.plot([p1[0], p2[0], p3[0]], [p1[1], p2[1], p3[1]], ls=(0, (3, 2)), color=BLK, lw=1.25, zorder=8)
    ax.text(0.50, 0.08, "平行双耦合界面 $\\Gamma_{\\mathrm{I1}},\\,\\Gamma_{\\mathrm{I2}}$", ha="center", fontsize=8.7)
    ax.text(0.50, -0.07, "(a) 三分区串联三维拓扑\n(单轴 / 悬臂梁 / 应力波 / 三点弯)", ha="center", fontsize=9.1)

    # (b) 3D Five-face box-embedded half-space
    ax = axes[1]; ax.set_xlim(-0.02, 1.08); ax.set_ylim(-0.12, 0.96); ax.set_aspect("equal"); ax.axis("off")
    draw_3d_fem_block(ax, 0.05, 0.20, 0.78, 0.22, 0.22, nx=5, ny=2, nz=2, z=1)
    draw_3d_fem_block(ax, 0.05, 0.42, 0.20, 0.30, 0.22, nx=2, ny=2, nz=2, z=2)
    draw_3d_fem_block(ax, 0.63, 0.42, 0.20, 0.30, 0.22, nx=2, ny=2, nz=2, z=6)
    for kz in [0.14, 0.07, 0.0]:
        for iy in range(4):
            for ix in range(5):
                px, py = iso_proj(0.285 + ix * 0.068, 0.455 + iy * 0.066, kz)
                draw_3d_sphere(ax, px, py, 0.029, fc=WHT, ec=BLK, lw=0.75, z=3 + (0.2 - kz))
    # 5-face dashed boundary & top platen
    b1, b2, b3, b4 = iso_proj(0.26, 0.74, 0), iso_proj(0.26, 0.43, 0), iso_proj(0.62, 0.43, 0), iso_proj(0.62, 0.74, 0)
    ax.plot([b1[0], b2[0], b3[0], b4[0]], [b1[1], b2[1], b3[1], b4[1]], ls=(0, (3, 2)), color=BLK, lw=1.35, zorder=8)
    box_rect(ax, 0.33, 0.81, 0.34, 0.068, "基础压板 / 滚刀", fc=G_HDR, ec=BLK, lw=1.0, fs=7.6, z=9)
    ax.text(0.50, 0.08, "底面 + 四侧面共 5 道三维封闭界面", ha="center", fontsize=8.7)
    ax.text(0.50, -0.07, "(b) 五面盒状嵌入式三维拓扑\n(浅基础半空间沉降 / TBM 滚刀破岩)", ha="center", fontsize=9.1)

    # (c) 3D Four-face circumferential wrapping around circular hole
    ax = axes[2]; ax.set_xlim(0.0, 1.0); ax.set_ylim(-0.12, 0.96); ax.set_aspect("equal"); ax.axis("off")
    draw_fem_grid_2d(ax, 0.08, 0.18, 0.84, 0.16, nx=6, ny=1, fc="#F3F3F3", lw=0.75)
    draw_fem_grid_2d(ax, 0.08, 0.70, 0.84, 0.16, nx=6, ny=1, fc="#F3F3F3", lw=0.75)
    draw_fem_grid_2d(ax, 0.08, 0.34, 0.20, 0.36, nx=2, ny=2, fc="#F3F3F3", lw=0.75)
    draw_fem_grid_2d(ax, 0.72, 0.34, 0.20, 0.36, nx=2, ny=2, fc="#F3F3F3", lw=0.75)
    draw_hcp_spheres_2d(ax, 0.30, 0.36, 0.40, 0.32, r=0.026, lw=0.75, hole=(0.50, 0.52, 0.082))
    ax.add_patch(Circle((0.50, 0.52), 0.082, fc=WHT, ec=BLK, lw=1.35, zorder=7))
    ax.add_patch(Rectangle((0.29, 0.35), 0.42, 0.34, fill=False, ec=BLK, lw=1.35, ls=(0, (3.5, 2.5)), zorder=8))
    ax.text(0.50, 0.08, "四壁竖直界面包裹孔周高梯度核", ha="center", fontsize=8.7)
    ax.text(0.50, -0.07, "(c) 环向四面封闭包裹三维拓扑\n(Kirsch 圆孔双向不等压应力集中)", ha="center", fontsize=9.1)

    fig.subplots_adjust(wspace=0.08)
    save(fig, "fig3_1_symbiotic_topology")


# ==============================================================================
# 8. Fig 3.2 3D HCP ABAB Stacking & Interfacial Micro-Gap Anti-Miswelding
# ==============================================================================
def make_fig3_2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.35))

    # (a) 3D HCP ABAB stacking layers
    ax1.set_xlim(0, 1.05); ax1.set_ylim(-0.12, 1.0); ax1.set_aspect("equal"); ax1.axis("off")
    r = 0.072
    dy = math.sqrt(8.0 / 3.0) * r * 1.42
    for row, (lbl, fill) in enumerate([("A 层", WHT), ("B 层", "#EAEAEA"), ("A 层", WHT)]):
        yc = 0.24 + row * dy
        shift = r if row == 1 else 0.0
        for kz, dzy in [(0.045, 0.032), (0.0, 0.0)]:
            for k in range(4):
                xc = 0.22 + shift + k * 2 * r + kz
                if xc < 0.84:
                    draw_3d_sphere(ax1, xc, yc + dzy, r, fc=fill, ec=BLK, lw=0.95, z=3 + (0.05 - kz))
        ax1.text(0.07, yc, lbl, va="center", fontsize=9.0)
    arr_line(ax1, (0.91, 0.20), (0.91, 0.78), lw=1.25)
    ax1.text(0.97, 0.50, "$[0001]$\n晶轴", ha="center", va="center", fontsize=9.0)
    ax1.text(0.50, 0.05, "初始球心距 $d_0 = 2r_p$（零重叠），层间距 $\\Delta h_{\\mathrm{HCP}} = \\sqrt{8/3}\\,r_p$", ha="center", fontsize=8.6)
    ax1.text(0.50, -0.08, "(a) 零间隙 HCP 三维层状堆垛与晶轴取向冻结", ha="center", fontsize=9.4)

    # (b) Micro-gap & Anti-miswelding
    ax2.set_xlim(0, 1.08); ax2.set_ylim(-0.12, 1.0); ax2.set_aspect("equal"); ax2.axis("off")
    draw_fem_grid_2d(ax2, 0.04, 0.18, 0.24, 0.62, nx=2, ny=3, fc="#F3F3F3", lw=0.85)
    ax2.plot([0.28, 0.28], [0.16, 0.82], color=BLK, lw=1.8)
    for k in range(3):
        yc = 0.29 + k * 0.20
        draw_3d_sphere(ax2, 0.40, yc, 0.076, fc=WHT, ec=BLK, lw=1.05, show_center=True)
        ax2.plot([0.28, 0.324], [yc, yc], color=BLK, lw=2.0)
    ax2.annotate("耦合微间隙 $0 < \\delta_{\\mathrm{gap}} \\leq \\delta_{\\mathrm{search}}$\n($5\\text{–}25\\,\\mu\\mathrm{m}$，自动生成 bond_fem)",
                 xy=(0.30, 0.70), xytext=(0.50, 0.82),
                 arrowprops=dict(arrowstyle="->", color=BLK, lw=0.95, connectionstyle="arc3,rad=0.18"), fontsize=8.3)
    box_rect(ax2, 0.52, 0.18, 0.52, 0.12, "刚性压头 / 非耦合自由边界面", fc=G_HDR, ec=BLK, lw=1.0, fs=8.0)
    ax2.annotate("安全防误焊隔离 $\\delta_{\\mathrm{iso}} > \\delta_{\\mathrm{search}}$\n(杜绝压头与颗粒误生成面粘结)",
                 xy=(0.60, 0.31), xytext=(0.52, 0.50),
                 arrowprops=dict(arrowstyle="->", color=BLK, lw=0.95), fontsize=8.3)
    ax2.text(0.54, -0.08, "(b) 界面微间隙精确预留与非耦合边界防误焊控制", ha="center", fontsize=9.4)

    fig.subplots_adjust(wspace=0.08)
    save(fig, "fig3_2_hcp_gap")


# ==============================================================================
# 9. Fig 3.3 (NEW 3D): C3D4 Tetrahedron Exposed Facet Local Triad & 7 Voronoi Regions
# ==============================================================================
def make_fig3_3_tet_sphere_proj():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.25))

    # (a) True 3D Tetrahedron 1-2-3-4 + Exposed Facet 1-2-3 + 3D Sphere Projection
    ax1.set_xlim(0.0, 10.0); ax1.set_ylim(-0.7, 7.6); ax1.set_aspect("equal"); ax1.axis("off")
    P1 = (2.1, 1.3)
    P2 = (5.0, 1.9)
    P3 = (3.4, 5.9)
    P4 = (0.7, 4.3)  # Interior 4th node of C3D4 tetrahedron

    # Hidden/rear edges from P4
    ax1.plot([P4[0], P1[0]], [P4[1], P1[1]], color=BLK, lw=1.05)
    ax1.plot([P4[0], P3[0]], [P4[1], P3[1]], color=BLK, lw=1.05)
    ax1.plot([P4[0], P2[0]], [P4[1], P2[1]], color=DKG, lw=0.95, ls=(0, (3.5, 2.5)))

    # Shaded exposed boundary triangular facet 1-2-3
    ax1.add_patch(Polygon([P1, P2, P3], closed=True, fc=G_FACET, ec=BLK, lw=1.5, zorder=3))
    for pt, lbl, off in [(P1, "$1\\,(\\mathbf{x}_1)$", (-0.1, -0.48)),
                         (P2, "$2\\,(\\mathbf{x}_2)$", (0.35, -0.40)),
                         (P3, "$3\\,(\\mathbf{x}_3)$", (0.05, 0.34)),
                         (P4, "$4\\,(\\mathbf{x}_4)$ (内部节点)", (0.25, 0.34))]:
        ax1.plot([pt[0]], [pt[1]], "o", color=BLK, markersize=4.8, zorder=6)
        ax1.text(pt[0] + off[0], pt[1] + off[1], lbl, ha="center", fontsize=8.8)
    ax1.text(0.75, 2.35, "C3D4\n四面体", ha="center", fontsize=8.6)

    # Closest projection point C(x_c) on facet 1-2-3 & local 3D triad (n, t1, t2)
    C = (3.55, 3.15)
    ax1.plot([C[0]], [C[1]], "o", color=BLK, markersize=4.5, zorder=7)
    ax1.text(3.15, 2.75, "$C(\\mathbf{x}_c)$", fontsize=9.2)

    # Local orthonormal triad (n, t1, t2)
    arr_line(ax1, C, (C[0] + 1.45, C[1] + 0.32), lw=1.25, z=7)   # n
    arr_line(ax1, C, (C[0] + 0.68, C[1] - 0.88), lw=1.15, z=7)   # t1
    arr_line(ax1, C, (C[0] - 0.18, C[1] + 1.22), lw=1.15, z=7)   # t2
    ax1.text(C[0] + 1.32, C[1] + 0.56, "$\\mathbf{n}$", fontsize=10.2)
    ax1.text(C[0] + 0.85, C[1] - 0.96, "$\\mathbf{t}_1$", fontsize=10.0)
    ax1.text(C[0] - 0.45, C[1] + 1.15, "$\\mathbf{t}_2$", fontsize=10.0)

    # 3D Sphere p centered along normal line from C
    Xp = (7.55, 4.03)
    rp = 1.42
    draw_3d_sphere(ax1, Xp[0], Xp[1], rp, fc=WHT, ec=BLK, lw=1.35, show_center=True, z=5)
    ax1.text(Xp[0], Xp[1] - rp - 0.46, "三维球颗粒 $p\\;(\\mathbf{x}_p,\\,r_p)$", ha="center", fontsize=8.8, zorder=7)

    # Dashed projection axis from C to Xp & micro-gap annotation
    ax1.plot([C[0], Xp[0]], [C[1], Xp[1]], ls=(0, (3, 2.5)), color=BLK, lw=1.0, zorder=6)
    # Surface point on sphere facing C
    ux, uy = (C[0] - Xp[0]), (C[1] - Xp[1])
    L = math.hypot(ux, uy)
    Sp = (Xp[0] + rp * ux / L, Xp[1] + rp * uy / L)
    ax1.plot([Sp[0]], [Sp[1]], "o", mfc=WHT, mec=BLK, markersize=4.0, zorder=7)
    ax1.annotate("净表面微间隙\n$\\delta_{\\mathrm{gap}} = \\|\\mathbf{x}_p - \\mathbf{x}_c\\| - r_p$",
                 xy=((C[0] + Sp[0]) / 2, (C[1] + Sp[1]) / 2), xytext=(5.55, 6.25),
                 arrowprops=dict(arrowstyle="->", color=BLK, lw=0.95), ha="center", fontsize=8.7)
    ax1.text(5.0, -0.45, "(a) C3D4 外露三角面三维局部正交标架 $(\\mathbf{n},\\,\\mathbf{t}_1,\\,\\mathbf{t}_2)$ 与球心投影",
             ha="center", fontsize=9.6)

    # (b) 7 Voronoi Closest-Point Feature Regions of Spatial Triangle 1-2-3
    ax2.set_xlim(0.0, 10.0); ax2.set_ylim(-0.7, 7.6); ax2.set_aspect("equal"); ax2.axis("off")
    V1 = np.array([2.5, 2.0])
    V2 = np.array([7.5, 2.0])
    V3 = np.array([5.0, 5.8])
    ax2.add_patch(Polygon([V1, V2, V3], closed=True, fc=G_FACET, ec=BLK, lw=1.55, zorder=3))

    # Outward edge normals to draw the 7 Voronoi partition rays
    edges = [(V1, V2, "$\\mathcal{R}_{E12}$\n(棱边投影区)"),
             (V2, V3, "$\\mathcal{R}_{E23}$\n(棱边投影区)"),
             (V3, V1, "$\\mathcal{R}_{E31}$\n(棱边投影区)")]
    for A, B, elbl in edges:
        e = B - A
        e_len = np.linalg.norm(e)
        n_out = np.array([e[1], -e[0]]) / e_len  # outward normal in 2D plane (CCW V1-V2-V3)
        for P in (A, B):
            Q = P + 1.45 * n_out
            ax2.plot([P[0], Q[0]], [P[1], Q[1]], ls=(0, (3.5, 2.5)), color=BLK, lw=0.95)
        mid = 0.5 * (A + B) + 0.85 * n_out
        ax2.text(mid[0], mid[1], elbl, ha="center", va="center", fontsize=8.3)

    ax2.text(5.0, 3.35, "$\\mathcal{R}_F$\n面内正投影区\n($N_1,N_2,N_3 > 0$)", ha="center", va="center", fontsize=8.7, fontweight="bold")
    ax2.text(1.35, 1.15, "$\\mathcal{R}_{V1}$\n(顶点区)", ha="center", fontsize=8.3)
    ax2.text(8.65, 1.15, "$\\mathcal{R}_{V2}$\n(顶点区)", ha="center", fontsize=8.3)
    ax2.text(5.00, 6.95, "$\\mathcal{R}_{V3}$ (顶点投影区)", ha="center", fontsize=8.3)

    for V, lb, off in [(V1, "$1$", (-0.26, -0.18)), (V2, "$2$", (0.26, -0.18)), (V3, "$3$", (0.0, 0.28))]:
        ax2.plot([V[0]], [V[1]], "o", color=BLK, markersize=4.8, zorder=5)
        ax2.text(V[0] + off[0], V[1] + off[1], lb, ha="center", va="center", fontsize=9.5, fontweight="bold")

    ax2.text(5.0, -0.45, "(b) 有界空间三角面 $\\triangle 123$ 的七分区 Voronoi 最近点投影判别域",
             ha="center", fontsize=9.6)

    fig.subplots_adjust(wspace=0.06)
    save(fig, "fig3_3_tet_sphere_proj")


# ==============================================================================
# 10. Fig 3.4 (UPGRADED 3D): 3D Facet-Sphere Kinematics, Forces & Barycentric Nodal Reactions
# ==============================================================================
def make_fig3_4_bond_fem_3d():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.45))

    # --- Panel (a): 3D Sphere (6-DOF) <-> 3D Triangular Facet Force & Torque ---
    ax1.set_xlim(0.0, 10.2); ax1.set_ylim(-0.75, 7.8); ax1.set_aspect("equal"); ax1.axis("off")
    ax1.add_patch(Rectangle((0.15, 0.15), 9.9, 7.35, fill=False, ec=DKG, lw=0.9, ls=(0, (3, 2.5))))

    T1, T2, T3, T4 = (1.9, 1.2), (4.6, 1.8), (3.1, 6.0), (0.65, 4.1)
    ax1.plot([T4[0], T1[0]], [T4[1], T1[1]], color=BLK, lw=0.95)
    ax1.plot([T4[0], T3[0]], [T4[1], T3[1]], color=BLK, lw=0.95)
    ax1.plot([T4[0], T2[0]], [T4[1], T2[1]], color=DKG, lw=0.85, ls=(0, (3, 2.5)))
    ax1.add_patch(Polygon([T1, T2, T3], closed=True, fc=G_FACET, ec=BLK, lw=1.45, zorder=3))
    for pt, lb, off in [(T1, "$1$", (-0.25, -0.25)), (T2, "$2$", (0.28, -0.22)),
                        (T3, "$3$", (0.05, 0.30)), (T4, "$4$", (-0.25, 0.15))]:
        ax1.plot([pt[0]], [pt[1]], "o", color=BLK, markersize=4.4, zorder=6)
        ax1.text(pt[0] + off[0], pt[1] + off[1], lb, ha="center", fontsize=9.2)

    C = (3.30, 3.25)
    ax1.plot([C[0]], [C[1]], "o", color=BLK, markersize=4.5, zorder=7)
    ax1.text(2.68, 3.05, "$C(\\mathbf{x}_c)$", fontsize=9.0)

    # 3D Sphere p
    Xp = (7.55, 4.05)
    rp = 1.42
    draw_3d_sphere(ax1, Xp[0], Xp[1], rp, fc=WHT, ec=BLK, lw=1.35, show_center=True, z=5)
    ax1.text(Xp[0], Xp[1] - rp - 0.42, "颗粒 $p\\;(m_p,\\,I_p)$", ha="center", fontsize=8.8, zorder=7)

    # Radius vector r_pc from Xp to C, velocity v_p and angular velocity omega_p
    arr_line(ax1, Xp, (Xp[0] + 1.15, Xp[1] + 0.72), lw=1.15, z=7)
    ax1.text(Xp[0] + 1.32, Xp[1] + 0.82, "$\\mathbf{v}_p$", fontsize=9.8)
    arr_line(ax1, (Xp[0] - 0.55, Xp[1] + 1.72), (Xp[0] + 0.45, Xp[1] + 1.72), lw=1.05, rad=-0.45, z=7)
    ax1.text(Xp[0] - 0.05, Xp[1] + 2.30, "$\\boldsymbol{\\omega}_p,\\;\\mathbf{M}_p^{\\mathrm{I}} = \\mathbf{r}_{pc}\\times\\mathbf{F}^{\\mathrm{I}}$",
             ha="center", fontsize=8.7)

    # Bond / Contact link & 3D orthogonal force components (F_n, F_t1, F_t2)
    P_mid = (4.85, 3.55)
    ax1.plot([C[0], P_mid[0]], [C[1], P_mid[1]], color=BLK, lw=2.2, zorder=6)
    arr_line(ax1, P_mid, (P_mid[0] + 1.18, P_mid[1] + 0.22), lw=1.3, z=7)   # F_n^I
    arr_line(ax1, P_mid, (P_mid[0] + 0.45, P_mid[1] - 1.18), lw=1.2, z=7)   # F_t1^I
    arr_line(ax1, P_mid, (P_mid[0] - 0.22, P_mid[1] + 1.28), lw=1.2, z=7)   # F_t2^I
    ax1.text(P_mid[0] + 0.75, P_mid[1] + 0.48, "$\\mathbf{F}_n^{\\mathrm{I}}$", fontsize=10.0,
             bbox=dict(boxstyle="square,pad=0.05", fc=WHT, ec="none"), zorder=8)
    ax1.text(P_mid[0] + 0.68, P_mid[1] - 1.25, "$\\mathbf{F}_{t1}^{\\mathrm{I}}$", fontsize=9.8)
    ax1.text(P_mid[0] - 0.62, P_mid[1] + 1.22, "$\\mathbf{F}_{t2}^{\\mathrm{I}}$", fontsize=9.8)
    ax1.text(4.80, 0.52, "界面粘结键 bond_fem + 受压罚接触防穿透", ha="center", fontsize=8.6)

    ax1.text(5.1, -0.50, "(a) 六自由度球颗粒与三维三角面片法向/双切向传力及偏心力矩",
             ha="center", fontsize=9.5)

    # --- Panel (b): Sub-Triangle Barycentric Area Coordinates <=> C3D4 Equivalent Nodal Reactions ---
    # Directly inspired by CUG Liu Jianchao (2024) Fig 3.16 & Fig 3.17!
    ax2.set_xlim(0.0, 10.6); ax2.set_ylim(-0.75, 7.8); ax2.set_aspect("equal"); ax2.axis("off")
    ax2.add_patch(Rectangle((0.15, 0.15), 10.3, 7.35, fill=False, ec=DKG, lw=0.9, ls=(0, (3, 2.5))))

    # Left sub-diagram inside (b): Triangle 1-2-3 subdivided into A1, A2, A3 around C with -F^I
    A1p, A2p, A3p = (0.75, 1.55), (4.25, 2.05), (2.35, 5.85)
    Cp = (2.45, 3.15)
    ax2.add_patch(Polygon([A1p, A2p, A3p], closed=True, fc=G_FACET, ec=BLK, lw=1.4, zorder=3))
    for V in (A1p, A2p, A3p):
        ax2.plot([Cp[0], V[0]], [Cp[1], V[1]], ls=(0, (3, 2)), color=BLK, lw=0.9, zorder=4)
    ax2.plot([Cp[0]], [Cp[1]], "o", color=BLK, markersize=4.5, zorder=6)
    arr_line(ax2, Cp, (Cp[0] - 1.25, Cp[1] - 0.32), lw=1.4, z=7)
    ax2.text(Cp[0] - 1.45, Cp[1] - 0.10, "$-\\mathbf{F}^{\\mathrm{I}}$", fontsize=10.2)

    ax2.text(2.95, 3.85, "$A_1$", fontsize=9.3)
    ax2.text(1.72, 3.55, "$A_2$", fontsize=9.3)
    ax2.text(2.45, 2.18, "$A_3$", fontsize=9.3)
    ax2.text(0.55, 1.25, "$1$", fontsize=9.2); ax2.text(4.45, 1.85, "$2$", fontsize=9.2); ax2.text(2.35, 6.12, "$3$", fontsize=9.2)
    ax2.text(2.50, 0.65, "面积坐标 $N_a = A_a / A_f$", ha="center", fontsize=8.7)

    # Center hollow equivalence arrow <=>
    draw_double_hollow_arrow(ax2, 5.15, 3.70, w=0.88, h=0.46, lw=1.1)

    # Right sub-diagram inside (b): Full 3D Tetrahedron 1-2-3-4 with nodal reactions -N_a F^I
    B1, B2, B3, B4 = (6.95, 2.05), (9.80, 2.55), (8.25, 6.15), (6.10, 4.60)
    ax2.plot([B4[0], B1[0]], [B4[1], B1[1]], color=BLK, lw=0.95)
    ax2.plot([B4[0], B3[0]], [B4[1], B3[1]], color=BLK, lw=0.95)
    ax2.plot([B4[0], B2[0]], [B4[1], B2[1]], color=DKG, lw=0.85, ls=(0, (3, 2.5)))
    ax2.add_patch(Polygon([B1, B2, B3], closed=True, fc=G_FACET, ec=BLK, lw=1.4, zorder=3))
    for pt, lb, vlen, vlbl, loff in [
        (B1, "$1$", (-0.90, -0.22), "$\\mathbf{f}_1^{\\mathrm{I}} = -N_1\\mathbf{F}^{\\mathrm{I}}$", (-0.15, -0.58)),
        (B2, "$2$", (-0.80, -0.20), "$\\mathbf{f}_2^{\\mathrm{I}} = -N_2\\mathbf{F}^{\\mathrm{I}}$", (-0.35, -0.58)),
        (B3, "$3$", (-0.88, -0.22), "$\\mathbf{f}_3^{\\mathrm{I}} = -N_3\\mathbf{F}^{\\mathrm{I}}$", (-0.10, 0.42)),
    ]:
        ax2.plot([pt[0]], [pt[1]], "o", color=BLK, markersize=4.4, zorder=6)
        arr_line(ax2, pt, (pt[0] + vlen[0], pt[1] + vlen[1]), lw=1.25, z=7)
        ax2.text(pt[0] + loff[0], pt[1] + loff[1], vlbl, ha="center", fontsize=8.5)
    ax2.plot([B4[0]], [B4[1]], "o", mfc=WHT, mec=BLK, markersize=4.2, zorder=6)
    ax2.text(B4[0] + 0.05, B4[1] + 0.35, "$4\\;(\\mathbf{f}_4^{\\mathrm{I}}=\\mathbf{0})$", ha="center", fontsize=8.2)
    ax2.text(8.10, 0.52, "$\\sum_{a=1}^3 \\mathbf{f}_a^{\\mathrm{I}} = -\\mathbf{F}^{\\mathrm{I}}$（主矢与主矩双守恒）", ha="center", fontsize=8.4)

    ax2.text(5.3, -0.50, "(b) 三角面面积坐标分解与 C3D4 四面体等效节点反力分配",
             ha="center", fontsize=9.5)

    fig.subplots_adjust(wspace=0.05)
    save(fig, "fig3_4_bond_fem_3d")


# ==============================================================================
# 11. Fig 3.5 (NEW): 3D Facet-Sphere Contact & Bond Force Algorithm Flowchart
# ==============================================================================
def make_fig3_5_contact_bond_flow():
    fig, ax = plt.subplots(figsize=(9.6, 4.3))
    ax.set_xlim(0, 10.0); ax.set_ylim(0, 4.6); ax.axis("off")

    # Row 1: Geometry & Projection
    box_rect(ax, 0.3, 3.55, 2.6, 0.78,
             "提取耦合界面 $\\Gamma_{\\mathrm{I}}$ 外露三角面\n计算 $(\\mathbf{n},\\,\\mathbf{t}_1,\\,\\mathbf{t}_2)$ 与面积 $A_f$",
             fc=G_HDR, fs=8.4, bold=True)
    box_rect(ax, 3.4, 3.55, 2.8, 0.78,
             "空间网格 / AABB 包围盒初筛\n球心 $\\mathbf{x}_p$ 至 $\\triangle 123$ 最近点投影 $\\mathbf{x}_c$\n(面内 $\\mathcal{R}_F$ / 棱边 $\\mathcal{R}_E$ / 顶点 $\\mathcal{R}_V$)",
             fc=WHT, fs=8.1)
    box_diamond(ax, 8.15, 3.94, 3.1, 0.84,
                "初始化成键或已激活对？\n$0<\\delta_{\\mathrm{gap}}\\leq\\delta_{\\mathrm{search}}$ 或 $\\delta_n>0$",
                fc=G_SUB, fs=8.0, bold=True)
    arr_line(ax, (2.9, 3.94), (3.4, 3.94))
    arr_line(ax, (6.2, 3.94), (6.6, 3.94))

    # Row 2: Kinematics & Dual-mechanism force evaluation
    box_rect(ax, 6.55, 2.05, 3.2, 0.88,
             "求解接触点三维相对运动学\n$\\mathbf{v}_{p,c} = \\mathbf{v}_p + \\boldsymbol{\\omega}_p\\times\\mathbf{r}_{pc}$\n$\\mathbf{v}_{f,c} = \\sum_{a=1}^3 N_a \\mathbf{v}_a,\\; N_a = A_a/A_f$",
             fc=WHT, fs=8.1)
    ortho_arrow(ax, [(8.15, 3.52), (8.15, 2.93)])
    ax.text(8.42, 3.22, "是", fontsize=8.4)

    box_rect(ax, 3.35, 2.05, 2.75, 0.88,
             "法向与双切向界面力更新\n• 未脱粘：bond_fem $(F_n^{\\mathrm{I}},F_{t1}^{\\mathrm{I}},F_{t2}^{\\mathrm{I}})$\n• 间隙闭合/脱粘：罚接触 + 库仑摩擦",
             fc=WHT, fs=8.0)
    arr_line(ax, (6.55, 2.49), (6.10, 2.49))

    box_rect(ax, 0.3, 2.05, 2.6, 0.88,
             "三维主矢–主矩守恒双向回写\n• 颗粒：$\\mathbf{F}_p^{\\mathrm{I}} = \\mathbf{F}^{\\mathrm{I}},\\;\\mathbf{M}_p^{\\mathrm{I}} = \\mathbf{r}_{pc}\\times\\mathbf{F}^{\\mathrm{I}}$\n• 四面体节点：$\\mathbf{f}_a^{\\mathrm{I}} = -N_a\\mathbf{F}^{\\mathrm{I}}$",
             fc=G_SUB, fs=8.0, bold=True)
    arr_line(ax, (3.35, 2.49), (2.90, 2.49))

    # Row 3: Output & Four-dimensional Health Check
    box_rect(ax, 0.30, 0.42, 9.45, 0.92,
             "汇入统一显式时间步 $\\Delta t$ 运动方程更新节点平动与颗粒六自由度位姿，并接受四维界面健康度联合检验：\n"
             "① 界面零非物理早脱   ·   ② 准静态两端反力闭合 $\\delta_{\\mathrm{eq}}$   ·   ③ 动态冲量–动量与三维机械能守恒   ·   ④ 跨界面场量连续",
             fc=WHT, lw=1.1, fs=8.0)
    ortho_arrow(ax, [(1.6, 2.05), (1.6, 1.62), (5.0, 1.62), (5.0, 1.34)])
    save(fig, "fig3_5_contact_bond_flow")


# ==============================================================================
# 12. Fig 3.6 (was 3.4): Pure Monochrome 3-Level HCP Calibration Flowchart
# ==============================================================================
def make_fig3_6_calibration_flow():
    fig, ax = plt.subplots(figsize=(10.2, 4.1))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    box_rect(ax, 0.03, 0.72, 0.28, 0.21,
             "第一级：质量密度守恒标定\n统计内部周期单胞有效填充率 $\\phi_{\\mathrm{eff}}$\n$\\rho_p = \\rho_{\\mathrm{FEM}} / \\phi_{\\mathrm{eff}}$",
             fc=G_HDR, lw=1.1, fs=8.6, bold=True)
    box_rect(ax, 0.36, 0.72, 0.28, 0.21,
             "第二级：刚度与波阻抗单轮标定\n锁定 $k_t/k_n = 0.40$ 与晶轴取向\n区分受压双弹簧与受拉单弹簧机理",
             fc=G_HDR, lw=1.1, fs=8.6, bold=True)
    box_rect(ax, 0.69, 0.72, 0.28, 0.21,
             "第三级：细观粘结强度分级配置\n第 4 章无损基准：设高强阈值锁死\n第 5 章断裂算例：按宏观强度标定",
             fc=G_HDR, lw=1.1, fs=8.6, bold=True)
    arr_line(ax, (0.31, 0.825), (0.36, 0.825))
    arr_line(ax, (0.64, 0.825), (0.69, 0.825))

    box_rect(ax, 0.08, 0.37, 0.38, 0.23,
             "静力变形协调分支 (§4.1 / §4.4 / §4.5)\n• 单轮试算测得离散体模量 $E_{\\mathrm{DEM}}^{(0)}$\n• 线性缩放 $k_n^{\\mathrm{match}} = k_n^{(0)} E_{\\mathrm{FEM}} / E_{\\mathrm{DEM}}^{(0)}$\n• 同主导应力状态跨三维算例零调参迁移",
             fc=WHT, lw=1.0, fs=8.3, ha="left")
    box_rect(ax, 0.54, 0.37, 0.38, 0.23,
             "动态应力波透射分支 (§4.3 / §5.3)\n• 纯 DEM 基准杆实测本征长波波速 $c_{2,\\mathrm{raw}}$\n• 双重对齐 $c_2 = c_1$ 与广义阻抗 $Z_2 = \\rho_{\\mathrm{eff}}c_2 = Z_1$\n• 定量剥离体相阻抗失配与界面高频寄生反射",
             fc=WHT, lw=1.0, fs=8.3, ha="left")
    ortho_arrow(ax, [(0.50, 0.72), (0.50, 0.66), (0.27, 0.66), (0.27, 0.60)])
    ortho_arrow(ax, [(0.50, 0.66), (0.73, 0.66), (0.73, 0.60)])

    box_rect(ax, 0.12, 0.06, 0.76, 0.19,
             "四维界面健康度联合验收门禁\n"
             "① 界面零早脱与两翼零假损伤    ·    ② 准静态两端反力闭合率 $\\delta_{\\mathrm{eq}}$\n"
             "③ 动态截面冲量–动量与三维总机械能守恒    ·    ④ 跨界面三维位移与应力剖面连续",
             fc=G_SUB, lw=1.15, fs=8.5, bold=True)
    ortho_arrow(ax, [(0.27, 0.37), (0.27, 0.31), (0.50, 0.31), (0.50, 0.25)])
    ortho_arrow(ax, [(0.73, 0.37), (0.73, 0.31), (0.50, 0.31)], arrow=False)
    save(fig, "fig3_6_calibration_flow")


# ==============================================================================
# 13. Fig 3.7 (was 3.5): Pure Monochrome Unified Explicit Time Loop Flowchart
# ==============================================================================
def make_fig3_7_explicit_loop():
    fig, ax = plt.subplots(figsize=(10.4, 3.55))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    box_rect(ax, 0.02, 0.52, 0.18, 0.36,
             "初始化阶段 (t = 0)\n• 静态预分区建模\n• 微间隙自动检索\n  生成 bond_fem\n• 确定统一 $\\Delta t$",
             fc=G_HDR, lw=1.1, fs=8.2, bold=True)
    steps = [
        ("1. 连续体内力", "更新 C3D4 应变\n应力与节点内力\n$\\mathbf{f}^{\\mathrm{int},n}$"),
        ("2. 离散体接触/键", "空间网格接触检索\n更新罚接触力与\n平行粘结断键状态"),
        ("3. 跨界面三维传力", "求解球–三角面力\n按面积坐标 $N_a$ 同步\n回写颗粒与三节点"),
        ("4. 显式时间推进", "施加边界与阻尼\n中心差分更新全场\n位姿 ($t^n\\rightarrow t^{n+1}$)"),
    ]
    for i, (st, bd) in enumerate(steps):
        x = 0.23 + i * 0.19
        box_rect(ax, x, 0.52, 0.165, 0.36, f"{st}\n──────\n{bd}", fc=WHT, lw=1.0, fs=8.1)
        if i == 0:
            arr_line(ax, (0.20, 0.70), (x, 0.70))
        else:
            arr_line(ax, (x - 0.025, 0.70), (x, 0.70))

    box_rect(ax, 0.26, 0.10, 0.65, 0.25,
             "5. 高频历史监测 (位移 / 速度 / 支反力 / 系统能量 CSV) 与三维 VTK 场变量按步频输出\n"
             "若 $n < N_{\\mathrm{step}}$ 则令 $n \\leftarrow n + 1$ 循环推进   |   支持多核 CPU 共享内存与 GPU 并行加速",
             fc=G_SUB, lw=1.05, fs=8.4)
    ortho_arrow(ax, [(0.88, 0.52), (0.88, 0.35)])
    ortho_arrow(ax, [(0.26, 0.225), (0.215, 0.225), (0.215, 0.70), (0.23, 0.70)])
    ax.text(0.155, 0.38, "$n < N_{\\mathrm{step}}$\n下一时间步", ha="center", fontsize=8.3)
    save(fig, "fig3_7_explicit_loop")


if __name__ == "__main__":
    make_fig1_1()
    make_fig1_2()
    make_fig2_1()
    make_fig2_2()
    make_fig2_3()
    make_fig2_4()
    make_fig3_1()
    make_fig3_2()
    make_fig3_3_tet_sphere_proj()
    make_fig3_4_bond_fem_3d()
    make_fig3_5_contact_bond_flow()
    make_fig3_6_calibration_flow()
    make_fig3_7_explicit_loop()
    print("ALL 13 PURE-MONOCHROME SCIENTIFIC SCHEMATICS GENERATED SUCCESSFULLY.")
