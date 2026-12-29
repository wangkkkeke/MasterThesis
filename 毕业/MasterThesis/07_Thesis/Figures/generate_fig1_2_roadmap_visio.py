# -*- coding: utf-8 -*-
"""
Unified generator for Thesis Figure 1.2 (本文研究技术路线图):
Outputs from ONE single geometric & topological model:
  1. fig1_2_tech_roadmap.vsdx  -- Native, 100% editable Microsoft Visio (.vsdx) file
                                  (every box, dashed stage frame, diamond decision gate,
                                   and orthogonal arrow polyline is an editable Visio Shape)
  2. fig1_2_tech_roadmap.png   -- 300-DPI publication-grade raster image for Word main manuscript
  3. fig1_2_tech_roadmap.svg   -- Editable vector SVG backup

Design lineage:
  Synthesizes the CUG (Wuhan) research group's mature academic Visio style
  (Zheng Yuchen 2025 4-stage vertical swimlanes + shaded slate headers,
   Zhao Xujian 2025 / Hu Yongkang 2025 parallel vertical benchmark breakdown cards,
   and Wang Ke Proposal Fig. 4 closed-loop diamond validation gate & feedback loop).
"""
import copy
import os
import shutil
import zipfile
from lxml import etree

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyArrowPatch

import vsdx

OUT_DIR = r"D:\WK\毕业\MasterThesis\07_Thesis\Figures\schematics"
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["SimSun", "STSong"]
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["axes.unicode_minus"] = False

# Pure Monochrome Scientific Visio Palette (zero color tint, classic CUG thesis style)
INK = "#000000"         # Pure black border & text ink
SUB_INK = "#111111"     # Secondary label ink
DASH_INK = "#333333"    # Dashed phase container border
HDR_FILL = "#DFDFDF"    # Classic Visio light gray header
SUB_FILL = "#EFEFEF"    # Synthesis / sub-header bar fill
CARD_FILL = "#FFFFFF"   # Crisp white content card
STAGE_BG = "#FFFFFF"    # Pure white inside dashed phase container
GATE_FILL = "#F2F2F2"   # Diamond decision gate fill

CANVAS_W = 8.28  # inches (A4 width 8.27 in)
CANVAS_H = 10.66 # inches (A4 portrait full-page figure proportion)


def build_roadmap_spec():
    """Return (boxes, diamonds, polylines, labels) in inches (origin bottom-left)."""
    boxes = []
    diamonds = []
    polylines = []  # list of dict(pts=[(x,y),...], arrow=True/False, dashed=False, lw=1.0)
    labels = []     # free floating text annotations dict(x, y, text, fs, bold, ha, va, rot, bg)

    def add_box(x, y, w, h, text="", fc=CARD_FILL, ec=INK, lw=1.0, dashed=False,
                fs=8.2, bold=False, align="center"):
        boxes.append(dict(
            x=x, y=y, w=w, h=h, text=text, fc=fc, ec=ec, lw=lw,
            dashed=dashed, fs=fs, bold=bold, align=align
        ))

    def add_line(pts, arrow=True, dashed=False, lw=1.0, color=INK):
        polylines.append(dict(pts=pts, arrow=arrow, dashed=dashed, lw=lw, color=color))

    def add_label(x, y, text, fs=7.8, bold=False, ha="center", va="center", bg=None):
        labels.append(dict(x=x, y=y, text=text, fs=fs, bold=bold, ha=ha, va=va, bg=bg))

    # ================= 0. TOP THESIS ROOT TITLE =================
    add_box(1.50, 10.12, 5.40, 0.40,
            "显式动力学有限元–离散元共生耦合方法及验证研究",
            fc=HDR_FILL, ec=INK, lw=1.35, fs=10.2, bold=True)

    # ================= 1. STAGE I: 问题凝练与理论奠基 =================
    add_box(0.68, 8.70, 7.04, 1.18, "", fc=STAGE_BG, ec=DASH_INK, lw=0.95, dashed=True)
    add_box(0.14, 8.70, 0.44, 1.18, "问\n题\n与\n理\n论", fc=HDR_FILL, ec=INK, lw=1.1, fs=9.2, bold=True)

    add_box(0.86, 9.34, 2.98, 0.42,
            "文献调研与工程瓶颈剖析\n(全域离散接触冗余 · 跨界面刚度与波阻抗失配)",
            fc=CARD_FILL, ec=INK, lw=1.0, fs=8.1)
    add_box(4.56, 9.34, 2.98, 0.42,
            "连续–非连续与显式波传播理论\n(更新拉格朗日 C3D4 · BPM 粘结 · 纵向杆波阻抗)",
            fc=CARD_FILL, ec=INK, lw=1.0, fs=8.1)
    add_box(1.18, 8.80, 6.04, 0.34,
            "依托 MultiFracS 平台确立“同一连续部件内静态预分区局部共生”总体技术路线",
            fc=SUB_FILL, ec=INK, lw=1.05, fs=8.7, bold=True)

    # Root -> Stage I synthesis + left/right inward T-arrows (classic Zheng Yuchen style)
    add_line([(4.20, 10.12), (4.20, 9.14)], arrow=True, lw=1.15)
    add_line([(3.84, 9.55), (4.20, 9.55)], arrow=True, lw=1.0)
    add_line([(4.56, 9.55), (4.20, 9.55)], arrow=True, lw=1.0)

    # ================= 2. STAGE II: 方法与分级标定构建 =================
    add_box(0.68, 6.26, 7.04, 2.20, "", fc=STAGE_BG, ec=DASH_INK, lw=0.95, dashed=True)
    add_box(0.14, 6.26, 0.44, 2.20, "方\n法\n与\n标\n定\n构\n建", fc=HDR_FILL, ec=INK, lw=1.1, fs=9.2, bold=True)

    # 3 Parallel Method Columns: xc = 1.88, 4.20, 6.52
    cols_s2 = [
        (0.82, 2.12, "静态预分区局部共生架构",
         "• 三分区串联 / 五面盒嵌入 / 环向包裹\n"
         "• 远场无颗粒 C3D4 + 近场零重叠 HCP\n"
         "• 晶轴取向冻结与平壁防切条边界控制\n"
         "• 破裂区安全裕度与压头高剪弯区避让"),
        (3.14, 2.12, "面–球粘结传力与显式求解",
         "• 界面微间隙预留与防误焊几何控制\n"
         "• 面–球粘结 (bond_fem) 双向守恒传力\n"
         "• 统一全局保守时间步 Δt 同步推进\n"
         "• 准静态局部阻尼与动态零阻尼分治"),
        (5.46, 2.12, "零间隙 HCP 三级宏–细观标定",
         "• 内部周期有效填充率等效密度修正\n"
         "• 受压双弹簧 / 受拉单弹簧双线性机理\n"
         "• 单轮模量线性缩放与广义波阻抗匹配\n"
         "• 细观拉剪粘结强度分级定向标定"),
    ]
    add_line([(4.20, 8.80), (4.20, 8.56)], arrow=False, lw=1.15)
    add_line([(1.88, 8.56), (6.52, 8.56)], arrow=False, lw=1.05)
    for x, w, hdr, body in cols_s2:
        xc = x + w / 2.0
        add_line([(xc, 8.56), (xc, 8.34)], arrow=True, lw=1.05)
        add_box(x, 8.00, w, 0.34, hdr, fc=HDR_FILL, ec=INK, lw=1.05, fs=8.6, bold=True)
        add_line([(xc, 8.00), (xc, 7.82)], arrow=True, lw=1.0)
        add_box(x, 6.84, w, 0.98, body, fc=CARD_FILL, ec=INK, lw=0.95, fs=7.75, align="left")
        add_line([(xc, 6.84), (xc, 6.72)], arrow=False, lw=1.0)

    add_line([(1.88, 6.72), (6.52, 6.72)], arrow=False, lw=1.05)
    add_line([(4.20, 6.72), (4.20, 6.64)], arrow=True, lw=1.1)
    add_box(1.10, 6.34, 6.20, 0.30,
            "建立“纯 FEM 连续参照 — 局部共生耦合 — 全域纯 DEM 参照”三模式同构对标框架",
            fc=SUB_FILL, ec=INK, lw=1.05, fs=8.5, bold=True)

    # ================= 3. STAGE III: 五维无损连续与动力学验证 =================
    add_box(0.68, 3.58, 7.04, 2.44, "", fc=STAGE_BG, ec=DASH_INK, lw=0.95, dashed=True)
    add_box(0.14, 3.58, 0.44, 2.44, "无\n损\n连\n续\n与\n动\n力\n验\n证", fc=HDR_FILL, ec=INK, lw=1.1, fs=9.2, bold=True)

    c4_specs = [
        ("三维单轴拉压", "拉压双线性模量\n单轮拉伸标定\n串联界面柔度律\n横向泊松协调"),
        ("悬臂梁大变形", "三档几何非线性\nBisshopp-Drucker\n椭圆积分解对标\n大转角轴向缩短"),
        ("一维弹性应力波", "五算例波场分离\n体相阻抗失配与\n界面反射解耦\n三维机械能守恒"),
        ("五面盒基础沉降", "受压标定零调参\nBoussinesq-Fox\n有限层理论对标\n三维沉降泡连续"),
        ("Kirsch 圆孔板", "双向不等压梯度\n圆孔解析解与\n纯 FEM 收敛对标\n四面包裹保真"),
    ]
    w4 = 1.26
    step4 = 1.37
    x4_0 = 0.83  # centers: 1.46, 2.83, 4.20, 5.57, 6.94
    xcs4 = [x4_0 + i * step4 + w4 / 2.0 for i in range(5)]

    add_line([(4.20, 6.34), (4.20, 6.10)], arrow=False, lw=1.15)
    add_line([(xcs4[0], 6.10), (xcs4[-1], 6.10)], arrow=False, lw=1.05)

    for i, (hdr, body) in enumerate(c4_specs):
        x = x4_0 + i * step4
        xc = xcs4[i]
        add_line([(xc, 6.10), (xc, 5.90)], arrow=True, lw=1.0)
        add_box(x, 5.58, w4, 0.32, hdr, fc=HDR_FILL, ec=INK, lw=1.0, fs=8.2, bold=True)
        add_line([(xc, 5.58), (xc, 5.42)], arrow=True, lw=0.95)
        add_box(x, 4.54, w4, 0.88, body, fc=CARD_FILL, ec=INK, lw=0.95, fs=7.55)
        add_line([(xc, 4.54), (xc, 4.42)], arrow=False, lw=0.95)

    add_line([(xcs4[0], 4.42), (xcs4[-1], 4.42)], arrow=False, lw=1.05)
    add_line([(4.20, 4.42), (4.20, 4.31)], arrow=True, lw=1.1)

    # Diamond Validation Gate
    dw, dh = 4.90, 0.65
    dx, dy = 4.20 - dw / 2.0, 3.66  # yc = 3.985, top = 4.31, bottom = 3.66, right = 6.65
    diamonds.append(dict(
        x=dx, y=dy, w=dw, h=dh,
        text="四维界面健康度与解析 / 参照基准闭合？\n(零早脱 · 反力闭合 · 能量守恒 · 场量连续)",
        fc=GATE_FILL, ec=INK, lw=1.2, fs=8.0, bold=True
    ))

    # Right-side Closed-Loop Feedback Corridor (x = 7.95, clean outside dashed containers)
    add_line([(6.65, 3.985), (7.95, 3.985), (7.95, 7.33), (7.58, 7.33)], arrow=True, lw=1.05)
    add_label(7.16, 4.12, "否：参数修正", fs=7.5, bold=True)
    add_label(8.10, 5.66, "回\n溯\n微\n间\n隙\n与\n刚\n度\n阻\n抗\n标\n定", fs=7.4, bold=False)

    # Pass arrow downward to Stage IV
    add_line([(4.20, 3.66), (4.20, 3.38)], arrow=False, lw=1.15)
    add_label(5.32, 3.48, "是：弹性与波阻抗标定冻结迁移", fs=7.6, bold=True)

    # ================= 4. STAGE IV: 多模式断裂、并行效能与工程应用 =================
    add_box(0.68, 0.72, 7.04, 2.56, "", fc=STAGE_BG, ec=DASH_INK, lw=0.95, dashed=True)
    add_box(0.14, 0.72, 0.44, 2.56, "断\n裂\n效\n能\n与\n工\n程\n应\n用", fc=HDR_FILL, ec=INK, lw=1.1, fs=9.2, bold=True)

    # 3 Pillar Centers: Branch A = 2.06 (x=0.80, w=2.52), Branch B = 4.48 (x=3.48, w=2.00), Branch C = 6.62 (x=5.64, w=1.96)
    xcA, xcB, xcC = 2.06, 4.48, 6.62
    add_line([(xcA, 3.38), (xcC, 3.38)], arrow=False, lw=1.05)
    for xc in (xcA, xcB, xcC):
        add_line([(xc, 3.38), (xc, 3.16)], arrow=True, lw=1.05)

    # --- Branch A: Quasi-static 3D Mixed-Mode Fracture (3 cards) ---
    add_box(0.80, 2.84, 2.52, 0.32, "准静态三维多模式脆性断裂验证", fc=HDR_FILL, ec=INK, lw=1.05, fs=8.3, bold=True)
    cards_A = [
        (0.80, "巴西圆盘\n劈裂对标\n────\n界面外移\n避高剪区\n劈裂强度\n主裂纹带"),
        (1.67, "Cornejo\n斜缺口梁\n────\n斜向界面\nI+III 空间\n螺旋扭转\n几何增韧"),
        (2.54, "SENDB 砂岩\n复合断裂\n────\n四倾角梁\n翼裂纹弯折\nMTS 偏转\n断裂耗散"),
    ]
    xcsA = [c[0] + 0.39 for c in cards_A]
    add_line([(xcA, 2.84), (xcA, 2.72)], arrow=False, lw=1.0)
    add_line([(xcsA[0], 2.72), (xcsA[-1], 2.72)], arrow=False, lw=0.95)
    for x, txt in cards_A:
        xc = x + 0.39
        add_line([(xc, 2.72), (xc, 2.58)], arrow=True, lw=0.95)
        add_box(x, 1.26, 0.78, 1.32, txt, fc=CARD_FILL, ec=INK, lw=0.9, fs=7.35)
        add_line([(xc, 1.26), (xc, 1.15)], arrow=False, lw=0.95)
    add_line([(xcsA[0], 1.15), (xcsA[-1], 1.15)], arrow=False, lw=0.95)
    add_line([(xcA, 1.15), (xcA, 1.07)], arrow=True, lw=1.0)
    add_box(0.80, 0.79, 2.52, 0.28, "拉 / 剪 / 扭三维裂纹演化与承载力保真", fc=SUB_FILL, ec=INK, lw=0.95, fs=7.8, bold=True)

    # --- Branch B: Dynamic Crack & Parallel Efficiency (2 cards) ---
    add_box(3.48, 2.84, 2.00, 0.32, "动态断裂与并行效能基准", fc=HDR_FILL, ec=INK, lw=1.05, fs=8.3, bold=True)
    cards_B = [
        (3.48, "Mode-I 动态\n裂纹板扩展\n─────\n冲击速率扫描\n裂纹速度时程\n离散条带宽度\n收敛边界检验"),
        (4.53, "同机受控\n并行加速评价\n─────\n颗粒与接触对\n规模削减规律\n单步耗时缩放\n端到端加速比"),
    ]
    xcsB = [c[0] + 0.475 for c in cards_B]
    add_line([(xcB, 2.84), (xcB, 2.72)], arrow=False, lw=1.0)
    add_line([(xcsB[0], 2.72), (xcsB[-1], 2.72)], arrow=False, lw=0.95)
    for x, txt in cards_B:
        xc = x + 0.475
        add_line([(xc, 2.72), (xc, 2.58)], arrow=True, lw=0.95)
        add_box(x, 1.26, 0.95, 1.32, txt, fc=CARD_FILL, ec=INK, lw=0.9, fs=7.45)
        add_line([(xc, 1.26), (xc, 1.15)], arrow=False, lw=0.95)
    add_line([(xcsB[0], 1.15), (xcsB[-1], 1.15)], arrow=False, lw=0.95)
    add_line([(xcB, 1.15), (xcB, 1.07)], arrow=True, lw=1.0)
    add_box(3.48, 0.79, 2.00, 0.28, "确立破裂区宽度准则与加速收益律", fc=SUB_FILL, ec=INK, lw=0.95, fs=7.8, bold=True)

    # --- Branch C: Engineering TBM Disc Cutter Rock Breaking ---
    add_box(5.64, 2.84, 1.96, 0.32, "工程尺度滚刀破岩应用", fc=HDR_FILL, ec=INK, lw=1.05, fs=8.3, bold=True)
    add_line([(xcC, 2.84), (xcC, 2.58)], arrow=True, lw=1.0)
    add_box(5.64, 2.12, 1.96, 0.46,
            "TBM 盘形滚刀三维滚动破岩\n五面嵌入共生与全域 DEM 对照",
            fc=CARD_FILL, ec=INK, lw=0.95, fs=7.7)
    add_line([(xcC, 2.12), (xcC, 1.96)], arrow=True, lw=1.0)
    add_box(5.64, 1.26, 1.96, 0.70,
            "三向锯齿脉冲破岩荷载演化\n刀刃压碎核与三维破碎槽形态\n多面大面积界面抗冲击稳定性",
            fc=CARD_FILL, ec=INK, lw=0.95, fs=7.6)
    add_line([(xcC, 1.26), (xcC, 1.07)], arrow=True, lw=1.0)
    add_box(5.64, 0.79, 1.96, 0.28, "大尺度破岩降维建模可靠性验证", fc=SUB_FILL, ec=INK, lw=0.95, fs=7.8, bold=True)

    # ================= 5. BOTTOM GRAND SYNTHESIS =================
    for xc in (xcA, xcB, xcC):
        add_line([(xc, 0.79), (xc, 0.63)], arrow=False, lw=1.0)
    add_line([(xcA, 0.63), (xcC, 0.63)], arrow=False, lw=1.05)
    add_line([(4.20, 0.63), (4.20, 0.52)], arrow=True, lw=1.15)

    add_box(0.82, 0.14, 6.76, 0.38,
            "形成三维显式动力学静态预分区 FEM–DEM 局部共生耦合方法、分级标定规范与工程破岩验证评价体系",
            fc=HDR_FILL, ec=INK, lw=1.35, fs=9.1, bold=True)

    return boxes, diamonds, polylines, labels


# ==============================================================================
# 1. RENDER PUBLICATION-GRADE 300-DPI PNG + VECTOR SVG
# ==============================================================================
def render_png_and_svg(boxes, diamonds, polylines, labels):
    fig, ax = plt.subplots(figsize=(CANVAS_W, CANVAS_H))
    ax.set_xlim(0, CANVAS_W)
    ax.set_ylim(0, CANVAS_H)
    ax.set_aspect("equal")
    ax.axis("off")

    # 1. Boxes
    for b in boxes:
        rect = Rectangle(
            (b["x"], b["y"]), b["w"], b["h"],
            facecolor=b["fc"], edgecolor=b["ec"], linewidth=b["lw"],
            linestyle=(0, (4, 3)) if b["dashed"] else "solid",
            zorder=1 if b["dashed"] else 3
        )
        ax.add_patch(rect)
        if b["text"]:
            if b["align"] == "left":
                tx = b["x"] + 0.07
                ha = "left"
            else:
                tx = b["x"] + b["w"] / 2.0
                ha = "center"
            ty = b["y"] + b["h"] / 2.0
            ax.text(
                tx, ty, b["text"],
                ha=ha, va="center", color=INK,
                fontsize=b["fs"], fontweight="bold" if b["bold"] else "normal",
                linespacing=1.28, zorder=5
            )

    # 2. Diamonds
    for d in diamonds:
        xc, yc = d["x"] + d["w"] / 2.0, d["y"] + d["h"] / 2.0
        pts = [
            (xc, d["y"] + d["h"]),
            (d["x"] + d["w"], yc),
            (xc, d["y"]),
            (d["x"], yc),
        ]
        poly = Polygon(pts, closed=True, facecolor=d["fc"], edgecolor=d["ec"], linewidth=d["lw"], zorder=3)
        ax.add_patch(poly)
        ax.text(
            xc, yc, d["text"],
            ha="center", va="center", color=INK,
            fontsize=d["fs"], fontweight="bold" if d["bold"] else "normal",
            linespacing=1.22, zorder=5
        )

    # 3. Orthogonal Polylines & Arrows
    for pl in polylines:
        pts = pl["pts"]
        ls = (0, (3, 2)) if pl["dashed"] else "solid"
        if len(pts) > 2:
            xs = [p[0] for p in pts[:-1]] + [pts[-2][0]]
            # Draw all segments up to the last segment as clean crisp mitered polyline
            ax.plot([p[0] for p in pts[:-1]], [p[1] for p in pts[:-1]],
                    color=pl["color"], lw=pl["lw"], linestyle=ls,
                    solid_capstyle="projecting", solid_joinstyle="miter", zorder=4)
        if pl["arrow"]:
            p1, p2 = pts[-2], pts[-1]
            # Draw shaft up to arrowhead tip cleanly
            arr = FancyArrowPatch(
                p1, p2, arrowstyle="-|>", mutation_scale=10.5,
                linewidth=pl["lw"], color=pl["color"], linestyle=ls,
                shrinkA=0, shrinkB=0, zorder=4
            )
            ax.add_patch(arr)
        else:
            ax.plot([p[0] for p in pts], [p[1] for p in pts],
                    color=pl["color"], lw=pl["lw"], linestyle=ls,
                    solid_capstyle="projecting", solid_joinstyle="miter", zorder=4)

    # 4. Floating Labels
    for lb in labels:
        bbox = dict(boxstyle="square,pad=0.12", fc=lb["bg"], ec="none") if lb["bg"] else None
        ax.text(
            lb["x"], lb["y"], lb["text"],
            ha=lb["ha"], va=lb["va"], color=SUB_INK,
            fontsize=lb["fs"], fontweight="bold" if lb["bold"] else "normal",
            linespacing=1.18, bbox=bbox, zorder=6
        )

    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    png_path = os.path.join(OUT_DIR, "fig1_2_tech_roadmap.png")
    svg_path = os.path.join(OUT_DIR, "fig1_2_tech_roadmap.svg")
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.04, facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.04, facecolor="white")
    plt.close(fig)
    print(f"Saved PNG: {png_path} ({os.path.getsize(png_path):,} B)")
    print(f"Saved SVG: {svg_path} ({os.path.getsize(svg_path):,} B)")
    return png_path, svg_path


# ==============================================================================
# 2. GENERATE NATIVE 100%-EDITABLE MICROSOFT VISIO (.VSDX)
# ==============================================================================
NS_MAIN = "http://schemas.microsoft.com/office/visio/2012/main"


def _vcell(parent, name, val, unit=None, formula=None):
    el = etree.SubElement(parent, f"{{{NS_MAIN}}}Cell", N=name, V=str(val))
    if unit is not None:
        el.set("U", unit)
    if formula is not None:
        el.set("F", formula)
    return el


def _make_visio_box_or_diamond(shape_id, x, y, w, h, text, fc, ec, lw_pt, dashed,
                               fs_pt, bold, align, is_diamond=False, no_line=False, no_fill=False):
    sh = etree.Element(f"{{{NS_MAIN}}}Shape", ID=str(shape_id), Type="Shape",
                       LineStyle="3", FillStyle="3", TextStyle="3")
    pin_x = x + w / 2.0
    pin_y = y + h / 2.0
    _vcell(sh, "PinX", f"{pin_x:.6f}")
    _vcell(sh, "PinY", f"{pin_y:.6f}")
    _vcell(sh, "Width", f"{w:.6f}")
    _vcell(sh, "Height", f"{h:.6f}")
    _vcell(sh, "LocPinX", f"{w*0.5:.6f}", formula="Width*0.5")
    _vcell(sh, "LocPinY", f"{h*0.5:.6f}", formula="Height*0.5")
    _vcell(sh, "Angle", "0")
    _vcell(sh, "FlipX", "0")
    _vcell(sh, "FlipY", "0")
    _vcell(sh, "ResizeMode", "0")

    # Fill & Line cells
    _vcell(sh, "FillForegnd", fc if not no_fill else "#FFFFFF")
    _vcell(sh, "FillPattern", "0" if no_fill else "1")
    _vcell(sh, "LineColor", ec)
    _vcell(sh, "LineWeight", f"{lw_pt / 72.0:.6f}", unit="PT")
    _vcell(sh, "LinePattern", "0" if no_line else ("2" if dashed else "1"))
    _vcell(sh, "VerticalAlign", "1")  # Middle
    _vcell(sh, "LeftMargin", "0.05" if align == "left" else "0.02", unit="IN")
    _vcell(sh, "RightMargin", "0.02", unit="IN")
    _vcell(sh, "TopMargin", "0.02", unit="IN")
    _vcell(sh, "BottomMargin", "0.02", unit="IN")

    # Character section (SimSun / Times New Roman academic serif)
    char_sec = etree.SubElement(sh, f"{{{NS_MAIN}}}Section", N="Character")
    crow = etree.SubElement(char_sec, f"{{{NS_MAIN}}}Row", IX="0")
    _vcell(crow, "Font", "SimSun")
    _vcell(crow, "Color", INK)
    _vcell(crow, "Style", "1" if bold else "0")
    _vcell(crow, "Size", f"{fs_pt / 72.0:.6f}", unit="PT")

    # Paragraph section (HorzAlign: 0=Left, 1=Center)
    para_sec = etree.SubElement(sh, f"{{{NS_MAIN}}}Section", N="Paragraph")
    prow = etree.SubElement(para_sec, f"{{{NS_MAIN}}}Row", IX="0")
    _vcell(prow, "HorzAlign", "0" if align == "left" else "1")
    _vcell(prow, "SpLine", "-1.22")

    # Geometry section (normalized RelMoveTo / RelLineTo)
    geom = etree.SubElement(sh, f"{{{NS_MAIN}}}Section", N="Geometry", IX="0")
    _vcell(geom, "NoFill", "1" if no_fill else "0")
    _vcell(geom, "NoLine", "1" if no_line else "0")
    _vcell(geom, "NoShow", "0")
    _vcell(geom, "NoSnap", "0")
    _vcell(geom, "NoQuickDrag", "0")

    if is_diamond:
        rel_pts = [(0.5, 0.0), (1.0, 0.5), (0.5, 1.0), (0.0, 0.5), (0.5, 0.0)]
    else:
        rel_pts = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]

    for idx, (rx, ry) in enumerate(rel_pts, start=1):
        rtype = "RelMoveTo" if idx == 1 else "RelLineTo"
        r = etree.SubElement(geom, f"{{{NS_MAIN}}}Row", T=rtype, IX=str(idx))
        _vcell(r, "X", str(rx))
        _vcell(r, "Y", str(ry))

    if text:
        txt_el = etree.SubElement(sh, f"{{{NS_MAIN}}}Text")
        txt_el.text = text
    return sh


def _make_visio_segment(shape_id, p1, p2, lw_pt=1.0, color=INK, dashed=False, arrow=False):
    """Create a native 1D Visio line/connector shape between p1=(x1,y1) and p2=(x2,y2)."""
    import math
    x1, y1 = p1
    x2, y2 = p2
    dx, dy = x2 - x1, y2 - y1
    length = math.hypot(dx, dy)
    angle = math.atan2(dy, dx)

    sh = etree.Element(f"{{{NS_MAIN}}}Shape", ID=str(shape_id), Type="Shape",
                       LineStyle="3", FillStyle="3", TextStyle="3")
    _vcell(sh, "PinX", f"{(x1 + x2) / 2.0:.6f}", formula="(BeginX+EndX)/2")
    _vcell(sh, "PinY", f"{(y1 + y2) / 2.0:.6f}", formula="(BeginY+EndY)/2")
    _vcell(sh, "Width", f"{max(length, 1e-5):.6f}", formula="SQRT((EndX-BeginX)^2+(EndY-BeginY)^2)")
    _vcell(sh, "Height", "0")
    _vcell(sh, "LocPinX", f"{max(length, 1e-5) * 0.5:.6f}", formula="Width*0.5")
    _vcell(sh, "LocPinY", "0", formula="Height*0.5")
    _vcell(sh, "Angle", f"{angle:.6f}", formula="ATAN2(EndY-BeginY,EndX-BeginX)")
    _vcell(sh, "BeginX", f"{x1:.6f}")
    _vcell(sh, "BeginY", f"{y1:.6f}")
    _vcell(sh, "EndX", f"{x2:.6f}")
    _vcell(sh, "EndY", f"{y2:.6f}")
    _vcell(sh, "ObjType", "2")  # 1D routable line

    _vcell(sh, "LineColor", color)
    _vcell(sh, "LineWeight", f"{lw_pt / 72.0:.6f}", unit="PT")
    _vcell(sh, "LinePattern", "2" if dashed else "1")
    _vcell(sh, "BeginArrow", "0")
    _vcell(sh, "EndArrow", "13" if arrow else "0")  # 13 = Standard filled Visio arrow
    _vcell(sh, "EndArrowSize", "1")  # Medium-crisp academic arrow size

    geom = etree.SubElement(sh, f"{{{NS_MAIN}}}Section", N="Geometry", IX="0")
    _vcell(geom, "NoFill", "1")
    _vcell(geom, "NoLine", "0")
    _vcell(geom, "NoShow", "0")
    _vcell(geom, "NoSnap", "0")
    _vcell(geom, "NoQuickDrag", "0")
    r1 = etree.SubElement(geom, f"{{{NS_MAIN}}}Row", T="MoveTo", IX="1")
    _vcell(r1, "X", "0", formula="Width*0")
    _vcell(r1, "Y", "0")
    r2 = etree.SubElement(geom, f"{{{NS_MAIN}}}Row", T="LineTo", IX="2")
    _vcell(r2, "X", f"{max(length, 1e-5):.6f}", formula="Width*1")
    _vcell(r2, "Y", "0")
    return sh


def build_native_vsdx(boxes, diamonds, polylines, labels):
    """Build genuine editable .vsdx based on official media.vsdx OPC package."""
    base_vsdx = os.path.join(os.path.dirname(vsdx.__file__), "media", "media.vsdx")
    out_vsdx = os.path.join(OUT_DIR, "fig1_2_tech_roadmap.vsdx")

    # Read all ZIP entries from genuine media.vsdx, replacing visio/pages/page1.xml & updating pages.xml + FaceNames
    with zipfile.ZipFile(base_vsdx, "r") as zin:
        entries = {name: zin.read(name) for name in zin.namelist()}

    # 1. Register Chinese & Western fonts in visio/document.xml FaceNames
    doc_root = etree.fromstring(entries["visio/document.xml"])
    fn_el = doc_root.find(f"{{{NS_MAIN}}}FaceNames")
    if fn_el is not None:
        for fname in ["Microsoft YaHei", "SimSun", "SimHei", "Times New Roman"]:
            etree.SubElement(
                fn_el, f"{{{NS_MAIN}}}FaceName",
                NameU=fname, Name=fname,
                UnicodeRanges="-536870145 1791491579 18 0",
                CharSets="536936959 539492352",
                Panose="2 11 5 3 2 2 4 2 2 4", Flags="325"
            )
    entries["visio/document.xml"] = etree.tostring(doc_root, xml_declaration=True, encoding="utf-8")

    # 2. Set page title & A4 dimensions in visio/pages/pages.xml (8.27 x 11.69 in A4 Portrait)
    pages_root = etree.fromstring(entries["visio/pages/pages.xml"])
    page_el = pages_root.find(f"{{{NS_MAIN}}}Page")
    if page_el is not None:
        page_el.set("Name", "图1.2_研究技术路线图")
        page_el.set("NameU", "TechRoadmap_Fig1_2")
    entries["visio/pages/pages.xml"] = etree.tostring(pages_root, xml_declaration=True, encoding="utf-8")

    # 3. Populate visio/pages/page1.xml with native editable Visio shapes (shifted +0.50 in vertically to center on A4 11.69 in page)
    y_offset = 0.50
    page_contents = etree.Element(
        f"{{{NS_MAIN}}}PageContents",
        nsmap={None: NS_MAIN, "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
    )
    shapes_el = etree.SubElement(page_contents, f"{{{NS_MAIN}}}Shapes")

    sid = 1
    # Dashed containers first (back z-order), then solid boxes
    for pass_dashed in (True, False):
        for b in boxes:
            if b["dashed"] != pass_dashed:
                continue
            shapes_el.append(_make_visio_box_or_diamond(
                sid, b["x"], b["y"] + y_offset, b["w"], b["h"], b["text"],
                b["fc"], b["ec"], b["lw"], b["dashed"], b["fs"], b["bold"], b["align"],
                is_diamond=False
            ))
            sid += 1

    # Diamonds
    for d in diamonds:
        shapes_el.append(_make_visio_box_or_diamond(
            sid, d["x"], d["y"] + y_offset, d["w"], d["h"], d["text"],
            d["fc"], d["ec"], d["lw"], False, d["fs"], d["bold"], "center",
            is_diamond=True
        ))
        sid += 1

    # Polylines decomposed into clean 1D editable Visio line/arrow segments
    for pl in polylines:
        pts = [(px, py + y_offset) for (px, py) in pl["pts"]]
        nseg = len(pts) - 1
        for idx in range(nseg):
            is_last = (idx == nseg - 1)
            shapes_el.append(_make_visio_segment(
                sid, pts[idx], pts[idx + 1],
                lw_pt=pl["lw"], color=pl["color"], dashed=pl["dashed"],
                arrow=(pl["arrow"] and is_last)
            ))
            sid += 1

    # Floating annotation text boxes (borderless)
    for lb in labels:
        lines = lb["text"].splitlines()
        max_len = max(len(line) for line in lines)
        w_est = max(0.32, max_len * 0.13)
        h_est = max(0.22, len(lines) * 0.155)
        shapes_el.append(_make_visio_box_or_diamond(
            sid, lb["x"] - w_est / 2.0, lb["y"] + y_offset - h_est / 2.0,
            w_est, h_est, lb["text"],
            "#FFFFFF", INK, 0.5, False, lb["fs"], lb["bold"], "center",
            no_line=True, no_fill=(lb["bg"] is None)
        ))
        sid += 1

    entries["visio/pages/page1.xml"] = etree.tostring(page_contents, xml_declaration=True, encoding="utf-8")

    with zipfile.ZipFile(out_vsdx, "w", zipfile.ZIP_DEFLATED) as zout:
        for name, data in entries.items():
            zout.writestr(name, data)

    # Validate round-trip opening via vsdx.VisioFile!
    with vsdx.VisioFile(out_vsdx) as vis:
        pg = vis.pages[0]
        all_sh = pg.all_shapes
        print(f"Verified native Visio .vsdx: {out_vsdx} ({os.path.getsize(out_vsdx):,} B) -> page={pg.name!r}, editable_shapes={len(all_sh)}")

    # Also save a convenient copy right next to Final DOCX or Figures root for easy user editing
    user_vsdx_copy = r"D:\WK\毕业\MasterThesis\07_Thesis\Figures\图1.2_本文研究技术路线图_可编辑Visio.vsdx"
    shutil.copy2(out_vsdx, user_vsdx_copy)
    print(f"Copied user-friendly Visio file to: {user_vsdx_copy}")
    return out_vsdx, user_vsdx_copy


def main():
    boxes, diamonds, polylines, labels = build_roadmap_spec()
    render_png_and_svg(boxes, diamonds, polylines, labels)
    build_native_vsdx(boxes, diamonds, polylines, labels)


if __name__ == "__main__":
    main()
