"""Generate 3-slide 16:9 PowerPoint report for MatDEM-integrated solver re-acceptance
results and diagnostic issues (Owner: 王可).

Output: D:/WK/毕业/Algorithm/2026-12-14 with matdem/王可_MatDEM集成版算例重验结果与问题汇报.pptx
"""
from __future__ import annotations

from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

WS = Path(__file__).resolve().parent
OUT_PPTX = WS / "王可_MatDEM集成版算例重验结果与问题汇报.pptx"

FONT_CN = "Microsoft YaHei"

# Color palette
NAVY = RGBColor(0x1B, 0x36, 0x5D)
NAVY_DARK = RGBColor(0x10, 0x24, 0x42)
BLUE_ACCENT = RGBColor(0x00, 0x72, 0xB2)
SLATE_BG = RGBColor(0xF4, 0xF7, 0xFA)
CARD_BG = RGBColor(0xFF, 0xFF, 0xFF)
BORDER_GRAY = RGBColor(0xCB, 0xD5, 0xE1)
ROW_ALT = RGBColor(0xF8, 0xFA, 0xFC)
TEXT_DARK = RGBColor(0x1E, 0x29, 0x3B)
TEXT_MUTED = RGBColor(0x47, 0x55, 0x69)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
CYAN_LIGHT = RGBColor(0xD6, 0xE8, 0xF5)

GREEN_BG = RGBColor(0xE8, 0xF5, 0xE9)
GREEN_FG = RGBColor(0x14, 0x6C, 0x43)
AMBER_BG = RGBColor(0xFF, 0xF4, 0xE5)
AMBER_FG = RGBColor(0xB4, 0x53, 0x09)
RED_BG = RGBColor(0xFD, 0xED, 0xED)
RED_FG = RGBColor(0xB9, 0x1C, 0x1C)
BLUE_BG = RGBColor(0xE8, 0xF2, 0xFC)
BLUE_FG = RGBColor(0x0B, 0x53, 0x94)


def set_run_style(run, size_pt: float, bold: bool = False, color: RGBColor = TEXT_DARK) -> None:
    run.font.name = FONT_CN
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.color.rgb = color


def add_header_and_footer(slide, title: str, page_idx: int, total_pages: int = 3) -> None:
    # Light background
    bg = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(7.5))
    bg.fill.solid()
    bg.fill.fore_color.rgb = SLATE_BG
    bg.line.fill.background()

    # Top Navy Banner
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.74))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()

    # Accent bottom line under header
    accent = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0.74), Inches(13.333), Inches(0.04))
    accent.fill.solid()
    accent.fill.fore_color.rgb = BLUE_ACCENT
    accent.line.fill.background()

    # Title text (single line guaranteed)
    tb = slide.shapes.add_textbox(Inches(0.35), Inches(0.12), Inches(9.20), Inches(0.52))
    tf = tb.text_frame
    tf.word_wrap = False
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = title
    set_run_style(r, 15.8, bold=True, color=WHITE)

    # Right metadata
    mb = slide.shapes.add_textbox(Inches(9.35), Inches(0.10), Inches(3.65), Inches(0.55))
    mtf = mb.text_frame
    mtf.word_wrap = True
    mtf.vertical_anchor = MSO_ANCHOR.MIDDLE
    mp = mtf.paragraphs[0]
    mp.alignment = PP_ALIGN.RIGHT
    mr = mp.add_run()
    mr.text = "汇报人：王可（中国地质大学(武汉)）\n版本：2026-12-14 / 12-15 with MatDEM (V100)"
    set_run_style(mr, 9.5, bold=False, color=CYAN_LIGHT)

    # Footer
    fb = slide.shapes.add_textbox(Inches(0.35), Inches(7.22), Inches(10.0), Inches(0.24))
    ftf = fb.text_frame
    fp = ftf.paragraphs[0]
    fr = fp.add_run()
    fr.text = "MultiFracS + MatDEM 集成版重新验收汇报  |  负责算例：#37 悬臂梁、#40 巴西劈裂共生耦合、#39 滚刀破岩（纯离散元 & 共生耦合）"
    set_run_style(fr, 8.8, color=TEXT_MUTED)

    pb = slide.shapes.add_textbox(Inches(11.8), Inches(7.22), Inches(1.18), Inches(0.24))
    ptf = pb.text_frame
    pp = ptf.paragraphs[0]
    pp.alignment = PP_ALIGN.RIGHT
    pr = pp.add_run()
    pr.text = f"第 {page_idx} / {total_pages} 页"
    set_run_style(pr, 9.2, bold=True, color=NAVY)


def add_card(slide, x: float, y: float, w: float, h: float, strip_color: RGBColor | None = None):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    card.adjustments[0] = 0.02
    card.fill.solid()
    card.fill.fore_color.rgb = CARD_BG
    card.line.color.rgb = BORDER_GRAY
    card.line.width = Pt(0.85)
    if strip_color is not None:
        st = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y + 0.06), Inches(0.08), Inches(h - 0.12))
        st.fill.solid()
        st.fill.fore_color.rgb = strip_color
        st.line.fill.background()
    return card


def add_picture_fit(slide, img_path: Path, box_x: float, box_y: float, box_w: float, box_h: float) -> None:
    with Image.open(img_path) as im:
        iw, ih = im.size
    ratio = iw / ih
    if box_w / box_h > ratio:
        h = box_h
        w = h * ratio
    else:
        w = box_w
        h = w / ratio
    px = box_x + (box_w - w) / 2.0
    py = box_y + (box_h - h) / 2.0
    slide.shapes.add_picture(str(img_path), Inches(px), Inches(py), width=Inches(w), height=Inches(h))


def add_rich_bullets(slide, x: float, y: float, w: float, h: float, items: list[tuple[str, str]], font_pt: float = 10.2, space_after_pt: float = 4.5) -> None:
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.04)
    tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02)
    tf.margin_bottom = Inches(0.02)
    for idx, (lead, body) in enumerate(items):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after_pt)
        p.line_spacing = 1.18
        r1 = p.add_run()
        r1.text = f"▪ {lead}："
        set_run_style(r1, font_pt, bold=True, color=NAVY)
        r2 = p.add_run()
        r2.text = body
        set_run_style(r2, font_pt, bold=False, color=TEXT_DARK)


def build_slide_1(prs: Presentation) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_header_and_footer(slide, "MatDEM 集成版重验结果与问题汇报（1/3）：总体进展与悬臂梁大变形", 1)

    # Section 1 heading + INP keyword pill
    tb1 = slide.shapes.add_textbox(Inches(0.35), Inches(0.86), Inches(4.5), Inches(0.34))
    p1 = tb1.text_frame.paragraphs[0]
    r1 = p1.add_run()
    r1.text = "一、 负责四算例重新验收总览（已完成 3/4）"
    set_run_style(r1, 13.0, bold=True, color=NAVY)

    badge = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(4.95), Inches(0.86), Inches(8.03), Inches(0.33))
    badge.adjustments[0] = 0.15
    badge.fill.solid()
    badge.fill.fore_color.rgb = BLUE_BG
    badge.line.color.rgb = BLUE_ACCENT
    badge.line.width = Pt(0.75)
    btf = badge.text_frame
    btf.vertical_anchor = MSO_ANCHOR.MIDDLE
    bp = btf.paragraphs[0]
    bp.alignment = PP_ALIGN.CENTER
    br = bp.add_run()
    br.text = "新版 INP 提示词拼写变更必改项： *CalculationType → 11 （GPU 显式耦合）   |   *DetectionContactForce → 1"
    set_run_style(br, 9.8, bold=True, color=BLUE_FG)

    # Summary Table
    rows_data = [
        ["清单 / 需求号", "算例名称", "计算规模 / V100 耗时", "新版 MatDEM 核心量化结果", "验收红线标准", "当前结论"],
        [
            "#37 / 2.5.1",
            "悬臂梁瞬态/准静态大变形",
            "53,569 四面体单元\n2,338,200 步 (390 s)",
            "稳态自由端位移 110.20 mm（瞬态首峰 168.46 mm）；\n较 LS-DYNA +0.70%，较 Elastica 理论解 -2.05%",
            "最大位移 > 2h (80mm)\n相对误差 ≤ 10%",
            "√ 已通过",
        ],
        [
            "#40 / 2.6.2(2)",
            "巴西劈裂（FEM–DEM 共生）",
            "10,780 颗粒 + 6,406 单元\n240,000 步 (626 s, 12-15版)",
            "峰值 0.9424 MPa (1850.5 N) → 脆性陡降至 0.136 MPa；\n较纯 DEM -6.84%，较 LS-DYNA -0.70%，中轴断键 90.6%",
            "中央贯通劈裂破碎\n破裂压力误差 ≤ 30%",
            "√ 已通过",
        ],
        [
            "#39 基准 / 2.6.2(1)",
            "滚刀破岩（纯离散元基准）",
            "10,374 颗粒 / 29,531 键\n280,000 步 (1778 s, 12-15版)",
            "切入峰值 Fy = 599.8 kN；验收窗接触持续率 P = 1.000；\n窗口均值 Fy = 108.66 kN, Fx = +2.27 kN，断键 10,915 根",
            "持续有效破岩无失载\n提供同版本纯 DEM 基准",
            "√ 基准就绪",
        ],
        [
            "#39 / 2.6.2(1)",
            "滚刀破岩（FEM–DEM 共生）",
            "12-14 算至 39.1k 步越界\n12-15 耦合 Bug 修复中",
            "已定位原 inp 底座软化压溃根因并生成线弹性底座版 inp；\n待开发方修复 12-15 共生耦合 Bug 后重跑对标纯 DEM",
            "输出水平/竖向力历程\n较同版纯 DEM ≤ 30%",
            "◆ 待修复重跑",
        ],
    ]
    col_widths = [1.28, 2.25, 2.15, 4.30, 1.52, 1.13]
    row_heights = [0.34, 0.48, 0.48, 0.48, 0.48]
    tbl_shape = slide.shapes.add_table(5, 6, Inches(0.35), Inches(1.24), Inches(sum(col_widths)), Inches(sum(row_heights)))
    tbl = tbl_shape.table
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, rh in enumerate(row_heights):
        tbl.rows[ri].height = Inches(rh)

    for ri, row in enumerate(rows_data):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.06)
            cell.margin_right = Inches(0.06)
            cell.margin_top = Inches(0.02)
            cell.margin_bottom = Inches(0.02)
            cell.fill.solid()
            if ri == 0:
                cell.fill.fore_color.rgb = NAVY
            elif ci == 5:
                cell.fill.fore_color.rgb = AMBER_BG if "待修复" in val else GREEN_BG
            else:
                cell.fill.fore_color.rgb = CARD_BG if ri % 2 == 1 else ROW_ALT

            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.CENTER if (ri == 0 or ci in (0, 4, 5)) else PP_ALIGN.LEFT
            p.line_spacing = 1.12
            r = p.add_run()
            r.text = val
            if ri == 0:
                set_run_style(r, 10.0, bold=True, color=WHITE)
            elif ci == 5:
                set_run_style(r, 9.8, bold=True, color=AMBER_FG if "待修复" in val else GREEN_FG)
            else:
                set_run_style(r, 9.2, bold=(ci == 1), color=TEXT_DARK)

    # Bottom Card: Case 1 Cantilever
    add_card(slide, 0.35, 3.60, 12.63, 3.54, strip_color=BLUE_ACCENT)
    tb2 = slide.shapes.add_textbox(Inches(0.52), Inches(3.68), Inches(4.50), Inches(0.34))
    r2 = tb2.text_frame.paragraphs[0].add_run()
    r2.text = "二、 #37 三维悬臂梁大变形响应（2.5.1 — √ 已通过）"
    set_run_style(r2, 11.6, bold=True, color=NAVY)

    add_rich_bullets(
        slide,
        0.52,
        4.08,
        4.42,
        2.98,
        [
            ("几何与物理模型", "方截面直梁 L=450 mm, b=h=40 mm，E=150 MPa, ν=0.3；自由端施加横向总载荷 P=-126.74 N，局部阻尼 0.35。"),
            ("大变形门槛验证", "自由端瞬态最大位移达 168.46 mm，末段准静态稳态均值 110.20 mm，显著超过 2h = 80.0 mm 大变形门槛。"),
            ("双基准精度验证", "稳态端部位移较商业软件 LS-DYNA (109.43 mm) 误差仅 +0.70%，较 Elastica 大变形理论解 (112.50 mm) 误差 -2.05%（均远优于 ≤10% 红线）。"),
            ("全梁形态与一致性", "全梁轴线挠度 RMS 仅 1.94 mm (0.43% L)；V100 GPU (ctype=11) 与 CPU 解偏差 <0.01%，自动生成动画 -anim.gif。"),
        ],
        font_pt=9.7,
        space_after_pt=5.0,
    )

    add_picture_fit(slide, WS / "悬臂梁" / "fig1_cantilever_tip_history_matdem.png", 5.02, 3.72, 4.68, 3.28)
    add_picture_fit(slide, WS / "悬臂梁" / "fig_c3_lc0040_final_dualaxis_theory_ours_lsdyna.png", 9.80, 3.72, 3.06, 3.28)


def build_slide_2(prs: Presentation) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_header_and_footer(slide, "MatDEM 集成版重验结果与问题汇报（2/3）：巴西劈裂共生与滚刀纯离散元基准", 2)

    # Left Card: Brazil Splitting
    add_card(slide, 0.35, 0.88, 6.20, 6.26, strip_color=GREEN_FG)
    lt = slide.shapes.add_textbox(Inches(0.52), Inches(0.95), Inches(5.90), Inches(0.34))
    lr = lt.text_frame.paragraphs[0].add_run()
    lr.text = "算例 2：#40 巴西劈裂 FEM–DEM 共生耦合（2.6.2-2 — √ 已通过）"
    set_run_style(lr, 11.8, bold=True, color=NAVY)

    add_rich_bullets(
        slide,
        0.52,
        1.32,
        5.90,
        1.20,
        [
            ("破裂压力高精度达标", "12-15 版 (sigt1p90) 算完 240,000 步 (0 报错)；194k 步达峰 0.9424 MPa (1850.5 N)，较全盘纯 DEM (1.012 MPa) 误差 -6.84%、较 LS-DYNA (0.949 MPa) 误差 -0.70%（红线 ≤30%）。"),
            ("中央贯通与界面自洽", "过峰 10k 步脆性陡降 85.6% 至 0.136 MPa；中轴 |x|<5mm 断键占 90.57%，x=±16mm 耦合界面断键 0.00%（零早脱），左右半盘镜像对称张开 (-146.0 / +150.5 μm)。"),
        ],
        font_pt=9.4,
        space_after_pt=3.5,
    )

    add_picture_fit(slide, WS / "巴西劈裂共生耦合" / "fig1_brazil_sigma_Uy_matdem.png", 0.48, 2.52, 5.94, 2.40)
    add_picture_fit(slide, WS / "巴西劈裂共生耦合" / "fig2_brazil_wings_and_crack_matdem.png", 0.46, 4.98, 5.98, 2.08)

    # Right Card: Disc Cutter Pure DEM
    add_card(slide, 6.78, 0.88, 6.20, 6.26, strip_color=BLUE_ACCENT)
    rt = slide.shapes.add_textbox(Inches(6.95), Inches(0.95), Inches(5.90), Inches(0.34))
    rr = rt.text_frame.paragraphs[0].add_run()
    rr.text = "算例 3：#39 滚刀破岩纯离散元同版基准（2.6.2-1 — √ 基准就绪）"
    set_run_style(rr, 11.8, bold=True, color=NAVY)

    add_rich_bullets(
        slide,
        6.95,
        1.32,
        5.90,
        1.20,
        [
            ("消除早期失载与自动子循环", "12-15 版自动启用临界步长子循环 (auto nSub=2)，280,000 步 0 报错完算；验收窗 Ux∈[83, 240] mm 内接触持续率 P(Fy>100N) = 1.000，彻底解决旧 8.7.97 掉力问题。"),
            ("同版本接触力与破碎基准", "切入峰值竖向力 599.83 kN，窗口均值 Fy = 108.66 kN（前段主崩落区 243.3 kN）、Fx = +2.27 kN；断键 10,915/29,531 根（破碎颗粒 5,571 颗），待共生修复后直接对标。"),
        ],
        font_pt=9.4,
        space_after_pt=3.5,
    )

    add_picture_fit(slide, WS / "滚刀破岩" / "纯离散元" / "12-15版" / "fig1_cutter_dem_forces_1215.png", 6.91, 2.50, 5.94, 2.42)
    add_picture_fit(slide, WS / "滚刀破岩" / "纯离散元" / "12-15版" / "fig2_cutter_dem_bonds_1215.png", 6.89, 4.98, 5.98, 2.08)


def add_issue_card(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    tag_text: str,
    tag_bg: RGBColor,
    tag_fg: RGBColor,
    title: str,
    bullets: list[tuple[str, str]],
) -> None:
    add_card(slide, x, y, w, h, strip_color=tag_fg)
    # Status tag pill
    pill = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x + 0.16), Inches(y + 0.10), Inches(1.48), Inches(0.28))
    pill.adjustments[0] = 0.25
    pill.fill.solid()
    pill.fill.fore_color.rgb = tag_bg
    pill.line.fill.background()
    ptf = pill.text_frame
    ptf.vertical_anchor = MSO_ANCHOR.MIDDLE
    pp = ptf.paragraphs[0]
    pp.alignment = PP_ALIGN.CENTER
    pr = pp.add_run()
    pr.text = tag_text
    set_run_style(pr, 8.6, bold=True, color=tag_fg)

    # Title next to pill (single line)
    ttb = slide.shapes.add_textbox(Inches(x + 1.70), Inches(y + 0.08), Inches(w - 1.80), Inches(0.32))
    ttf = ttb.text_frame
    ttf.word_wrap = False
    ttf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tr = ttf.paragraphs[0].add_run()
    tr.text = title
    set_run_style(tr, 10.5, bold=True, color=NAVY)

    add_rich_bullets(slide, x + 0.18, y + 0.45, w - 0.30, h - 0.52, bullets, font_pt=9.3, space_after_pt=3.8)


def build_slide_3(prs: Presentation) -> None:
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_header_and_footer(slide, "MatDEM 集成版重验结果与问题汇报（3/3）：存在问题、根因诊断与解决进展", 3)

    cw, ch = 6.20, 2.78
    x1, x2 = 0.35, 6.78
    y1, y2 = 0.88, 3.78

    add_issue_card(
        slide,
        x1,
        y1,
        cw,
        ch,
        "● 阻塞项 · 修复中",
        RED_BG,
        RED_FG,
        "问题 1：滚刀共生耦合 (#39) Bug 与底座假软化越界",
        [
            ("报错现象", "① 12-15 版在滚刀共生耦合模式存在代码 Bug（开发方正在修复）；② 12-14 版算至 ~39,100 步报 Contact grid grows -> 1,573,534 及 gpu_contact_detect_3d.cu:678 越界崩溃。"),
            ("根因定位", "逐帧解析 VTK 查明：原 inp 外围/底座 fem_iface/fem_outer 采用了低强度软化本构 CModelType=13 (ft=1 MPa, D_max=0.99 且不删单元)；在 MatDEM 250~600 kN 推力下，35k 步底座 1,649 个单元软化至刚度剩 1%，16.2 mm 岩床压溃 16.48 mm 翻转飞点撑爆接触网格。"),
            ("解决动作", "已生成线弹性底座版 inp (CModelType=1，模量不变)，建议开发方修好共生 Bug 后直接用该文件联调重跑。"),
        ],
    )

    add_issue_card(
        slide,
        x2,
        y1,
        cw,
        ch,
        "◆ 多卡隐患 · 已规避",
        AMBER_BG,
        AMBER_FG,
        "问题 2：双卡 V100 下 neighbor_search.dll 跨卡句柄报错",
        [
            ("报错现象", "12-14 初版漏编 V100 sm_70 架构 (nhstep=234 崩溃)；重编补齐 sm_70 后单跑 0 号卡正常，但双卡并发跑第 2 张卡或残留旧 DLL 时仍报 bboxMinMaxKernel - invalid resource handle。"),
            ("根因定位", "PE 导入表核查发现 neighbor_search.dll 静态链接了私有 cudart_static（未动态共享 cudart64_12.dll）；当主程序切换到物理 2 号卡分配显存时，该 DLL 私有运行时仍留在物理 1 号卡启动核函数，引发跨卡非法句柄。"),
            ("解决动作", "运行前用 set CUDA_VISIBLE_DEVICES=0 (或 1) 隔离单卡可 100% 规避；建议开发方 CMake 增加 CUDA_RUNTIME_LIBRARY Shared 根治。"),
        ],
    )

    add_issue_card(
        slide,
        x1,
        y2,
        cw,
        ch,
        "√ 机制差异 · 已闭环",
        GREEN_BG,
        GREEN_FG,
        "问题 3：细观刚度/强度公式差异致旧参数宏观峰值漂移",
        [
            ("现象对比", "12-14 版两球弹簧串联使接触刚度减半；12-15 版改为 aKN=2*kn 恢复接触对刚度后，原 11-16 标定的 sig_t=2.93 MPa 在 MatDEM 压剪断裂准则下宏观劈裂强度升至 >1.47 MPa (+45.3%)，滚刀破岩力也升至 109~600 kN。"),
            ("解决与共享经验", "① 巴西劈裂等比回调细观 sig_t=1.90 MPa 后精准命中 0.942 MPa（误差 -0.7% / -6.8%）通过验收；② 提醒全组：含颗粒破岩算例重验须以 12-15 同版纯 DEM 为基准或重标定 sig_t，切勿直接跨版本硬比旧版纯 DEM 数值。"),
        ],
    )

    add_issue_card(
        slide,
        x2,
        y2,
        cw,
        ch,
        "■ 规范与必验项 · 待核",
        BLUE_BG,
        BLUE_FG,
        "问题 4：INP 提示词/输出列变更与 MxSim 打开必验项",
        [
            ("输入与脚本适配", "① 两个提示词修正拼写：*CalculationType=11、*DetectionContactForce=1（旧备份 inp 须同步更新）；② 监测文件 zMonitor-Node-*.csv 由旧 18 列精简为 15 列（Fx~Fz 移至第 12~14 列），旧后处理脚本须同步改列索引。"),
            ("MxSim 验收核查", "所有算例验收标准第 3 条均要求“云图与动画结果能用 MxSim 打开”。当前 *OutPostFormat=vtk 输出了 .vtk 与 -anim.gif（未直接生成 .mxdb），需与开发方明确 MxSim 导入方式并补齐打开截图/录屏。"),
        ],
    )

    # Bottom Next-Steps Action Bar
    bar = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.35), Inches(6.68), Inches(12.63), Inches(0.44))
    bar.adjustments[0] = 0.12
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY_DARK
    bar.line.fill.background()
    btf = bar.text_frame
    btf.vertical_anchor = MSO_ANCHOR.MIDDLE
    bp = btf.paragraphs[0]
    bp.alignment = PP_ALIGN.CENTER
    r_lead = bp.add_run()
    r_lead.text = "下一步收官计划： "
    set_run_style(r_lead, 9.4, bold=True, color=CYAN_LIGHT)
    r_body = bp.add_run()
    r_body.text = "① 跟进开发方修复 12-15 共生耦合 Bug  →  ② 用已备好的线弹性底座版 inp 跑完 #39 滚刀共生耦合（对标 12-15 纯 DEM 基准 ≤30%）  →  ③ 完成 4 算例 MxSim 打开验证"
    set_run_style(r_body, 9.2, bold=False, color=WHITE)


def main() -> None:
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)

    build_slide_1(prs)
    build_slide_2(prs)
    build_slide_3(prs)

    prs.save(str(OUT_PPTX))
    print(f"Saved PPTX: {OUT_PPTX} ({OUT_PPTX.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
