# -*- coding: utf-8 -*-
"""
开题汇报PPT生成脚本
题目：显式动力学有限元-离散元共生耦合方法及验证研究
共24页，16:9，学术风格
"""

from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.enum.shapes import MSO_AUTO_SHAPE_TYPE
from pptx.oxml.ns import qn
from lxml import etree

# ===== 颜色常量 =====
NAVY    = RGBColor(0x1A, 0x2E, 0x4A)
BLUE    = RGBColor(0x2E, 0x6D, 0xA4)
ORANGE  = RGBColor(0xC8, 0x40, 0x1B)
GREEN   = RGBColor(0x2E, 0x8B, 0x57)
WHITE   = RGBColor(0xFF, 0xFF, 0xFF)
NEAR_BK = RGBColor(0x1F, 0x1F, 0x1F)
GRAY    = RGBColor(0x6B, 0x6B, 0x6B)
LT_GRAY = RGBColor(0xF0, 0xF2, 0xF5)
LT_BLUE = RGBColor(0xE8, 0xF0, 0xF8)

FONT = "Microsoft YaHei"
W = Inches(13.333)
H = Inches(7.5)

# ===== 工具函数 =====

def set_bg(slide, rgb):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = rgb


def add_rect(slide, l, t, w, h, fill_rgb=None, line_rgb=None, line_pt=0):
    shape = slide.shapes.add_shape(MSO_AUTO_SHAPE_TYPE.RECTANGLE, l, t, w, h)
    if fill_rgb:
        shape.fill.solid()
        shape.fill.fore_color.rgb = fill_rgb
    else:
        shape.fill.background()
    sp_pr = shape._element.spPr
    ln = sp_pr.find(qn('a:ln'))
    if ln is None:
        ln = etree.SubElement(sp_pr, qn('a:ln'))
    for ch in list(ln):
        ln.remove(ch)
    if line_rgb and line_pt > 0:
        shape.line.color.rgb = line_rgb
        shape.line.width = Pt(line_pt)
        sf = etree.SubElement(ln, qn('a:solidFill'))
        srgb = etree.SubElement(sf, qn('a:srgbClr'))
        srgb.attrib['val'] = '{:02X}{:02X}{:02X}'.format(
            line_rgb[0], line_rgb[1], line_rgb[2])
        lw = etree.SubElement(ln, qn('a:prstDash'))
        lw.attrib['val'] = 'solid'
    else:
        etree.SubElement(ln, qn('a:noFill'))
    return shape


def _set_run(run, size, bold, italic, color, font=FONT):
    run.font.name = font
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    ea = rPr.find(qn('a:ea'))
    if ea is None:
        ea = etree.SubElement(rPr, qn('a:ea'))
    ea.attrib['typeface'] = font


def add_tb(slide, text, l, t, w, h, size=16, bold=False,
           color=NEAR_BK, align=PP_ALIGN.LEFT, italic=False, font=FONT):
    box = slide.shapes.add_textbox(l, t, w, h)
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.alignment = align
    run = p.add_run()
    run.text = text
    _set_run(run, size, bold, italic, color, font)
    return box


def add_lines(slide, lines, l, t, w, h,
              ds=14, dc=NEAR_BK, align=PP_ALIGN.LEFT):
    """
    lines items: str  |  (text, size, bold, color [, italic, spb_pt])
    """
    box = slide.shapes.add_textbox(l, t, w, h)
    tf = box.text_frame
    tf.word_wrap = True
    first = True
    for item in lines:
        if isinstance(item, str):
            tx, sz, bd, cl, it, spb = item, ds, False, dc, False, 0
        else:
            tx  = item[0]
            sz  = item[1] if len(item) > 1 else ds
            bd  = item[2] if len(item) > 2 else False
            cl  = item[3] if len(item) > 3 else dc
            it  = item[4] if len(item) > 4 else False
            spb = item[5] if len(item) > 5 else 0
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.alignment = align
        if spb:
            p.space_before = Pt(spb)
        run = p.add_run()
        run.text = tx
        _set_run(run, sz, bd, it, cl)
    return box


def title_bar(slide, title, sub=None):
    add_tb(slide, title, l=Inches(0.4), t=Inches(0.15),
           w=Inches(12.5), h=Inches(0.65), size=23, bold=True, color=NAVY)
    add_rect(slide, Inches(0.4), Inches(0.83), Inches(12.5), Pt(2.5), fill_rgb=BLUE)
    if sub:
        add_tb(slide, sub, l=Inches(0.4), t=Inches(0.86),
               w=Inches(12.5), h=Inches(0.28), size=12, color=GRAY, italic=True)


def section_page(slide, num, cn, en):
    set_bg(slide, WHITE)
    lw = Inches(4.2)
    add_rect(slide, 0, 0, lw, H, fill_rgb=NAVY)
    add_tb(slide, num, l=Inches(0.1), t=Inches(1.5), w=Inches(4.0), h=Inches(4.2),
           size=100, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
    add_rect(slide, Inches(4.5), Inches(3.28), Inches(1.8), Pt(3), fill_rgb=ORANGE)
    add_tb(slide, cn, l=Inches(4.5), t=Inches(2.3),
           w=Inches(8.5), h=Inches(1.0), size=32, bold=True, color=NAVY)
    add_tb(slide, en, l=Inches(4.5), t=Inches(3.42),
           w=Inches(8.5), h=Inches(0.5), size=17, color=BLUE, italic=True)
    add_rect(slide, 0, H - Inches(0.18), W, Inches(0.18), fill_rgb=NAVY)


# ===== 幻灯片逐页函数 =====

def p01_cover(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    add_rect(sl, 0, 0, W, Inches(0.25), fill_rgb=NAVY)
    add_rect(sl, 0, H - Inches(0.25), W, Inches(0.25), fill_rgb=NAVY)
    add_rect(sl, 0, Inches(0.25), W, Inches(4.0), fill_rgb=LT_GRAY)
    add_tb(sl, "显式动力学有限元-离散元",
           l=Inches(0.8), t=Inches(0.55), w=Inches(11.8), h=Inches(1.05),
           size=38, bold=True, color=NAVY, align=PP_ALIGN.CENTER)
    add_tb(sl, "共生耦合方法及验证研究",
           l=Inches(0.8), t=Inches(1.55), w=Inches(11.8), h=Inches(1.05),
           size=38, bold=True, color=NAVY, align=PP_ALIGN.CENTER)
    add_tb(sl, "Explicit Dynamics FEM\u2013DEM Coupling Method and Verification Study",
           l=Inches(0.8), t=Inches(2.7), w=Inches(11.8), h=Inches(0.5),
           size=17, color=BLUE, align=PP_ALIGN.CENTER, italic=True)
    add_rect(sl, Inches(3.0), Inches(3.32), Inches(7.3), Pt(1.5), fill_rgb=BLUE)
    add_lines(sl, [
        ("研究生：王  可", 17, False, NEAR_BK),
        ("导    师：[导师姓名]", 17, False, NEAR_BK),
        ("[所在学院]  ·  [专业名称]", 14, False, GRAY),
        ("2026年6月", 14, False, GRAY),
    ], l=Inches(4.2), t=Inches(4.4), w=Inches(5.0), h=Inches(2.5),
       align=PP_ALIGN.CENTER)


def p02_toc(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    add_rect(sl, 0, 0, W, Inches(0.25), fill_rgb=NAVY)
    add_rect(sl, 0, H - Inches(0.25), W, Inches(0.25), fill_rgb=NAVY)
    add_tb(sl, "汇  报  提  纲",
           l=Inches(0.5), t=Inches(0.3), w=Inches(12.3), h=Inches(0.55),
           size=26, bold=True, color=NAVY, align=PP_ALIGN.CENTER)
    add_rect(sl, Inches(0.5), Inches(0.88), Inches(12.3), Pt(2), fill_rgb=BLUE)
    toc = [
        ("01", "一、选题依据",          "研究背景  ·  方法局限  ·  研究切入点"),
        ("02", "二、研究内容与目标",     "研究对象  ·  四项工作内容  ·  四个具体目标"),
        ("03", "三、研究方案及可行性",   "InterfaceBond机制  ·  验证体系  ·  技术路线  ·  可行性"),
        ("04", "四、创新点",             "方法创新  ·  机制研究  ·  验证评价框架"),
        ("05", "五、研究基础与工作计划", "已有基础  ·  尚缺条件  ·  时间安排"),
    ]
    y0 = Inches(1.02)
    rh = Inches(1.14)
    for i, (num, ttl, sub) in enumerate(toc):
        y = y0 + i * rh
        add_rect(sl, Inches(0.5), y + Inches(0.23), Inches(0.52), Inches(0.52), fill_rgb=ORANGE)
        add_tb(sl, num, l=Inches(0.5), t=y + Inches(0.23),
               w=Inches(0.52), h=Inches(0.52), size=13, bold=True,
               color=WHITE, align=PP_ALIGN.CENTER)
        add_tb(sl, ttl, l=Inches(1.2), t=y + Inches(0.1),
               w=Inches(11.5), h=Inches(0.48), size=18, bold=True, color=NAVY)
        add_tb(sl, sub, l=Inches(1.2), t=y + Inches(0.6),
               w=Inches(11.5), h=Inches(0.35), size=13, color=GRAY)
        if i < 4:
            add_rect(sl, Inches(0.5), y + rh - Pt(0.8),
                     Inches(12.3), Pt(0.6), fill_rgb=LT_GRAY)


def p04_background(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "研究背景", "动力断裂问题的工程驱动")
    add_lines(sl, [
        ("工程背景", 15, True, NAVY),
        ("• 基础设施建设面临日益复杂的地质条件", 14, False, NEAR_BK, False, 4),
        ("  岩体节理  ·  层状复合结构  ·  非均质特征", 13, False, GRAY),
        ("动力荷载下的核心挑战", 15, True, NAVY, False, 8),
        ("• 爆破 · 冲击 · 地震等动力荷载作用下", 14, False, NEAR_BK, False, 4),
        ("  应力集中  →  局部开裂  →  工程岩体整体失稳", 14, False, ORANGE),
        ("数值模拟的关键议题", 15, True, NAVY, False, 8),
        ("• 合理刻画岩石材料在动载下演化的全过程", 14, False, NEAR_BK, False, 4),
        ("  连续变形  →  开裂萌生  →  最终碎裂", 14, False, BLUE),
        ("• 直接关系工程岩体动力稳定性评价的可靠性", 14, False, NEAR_BK, False, 2),
        ("典型工程场景", 15, True, NAVY, False, 8),
        ("  矿山岩体爆破  ·  隧道冲击开挖  ·  边坡动力失稳", 14, False, NEAR_BK, False, 4),
    ], l=Inches(0.4), t=Inches(1.05), w=Inches(6.8), h=Inches(6.2))
    add_rect(sl, Inches(7.5), Inches(1.05), Inches(5.4), Inches(6.2),
             fill_rgb=LT_GRAY, line_rgb=BLUE, line_pt=1)
    add_lines(sl, [
        ("连续变形（弹性阶段）", 14, True, NAVY),
        ("", 6, False, NEAR_BK),
        ("      ↓  动力荷载（爆破 / 冲击）", 13, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("裂纹萌生", 14, True, ORANGE, False, 4),
        ("      ↓", 13, False, NEAR_BK),
        ("裂纹扩展", 14, True, ORANGE),
        ("      ↓", 13, False, NEAR_BK),
        ("材料破碎", 14, True, RGBColor(0xB0, 0x00, 0x00)),
        ("", 10, False, NEAR_BK),
        ("典型工程场景：", 13, True, NAVY, False, 4),
        ("矿山爆破  ·  隧道开挖  ·  边坡失稳", 12, False, NEAR_BK, False, 2),
    ], l=Inches(7.7), t=Inches(1.3), w=Inches(5.0), h=Inches(5.7),
       align=PP_ALIGN.CENTER)


def p05_methods(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "现有数值方法：各有所长，共生耦合是出路")
    cols = [
        ("FEM（有限元）",
         "连续介质，计算成熟\n弹性分析效率高\n多场耦合能力强",
         "难以处理强非连续演化\n及破裂后接触问题"),
        ("DEM（离散元）",
         "颗粒系统，天然处理\n接触与大变形\n适合裂后行为描述",
         "全域模拟计算代价大\n细尺度参数匹配困难"),
        ("FDEM（有限-离散元统一法）",
         "单一求解器\n连续→非连续全过程覆盖\n岩石断裂领域广泛应用",
         "全域内聚单元密布\n接触检索量极大\n算力压力突出"),
    ]
    cw = Inches(3.9)
    ch = Inches(5.4)
    gp = Inches(0.2)
    y1 = Inches(1.1)
    for i, (ttl, pros, cons) in enumerate(cols):
        x = Inches(0.4) + i * (cw + gp)
        add_rect(sl, x, y1, cw, ch, fill_rgb=LT_BLUE, line_rgb=BLUE, line_pt=1.2)
        add_rect(sl, x, y1, cw, Inches(0.48), fill_rgb=NAVY)
        add_tb(sl, ttl, l=x, t=y1, w=cw, h=Inches(0.48),
               size=14, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
        add_tb(sl, "优势", l=x + Inches(0.12), t=y1 + Inches(0.52),
               w=cw - Inches(0.24), h=Inches(0.3), size=13, bold=True, color=BLUE)
        add_tb(sl, pros, l=x + Inches(0.12), t=y1 + Inches(0.84),
               w=cw - Inches(0.24), h=Inches(1.65), size=13, color=NEAR_BK)
        add_rect(sl, x + Inches(0.12), y1 + Inches(2.6),
                 cw - Inches(0.24), Pt(1), fill_rgb=ORANGE)
        add_tb(sl, "局限", l=x + Inches(0.12), t=y1 + Inches(2.66),
               w=cw - Inches(0.24), h=Inches(0.3), size=13, bold=True, color=ORANGE)
        add_tb(sl, cons, l=x + Inches(0.12), t=y1 + Inches(2.98),
               w=cw - Inches(0.24), h=Inches(1.5), size=13, color=NEAR_BK)
    add_rect(sl, Inches(0.4), Inches(6.68), Inches(12.5), Inches(0.57), fill_rgb=NAVY)
    add_tb(sl,
           "→  FEM–DEM 共生耦合：连续区用FEM + 破裂区用DEM，同一模型同步求解"
           "  =  区域最优 + 计算可控",
           l=Inches(0.5), t=Inches(6.7), w=Inches(12.3), h=Inches(0.53),
           size=14, bold=True, color=WHITE, align=PP_ALIGN.CENTER)


def p06_entry(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "研究切入点：从工程需求到系统验证链条")
    # 左侧链条
    chain = [
        ("动力断裂问题", NAVY, True),
        ("岩体爆破  ·  冲击  ·  高速动力响应", GRAY, False),
        ("ARROW",),
        ("需要显式动力学框架", NAVY, True),
        ("避免大型矩阵迭代，高效处理强非线性与接触碰撞", GRAY, False),
        ("ARROW",),
        ("FEM-DEM 共生耦合", NAVY, True),
        ("连续区FEM + 破裂区DEM，同步求解", GRAY, False),
        ("ARROW",),
        ("预分区局部策略", NAVY, True),
        ("颗粒仅在潜在破裂区，远场纯FEM", GRAY, False),
        ("ARROW",),
        ("InterfaceBond 界面机制", NAVY, True),
        ("弹簧-强度型约束，非匹配节点传力", GRAY, False),
        ("ARROW",),
        ("多层次系统验证体系", ORANGE, True),
        ("4类算例  ·  定量对标  ·  效能评价", GRAY, False),
    ]
    yc = Inches(1.05)
    for item in chain:
        if item[0] == "ARROW":
            add_tb(sl, "▼", l=Inches(0.5), t=yc,
                   w=Inches(6.2), h=Inches(0.22),
                   size=11, color=BLUE, align=PP_ALIGN.CENTER)
            yc += Inches(0.24)
        elif item[2]:  # bold header
            bg = RGBColor(0xFF, 0xEE, 0xE8) if item[1] == ORANGE else LT_BLUE
            add_rect(sl, Inches(0.4), yc, Inches(6.3), Inches(0.38),
                     fill_rgb=bg, line_rgb=item[1], line_pt=0.8)
            add_tb(sl, item[0], l=Inches(0.5), t=yc,
                   w=Inches(6.1), h=Inches(0.38),
                   size=14, bold=True, color=item[1], align=PP_ALIGN.CENTER)
            yc += Inches(0.38)
        else:
            add_tb(sl, item[0], l=Inches(0.5), t=yc,
                   w=Inches(6.1), h=Inches(0.26),
                   size=12, color=GRAY, align=PP_ALIGN.CENTER)
            yc += Inches(0.28)
    # 右侧问题与应对
    add_rect(sl, Inches(7.0), Inches(1.05), Inches(5.9), Inches(6.15),
             fill_rgb=LT_GRAY, line_rgb=GRAY, line_pt=0.5)
    add_lines(sl, [
        ("现有研究不足", 15, True, NAVY),
        ("", 4, False, NEAR_BK),
        ("三维显式动力学验证不足", 14, True, ORANGE, False, 6),
        ("界面协调在动力条件下适用性有待评估", 13, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("全域共生接触检索冗余", 14, True, ORANGE, False, 6),
        ("未破裂区仍维持大量颗粒与接触检索", 13, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("三维显式断裂系统验证体系不完善", 14, True, ORANGE, False, 6),
        ("难以系统评价界面键方法力学精度", 13, False, NEAR_BK),
        ("", 8, False, NEAR_BK),
        ("本课题应对策略", 15, True, NAVY, False, 4),
        ("", 4, False, NEAR_BK),
        ("\u2713  预分区局部共生（减少冗余计算）", 13, False, RGBColor(0x00, 0x70, 0x00), False, 4),
        ("\u2713  InterfaceBond机制研究", 13, False, RGBColor(0x00, 0x70, 0x00), False, 2),
        ("\u2713  多层次验证链条构建", 13, False, RGBColor(0x00, 0x70, 0x00), False, 2),
    ], l=Inches(7.2), t=Inches(1.25), w=Inches(5.5), h=Inches(5.8))


def p08_model(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "研究对象：预分区局部FEM-DEM共生耦合模型")
    add_lines(sl, [
        ("核心建模原则", 15, True, NAVY),
        ("", 4, False, NEAR_BK),
        ("• 同一连续部件内的双域模型", 14, False, NEAR_BK, False, 4),
        ("  远场区：纯FEM，不布置颗粒", 13, False, BLUE),
        ("  破裂区：FEM + 带键DEM 共生子域", 13, False, ORANGE),
        ("", 4, False, NEAR_BK),
        ("• 界面连接：InterfaceBond", 14, False, NEAR_BK, False, 4),
        ("  非匹配节点间弹簧-强度型约束传力", 13, False, GRAY),
        ("", 4, False, NEAR_BK),
        ("• 破裂区在建模阶段预先给定", 14, False, NEAR_BK, False, 4),
        ("  不涉及加载过程中的在线单元-颗粒转化", 13, False, GRAY),
        ("", 4, False, NEAR_BK),
        ("• 计算平台：MultiFracS（课题组自主研发）", 14, False, NEAR_BK, False, 4),
        ("", 8, False, NEAR_BK),
        ("区别于：", 13, True, NAVY),
        ("  × 自适应在线转化路线", 12, False, GRAY, False, 2),
        ("  × 跨部件分区接触耦合", 12, False, GRAY, False, 2),
    ], l=Inches(0.4), t=Inches(1.05), w=Inches(6.0), h=Inches(6.2))
    add_rect(sl, Inches(6.8), Inches(1.05), Inches(6.1), Inches(6.2),
             fill_rgb=LT_GRAY, line_rgb=BLUE, line_pt=1)
    add_lines(sl, [
        ("图1  预分区双域模型示意", 13, True, NAVY),
        ("", 8, False, NEAR_BK),
        ("\u250c" + "\u2500" * 28 + "\u2510", 12, False, BLUE),
        ("\u2502  远场纯FEM区（连续变形描述）     \u2502", 12, False, GRAY),
        ("\u2502                                  \u2502", 12, False, BLUE),
        ("\u2502  \u2554" + "\u2550" * 20 + "\u2557      \u2502", 12, False, BLUE),
        ("\u2502  \u2551  破裂区FEM-DEM共生子域  \u2551      \u2502", 12, False, ORANGE),
        ("\u2502  \u2551  InterfaceBond 界面键   \u2551      \u2502", 12, False, ORANGE),
        ("\u2502  \u255a" + "\u2550" * 20 + "\u255d      \u2502", 12, False, BLUE),
        ("\u2502                                  \u2502", 12, False, BLUE),
        ("\u2514" + "\u2500" * 28 + "\u2518", 12, False, BLUE),
        ("", 8, False, NEAR_BK),
        ("（实际图形见开题报告图1）", 12, False, GRAY, True),
    ], l=Inches(7.0), t=Inches(1.3), w=Inches(5.7), h=Inches(5.7),
       align=PP_ALIGN.CENTER)


def p09_content(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "研究内容：四项工作")
    grid = [
        ("(1) 预分区局部共生模型构建",
         "• 在MultiFracS框架内建立预分区局部模型\n• 配置全域共生参照对比模型\n• 明确InterfaceBond布置与跨域传力路径",
         BLUE),
        ("(2) InterfaceBond界面键机制研究",
         "• 明确法向/切向刚度与断裂准则参数\n• 分析键断裂前后力–位移传递特征\n• 连续–非连续转化过程界面响应行为",
         BLUE),
        ("(3) 显式动力学条件下界面协调分析",
         "• Ghost力识别与机理分析\n• 应力波异常反射判断控制\n• 临界时间步失配与数值稳定性控制",
         NAVY),
        ("(4) 标准验证算例与计算效能评价",
         "• 4类典型算例数值复现\n• 与已有数值/试验结果定量对比\n• 接触检索规模+计算耗时统计分析",
         NAVY),
    ]
    gw = Inches(5.9)
    gh = Inches(2.55)
    gg = Inches(0.2)
    xs = [Inches(0.4), Inches(0.4) + gw + gg]
    ys = [Inches(1.1), Inches(1.1) + gh + gg]
    for idx, (gt, gc, gcol) in enumerate(grid):
        row, col = idx // 2, idx % 2
        x, y = xs[col], ys[row]
        add_rect(sl, x, y, gw, gh,
                 fill_rgb=LT_BLUE if row == 0 else LT_GRAY,
                 line_rgb=gcol, line_pt=1.5)
        add_rect(sl, x, y, gw, Inches(0.45), fill_rgb=gcol)
        add_tb(sl, gt, l=x + Inches(0.1), t=y,
               w=gw - Inches(0.2), h=Inches(0.45),
               size=14, bold=True, color=WHITE)
        add_tb(sl, gc, l=x + Inches(0.15), t=y + Inches(0.52),
               w=gw - Inches(0.3), h=gh - Inches(0.62), size=13, color=NEAR_BK)


def p10_goals(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "研究目标：总体目标与四个具体目标")
    add_rect(sl, Inches(0.4), Inches(1.1), Inches(12.5), Inches(0.85), fill_rgb=NAVY)
    add_tb(sl,
           "总体目标：建立并验证预分区局部FEM-DEM共生耦合方法，在MultiFracS完成功能集成，"
           "通过典型动力断裂算例开展数值复现与对标验证，检验方法适用性与计算效能。",
           l=Inches(0.55), t=Inches(1.12), w=Inches(12.2), h=Inches(0.82),
           size=13, color=WHITE)
    goals = [
        ("①", "预分区局部共生方法设计与MultiFracS集成",
         "完成InterfaceBond界面连接模块实现，建立局部共生模型与全域共生参照模型"),
        ("②", "明确界面键参数配置方法与稳定性观测指标体系",
         "键刚度·断裂准则参数配置方法，界面力残差·能量演化·波传播稳定性指标"),
        ("③", "完成4类典型验证算例数值复现与结果对比验证",
         "悬臂梁  ·  单轴拉伸杆  ·  巴西劈裂  ·  模式I裂纹板"),
        ("④", "完成局部共生与全域共生参照模型计算效能定量对比分析",
         "接触检索规模 · 计算耗时变化规律 · 精度-效率权衡评价"),
    ]
    gh2 = Inches(1.25)
    for i, (num, gt, gd) in enumerate(goals):
        gy = Inches(2.1) + i * gh2
        add_rect(sl, Inches(0.4), gy + Inches(0.22), Inches(0.44), Inches(0.44), fill_rgb=ORANGE)
        add_tb(sl, num, l=Inches(0.4), t=gy + Inches(0.22),
               w=Inches(0.44), h=Inches(0.44),
               size=13, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
        add_tb(sl, gt, l=Inches(1.0), t=gy + Inches(0.16),
               w=Inches(11.9), h=Inches(0.38), size=15, bold=True, color=NAVY)
        add_tb(sl, gd, l=Inches(1.0), t=gy + Inches(0.56),
               w=Inches(11.9), h=Inches(0.45), size=13, color=GRAY)
        if i < 3:
            add_rect(sl, Inches(0.4), gy + gh2 - Pt(0.8), Inches(12.5), Pt(0.6), fill_rgb=LT_GRAY)


def p12_interface(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "InterfaceBond：弹簧-强度型界面力学模型")
    add_rect(sl, Inches(0.4), Inches(1.05), Inches(6.0), Inches(6.2),
             fill_rgb=LT_GRAY, line_rgb=BLUE, line_pt=1)
    add_lines(sl, [
        ("图2  InterfaceBond界面传力示意", 13, True, NAVY),
        ("", 8, False, NEAR_BK),
        ("FEM连续域节点", 13, True, BLUE, False, 6),
        ("", 4, False, NEAR_BK),
        ("\u2190\u2500\u2500  Kn（法向弹簧）  \u2500\u2500\u2192", 12, False, NEAR_BK, False, 2),
        ("\u2190\u2500\u2500  Kt（切向弹簧×2）\u2500\u2500\u2192", 12, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("DEM颗粒质心", 13, True, ORANGE, False, 2),
        ("", 10, False, NEAR_BK),
        ("键未断  →  弹簧连续传力", 13, False, RGBColor(0x00, 0x70, 0x00), False, 6),
        ("键断裂  →  允许局部分离", 13, False, ORANGE, False, 2),
        ("断裂后启动必要接触检索", 12, False, GRAY),
        ("", 8, False, NEAR_BK),
        ("（实际图形见开题报告图2）", 12, False, GRAY, True),
    ], l=Inches(0.6), t=Inches(1.25), w=Inches(5.6), h=Inches(5.8),
       align=PP_ALIGN.CENTER)
    add_lines(sl, [
        ("力更新（增量本构）", 15, True, NAVY),
        ("  F(t) = F(t\u2212\u0394t) \u2212 K\u00b7\u0394u", 15, False, NEAR_BK, True, 4),
        ("  K = diag(Kt, Kt, Kn)", 13, False, GRAY, True),
        ("  vc = \u03a3wi\u00b7vi  （连续侧速度插值）", 13, False, GRAY),
        ("", 6, False, NEAR_BK),
        ("断裂准则", 15, True, NAVY, False, 6),
        ("  \u25a0 法向拉伸断裂：", 14, False, NEAR_BK, False, 4),
        ("     \u2212Fn \u2265 \u03c3t \u00b7 Aeq", 14, False, ORANGE, True),
        ("  \u25a0 剪切断裂（Mohr-Coulomb）：", 14, False, NEAR_BK, False, 4),
        ("     Fs \u2265 Fn\u00b7tan\u03c6 + c\u00b7Aeq", 14, False, ORANGE, True),
        ("", 6, False, NEAR_BK),
        ("断裂后行为", 15, True, NAVY, False, 6),
        ("  • 拉伸断裂后：法向力、\u03c3t、c 置零", 13, False, NEAR_BK, False, 4),
        ("  • 剪切断裂后：切向力按残余摩擦修正", 13, False, NEAR_BK, False, 2),
        ("", 6, False, NEAR_BK),
        ("参数标定", 15, True, NAVY, False, 6),
        ("  Kn, Kt 结合FEM网格与DEM颗粒特征尺度，", 13, False, NEAR_BK, False, 4),
        ("  通过预试算对刚度与强度参数进行标定", 13, False, NEAR_BK),
    ], l=Inches(6.7), t=Inches(1.05), w=Inches(6.2), h=Inches(6.2))


def p13_explicit(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "显式动力学求解：中心差分格式与时间步控制")
    add_lines(sl, [
        ("系统运动方程", 15, True, NAVY),
        ("  M\u00b7\u00fc + C\u00b7\u0075\u0307 = F(u)", 15, False, NEAR_BK, True, 4),
        ("  F = FEM内力 + DEM接触力 + InterfaceBond键力", 12, False, GRAY),
        ("", 6, False, NEAR_BK),
        ("时间步稳定性条件", 15, True, NAVY, False, 6),
        ("  \u0394t \u2264 Lmin / c", 15, False, ORANGE, True, 4),
        ("  全局取：\u0394t = min(\u0394tFEM,  \u0394tDEM)", 14, False, NEAR_BK, True, 2),
        ("  FEM侧：受网格尺寸与材料波速约束", 13, False, GRAY, False, 4),
        ("  DEM侧：受接触/键刚度约束", 13, False, GRAY, False, 2),
        ("", 6, False, NEAR_BK),
        ("关键数值问题", 15, True, NAVY, False, 6),
        ("  \u2460  FEM与DEM临界时间步不匹配", 14, False, ORANGE, False, 4),
        ("  \u2461  Ghost力（非物理不平衡力）", 14, False, ORANGE, False, 2),
        ("  \u2462  应力波在界面处异常反射", 14, False, ORANGE, False, 2),
        ("", 6, False, NEAR_BK),
        ("稳定性监测指标", 15, True, NAVY, False, 6),
        ("  界面力残差  ·  系统总能量演化", 13, False, NEAR_BK, False, 4),
        ("  临界时间步  ·  波传播特征", 13, False, NEAR_BK, False, 2),
    ], l=Inches(0.4), t=Inches(1.05), w=Inches(6.5), h=Inches(6.2))
    add_rect(sl, Inches(7.2), Inches(1.05), Inches(5.7), Inches(6.2),
             fill_rgb=LT_GRAY, line_rgb=NAVY, line_pt=1)
    add_lines(sl, [
        ("正常传播 vs 界面异常反射", 14, True, NAVY),
        ("", 6, False, NEAR_BK),
        ("    FEM区              DEM区", 12, False, GRAY, False, 4),
        ("\u2500" * 28, 11, False, GRAY),
        ("正常：  \u2192\u2192\u2192\u2192\u2192 | \u2192\u2192\u2192\u2192\u2192", 13, False, RGBColor(0x00, 0x70, 0x00), False, 4),
        ("异常：  \u2192\u2192\u2192\u2199 | \u2197\u2192\u2192\u2192", 13, False, ORANGE, False, 2),
        ("     反射波\u2191 |  \u2191 透射不足", 12, False, ORANGE),
        ("", 8, False, NEAR_BK),
        ("Ghost力示意", 14, True, NAVY, False, 4),
        ("  键力 \u2260 内力变化 \u2192 非物理残差", 13, False, NEAR_BK, False, 4),
        ("  能量监测识别异常耗散", 13, False, NEAR_BK, False, 2),
        ("", 8, False, NEAR_BK),
        ("理论参照（不作核心贡献）：", 13, True, NAVY, False, 4),
        ("  异步长并行计算 [A30]", 12, False, GRAY, False, 4),
        ("  粗粒化强化映射 [A33]", 12, False, GRAY, False, 2),
    ], l=Inches(7.4), t=Inches(1.25), w=Inches(5.3), h=Inches(5.8),
       align=PP_ALIGN.CENTER)


def p14_validation(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "验证体系：四层递进，构成完整验证链条")
    bcolors = [BLUE, GREEN, NAVY, ORANGE]
    btitles = ["第一层\n显式动力学验证", "第二层\n连续响应验证",
               "第三层\n共生耦合验证", "第四层\n断裂行为验证"]
    bcases = ["悬臂梁\n大位移几何非线性", "拉伸杆\n波传播连续性",
              "拉伸杆\nFEM vs 共生耦合", "巴西劈裂\n+ Mode I裂纹板"]
    bw = Inches(2.75)
    bh = Inches(1.65)
    aw = Inches(0.35)
    total = 4 * bw + 3 * aw
    sx = (W - total) / 2
    by2 = Inches(1.12)
    for i in range(4):
        bx = sx + i * (bw + aw)
        add_rect(sl, bx, by2, bw, bh, fill_rgb=bcolors[i])
        add_lines(sl, [(btitles[i], 13, True, WHITE), (bcases[i], 12, False, WHITE, False, 4)],
                  l=bx + Inches(0.05), t=by2 + Inches(0.05),
                  w=bw - Inches(0.1), h=bh - Inches(0.1),
                  align=PP_ALIGN.CENTER)
        if i < 3:
            add_tb(sl, "\u2192", l=bx + bw, t=by2 + Inches(0.62),
                   w=aw, h=Inches(0.4), size=18, bold=True, color=GRAY,
                   align=PP_ALIGN.CENTER)
    # 表格
    ty = Inches(3.05)
    hdrs = ["算例", "验证层级", "主要对比对象", "关键评价指标"]
    cws = [Inches(1.7), Inches(2.1), Inches(4.3), Inches(4.4)]
    add_rect(sl, Inches(0.4), ty, Inches(12.5), Inches(0.42), fill_rgb=NAVY)
    xp = Inches(0.4)
    for h2, cw2 in zip(hdrs, cws):
        add_tb(sl, h2, l=xp + Inches(0.05), t=ty,
               w=cw2 - Inches(0.1), h=Inches(0.42),
               size=13, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
        xp += cw2
    trows = [
        ("悬臂梁", "显式动力学精度", "Abaqus几何非线性FEM结果", "梁端位移时程  ·  荷载-位移曲线"),
        ("拉伸杆", "连续+共生耦合", "一维弹性波解  ·  纯FEM结果", "波传播时程  ·  界面力残差  ·  能量守恒"),
        ("巴西劈裂", "断裂行为", "已有数值/试验结果", "裂纹路径  ·  起裂位置  ·  峰值载荷"),
        ("Mode I板", "断裂+界面", "已有数值/试验结果", "扩展速度v-t曲线  ·  路径偏转行为"),
    ]
    rbgs = [WHITE, LT_GRAY, WHITE, LT_GRAY]
    for k, (tr, rbg) in enumerate(zip(trows, rbgs)):
        ry = ty + Inches(0.42) + k * Inches(0.8)
        add_rect(sl, Inches(0.4), ry, Inches(12.5), Inches(0.8), fill_rgb=rbg)
        xp = Inches(0.4)
        for j, (cell, cw2) in enumerate(zip(tr, cws)):
            add_tb(sl, cell, l=xp + Inches(0.07), t=ry + Inches(0.07),
                   w=cw2 - Inches(0.14), h=Inches(0.66),
                   size=12, bold=(j == 0), color=NAVY if j == 0 else NEAR_BK)
            xp += cw2


def p15_beam(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "验证算例①：三维悬臂梁——显式动力学精度验证（第一层）")
    add_rect(sl, Inches(0.4), Inches(1.05), Inches(5.8), Inches(6.2),
             fill_rgb=LT_GRAY, line_rgb=BLUE, line_pt=1)
    add_lines(sl, [
        ("三维悬臂梁几何模型", 14, True, NAVY),
        ("", 6, False, NEAR_BK),
        ("\u25ae\u25ae\u25ae\u25ae  \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550  \u25b6 F", 14, False, BLUE, False, 6),
        ("固定端                      自由端", 12, False, GRAY),
        ("", 8, False, NEAR_BK),
        ("L = 1.0 m", 14, False, NEAR_BK, False, 6),
        ("截面：0.01 m × 0.01 m", 14, False, NEAR_BK, False, 2),
        ("237个四面体单元（纯FEM模型）", 13, False, NEAR_BK, False, 2),
        ("", 6, False, NEAR_BK),
        ("材料参数", 13, True, NAVY, False, 4),
        ("E=60 GPa  |  \u03bd=0.2  |  \u03c1=2000 kg/m\u00b3", 13, False, NEAR_BK, False, 2),
        ("", 6, False, NEAR_BK),
        ("加载：1 s内线性加载至 80 N", 13, False, NEAR_BK, False, 4),
        ("\u0394t = 1\u00d710\u207b\u2077 s（中心差分显式积分）", 13, False, NEAR_BK, False, 2),
    ], l=Inches(0.6), t=Inches(1.25), w=Inches(5.4), h=Inches(5.8),
       align=PP_ALIGN.CENTER)
    add_lines(sl, [
        ("对比对象", 15, True, NAVY),
        ("  Abaqus 几何非线性有限元结果", 14, True, BLUE, False, 4),
        ("  文献：Lei et al. (2023) [A10]", 13, False, GRAY, True),
        ("", 6, False, NEAR_BK),
        ("评价指标", 15, True, NAVY, False, 6),
        ("  • 梁端位移时程曲线", 14, False, NEAR_BK, False, 4),
        ("  • 荷载–位移响应（含几何非线性效应）", 14, False, NEAR_BK, False, 2),
        ("  • 线性FEM vs 非线性FEM响应差异", 14, False, NEAR_BK, False, 2),
        ("", 6, False, NEAR_BK),
        ("验证意义", 15, True, NAVY, False, 6),
        ("  确认MultiFracS显式时间积分求解器", 14, False, NEAR_BK, False, 4),
        ("  在大位移·几何非线性条件下的精度", 14, False, NEAR_BK),
        ("  为后续共生耦合算例奠定求解器基础", 13, False, GRAY, False, 4),
    ], l=Inches(6.5), t=Inches(1.05), w=Inches(6.4), h=Inches(6.2))


def p16_rod(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "验证算例②：三维单轴拉伸杆——连续响应+共生耦合验证（第二·三层）")
    add_rect(sl, Inches(0.4), Inches(1.05), Inches(5.8), Inches(6.2),
             fill_rgb=LT_GRAY, line_rgb=BLUE, line_pt=1)
    add_lines(sl, [
        ("三维单轴拉伸杆模型", 14, True, NAVY),
        ("50 mm \u00d7 50 mm \u00d7 100 mm", 12, False, GRAY, False, 4),
        ("", 6, False, NEAR_BK),
        ("\u27f5 \u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500 \u27f6", 12, False, GRAY, False, 2),
        ("\u250c\u2500\u2500\u2500\u2500\u252c\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u252c\u2500\u2500\u2500\u2500\u2510", 12, False, BLUE),
        ("\u2502\u7ea6\u675fFEM\u2502  FEM-DEM共生区  \u2502\u7ea6\u675fFEM\u2502", 12, False, NEAR_BK),
        ("\u2502  \u8fdc\u573a  \u2502   InterfaceBond  \u2502  \u8fdc\u573a  \u2502", 12, False, NEAR_BK),
        ("\u2514\u2500\u2500\u2500\u2500\u2534\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2534\u2500\u2500\u2500\u2500\u2518", 12, False, BLUE),
        ("  \u2191 脉冲加载端   固定/低反射边界 \u2191", 11, False, GRAY),
        ("", 8, False, NEAR_BK),
        ("主要参数（弹性阶段）", 13, True, NAVY, False, 4),
        ("E=12.5 GPa | \u03bd=0.25 | \u03c1=2400 kg/m\u00b3", 12, False, NEAR_BK, False, 2),
        ("网格尺寸 h = 1.5 mm", 12, False, NEAR_BK, False, 2),
    ], l=Inches(0.6), t=Inches(1.25), w=Inches(5.4), h=Inches(5.8),
       align=PP_ALIGN.CENTER)
    add_lines(sl, [
        ("验证层级②  连续响应验证", 15, True, BLUE),
        ("  弹性波是否正常在FEM-DEM界面透射？", 14, False, NEAR_BK, False, 4),
        ("  对比：一维弹性波传播解析解", 14, False, NEAR_BK),
        ("  指标：应力/速度时程  ·  透反射系数", 13, False, GRAY),
        ("", 6, False, NEAR_BK),
        ("验证层级③  共生耦合协调验证", 15, True, NAVY, False, 6),
        ("  共生耦合模型 vs 纯FEM对比分析", 14, False, NEAR_BK, False, 4),
        ("  InterfaceBond界面协调是否可靠？", 14, False, NEAR_BK),
        ("  指标：界面力残差  ·  Ghost力水平", 13, False, GRAY),
        ("         系统能量守恒性", 13, False, GRAY),
        ("", 6, False, NEAR_BK),
        ("特别说明", 14, True, ORANGE, False, 6),
        ("  拉伸杆同时承担第②③两层验证功能：", 13, False, NEAR_BK, False, 4),
        ("  不开裂阶段  →  界面连续传递检验", 13, False, NEAR_BK, False, 2),
        ("  共生 vs 纯FEM  →  界面协调有效性", 13, False, NEAR_BK, False, 2),
        ("  避免为凑层次而额外增加算例数量", 12, False, GRAY, True, 2),
    ], l=Inches(6.5), t=Inches(1.05), w=Inches(6.4), h=Inches(6.2))


def p17_fracture(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "验证算例③④：断裂行为验证——拉剪开裂与动态裂纹扩展（第四层）")
    add_rect(sl, Inches(6.5), Inches(1.05), Pt(1.5), Inches(6.2), fill_rgb=LT_GRAY)
    add_lines(sl, [
        ("算例③  巴西劈裂", 15, True, NAVY),
        ("", 4, False, NEAR_BK),
        ("模型", 13, True, NAVY, False, 4),
        ("• 含预制交叉裂纹的圆柱试件", 13, False, NEAR_BK, False, 2),
        ("• 裂纹倾角\u03b1多工况覆盖", 13, False, NEAR_BK, False, 2),
        ("• 潜在破裂区：FEM-DEM共生子域", 13, False, NEAR_BK, False, 2),
        ("", 4, False, NEAR_BK),
        ("加载：径向对压（位移/速度控制）", 13, False, NEAR_BK, False, 4),
        ("", 4, False, NEAR_BK),
        ("对比：已有数值/试验结果", 13, True, NAVY, False, 4),
        ("起裂位置  ·  扩展路径  ·  最终破坏模式", 13, False, NEAR_BK, False, 2),
        ("", 4, False, NEAR_BK),
        ("评价指标", 13, True, NAVY, False, 4),
        ("拉伸/剪切键失效时空分布", 13, False, NEAR_BK, False, 2),
        ("峰值载荷  ·  裂纹扩展路径形态", 13, False, NEAR_BK, False, 2),
    ], l=Inches(0.4), t=Inches(1.05), w=Inches(5.9), h=Inches(6.2))
    add_lines(sl, [
        ("算例④  模式I裂纹板", 15, True, NAVY),
        ("", 4, False, NEAR_BK),
        ("模型（三点弯构型）", 13, True, NAVY, False, 4),
        ("• 层状梁板：预制竖向缺口 + 斜向界面", 13, False, NEAR_BK, False, 2),
        ("• 连续域—离散域—连续域 预分区", 13, False, NEAR_BK, False, 2),
        ("• InterfaceBond连接斜向界面（图3）", 13, False, NEAR_BK, False, 2),
        ("", 4, False, NEAR_BK),
        ("加载：跨中冲击，多档冲击速度", 13, False, NEAR_BK, False, 4),
        ("", 4, False, NEAR_BK),
        ("对比：已有数值/试验结果", 13, True, NAVY, False, 4),
        ("裂纹路径  ·  扩展速度时程  ·  界面裂纹长度", 13, False, NEAR_BK, False, 2),
        ("", 4, False, NEAR_BK),
        ("评价指标", 13, True, NAVY, False, 4),
        ("裂纹路径偏转/穿越界面行为", 13, False, NEAR_BK, False, 2),
        ("扩展速度v-t曲线  ·  界面裂纹长度演化", 13, False, NEAR_BK, False, 2),
    ], l=Inches(6.7), t=Inches(1.05), w=Inches(6.2), h=Inches(6.2))


def p18_roadmap(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "技术路线图")
    add_rect(sl, Inches(0.4), Inches(1.1), Inches(12.5), Inches(6.05),
             fill_rgb=LT_GRAY, line_rgb=NAVY, line_pt=1.5)
    add_tb(sl, "\u3010 请在此处插入：图4_基于上传版_修正版.svg（或导出为PNG后插入）\u3011",
           l=Inches(0.5), t=Inches(1.2), w=Inches(12.3), h=Inches(0.45),
           size=13, bold=True, color=NAVY, align=PP_ALIGN.CENTER)
    add_lines(sl, [
        ("研究目标：显式动力学FEM-DEM共生耦合方法及验证研究", 13, True, NAVY),
        ("", 4, False, NEAR_BK),
        ("                    \u2193", 14, True, BLUE),
        ("MultiFracS共生耦合框架", 13, False, NEAR_BK),
        ("                    \u2193", 14, True, BLUE),
        ("方法构建：预分区局部共生模型  +  InterfaceBond界面机制", 13, False, NEAR_BK),
        ("                    \u2193", 14, True, BLUE),
        ("方法实现：程序实现  +  功能测试", 13, False, NEAR_BK),
        ("                    \u2193", 14, True, BLUE),
        ("算例验证：悬臂梁  /  拉伸杆  /  巴西劈裂  /  Mode I裂纹板", 13, True, ORANGE),
        ("            （全域共生参照模型用于计算效能对比）", 12, False, GRAY),
        ("                    \u2193", 14, True, BLUE),
        ("综合评价：力学正确性  ·  稳定性  ·  计算效能", 13, False, NEAR_BK),
        ("                    \u2193", 14, True, BLUE),
        ("总结：适用条件与评价指标归纳", 13, False, NEAR_BK),
    ], l=Inches(1.0), t=Inches(1.72), w=Inches(11.3), h=Inches(5.2),
       align=PP_ALIGN.CENTER)


def p19_feasibility(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "可行性分析：四个维度")
    quads = [
        ("(1) 理论可行性", BLUE,
         "• FEM-DEM耦合 · InterfaceBond · 显式动力学\n  均有系统文献理论支撑\n"
         "• 预分区建模·界面力-位移协调\n  理论路线与§3.2分析框架完全一致"),
        ("(2) 平台与代码可行性", BLUE,
         "• MultiFracS平台已具备：\n  FEM · DEM · 相互作用计算模块\n"
         "• 共生耦合基础实现已有基础\n• InterfaceBond模块已具备开发条件"),
        ("(3) 算例与算力可行性", NAVY,
         "• 4类验证算例均为断裂力学常用基准\n• 几何规模适中，可按研究方案分步实施\n"
         "• 全域共生参照模型用于效能对比\n• 现有算力满足硕士研究周期需求"),
        ("(4) 个人工作基础", NAVY,
         "• 已系统阅读FEM-DEM耦合相关文献\n• 已参与MultiFracS平台测试与InterfaceBond检验\n"
         "• 掌握Gmsh · Abaqus · Paraview · MATLAB\n• 导师团队长期从事MultiFracS研发"),
    ]
    qw = Inches(5.9)
    qh = Inches(2.55)
    qg = Inches(0.2)
    qxs = [Inches(0.4), Inches(0.4) + qw + qg]
    qys = [Inches(1.1), Inches(1.1) + qh + qg]
    for idx, (qt, qc, qcont) in enumerate(quads):
        row, col = idx // 2, idx % 2
        x, y = qxs[col], qys[row]
        add_rect(sl, x, y, qw, qh,
                 fill_rgb=LT_BLUE if row == 0 else LT_GRAY,
                 line_rgb=qc, line_pt=1.5)
        add_rect(sl, x, y, qw, Inches(0.44), fill_rgb=qc)
        add_tb(sl, qt, l=x + Inches(0.1), t=y,
               w=qw - Inches(0.2), h=Inches(0.44),
               size=14, bold=True, color=WHITE)
        add_tb(sl, qcont, l=x + Inches(0.15), t=y + Inches(0.5),
               w=qw - Inches(0.3), h=qh - Inches(0.62), size=12, color=NEAR_BK)


def p21_innovation(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "三大创新点")
    inno = [
        ("创新点①", "方法创新",
         "三维显式动力学框架下\n预分区局部FEM-DEM\n共生耦合方法",
         "• 颗粒布置与接触检索\n  限定在预先指定的潜在破裂区\n"
         "• 远场保持纯FEM连续描述\n• 减少全域共生模型中的\n  冗余接触计算\n"
         "• 建立局部共生与全域共生\n  统一评价体系",
         BLUE),
        ("创新点②", "机制研究",
         "InterfaceBond异质子域\n界面协调机制",
         "• 研究显式动力学条件下\n  法向/切向弹簧约束的\n  力–位移传递规律\n"
         "• 分析界面区域波传播畸变\n  附加力效应（Ghost力）\n"
         "• 时间积分稳定性问题对\n  界面协调性能的影响",
         NAVY),
        ("创新点③", "验证评价框架",
         "面向显式动力学共生耦合\n方法的多层次验证与\n评价框架",
         "• 建立连续响应·界面协调\n  与断裂行为的统一\n  量化指标体系\n"
         "• 实现局部共生 vs 纯FEM\n  vs 全域共生\n  递进式系统对标评估",
         GREEN),
    ]
    iw = Inches(3.85)
    ih = Inches(5.55)
    ig = Inches(0.2)
    iy = Inches(1.1)
    for i, (badge, cat, subtitle3, cont, ic) in enumerate(inno):
        ix = Inches(0.4) + i * (iw + ig)
        add_rect(sl, ix, iy, iw, ih, fill_rgb=WHITE, line_rgb=ic, line_pt=2)
        add_rect(sl, ix, iy, iw, Inches(0.42), fill_rgb=ic)
        add_tb(sl, badge, l=ix, t=iy, w=iw, h=Inches(0.42),
               size=13, bold=True, color=WHITE, align=PP_ALIGN.CENTER)
        add_rect(sl, ix, iy + Inches(0.42), iw, Inches(0.28), fill_rgb=LT_GRAY)
        add_tb(sl, cat, l=ix, t=iy + Inches(0.42),
               w=iw, h=Inches(0.28), size=12, color=ic, align=PP_ALIGN.CENTER)
        add_rect(sl, ix, iy + Inches(0.7), iw, Inches(0.88),
                 fill_rgb=LT_BLUE if i < 2 else RGBColor(0xE8, 0xF5, 0xED))
        add_tb(sl, subtitle3, l=ix + Inches(0.1), t=iy + Inches(0.72),
               w=iw - Inches(0.2), h=Inches(0.86),
               size=13, bold=True, color=ic, align=PP_ALIGN.CENTER)
        add_tb(sl, cont, l=ix + Inches(0.15), t=iy + Inches(1.65),
               w=iw - Inches(0.3), h=ih - Inches(1.8), size=12, color=NEAR_BK)


def p23_foundation(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    title_bar(sl, "研究基础与工作计划")
    # 左侧研究基础
    add_rect(sl, Inches(0.4), Inches(1.1), Inches(4.5), Inches(6.15),
             fill_rgb=LT_GRAY, line_rgb=NAVY, line_pt=1)
    add_rect(sl, Inches(0.4), Inches(1.1), Inches(4.5), Inches(0.42), fill_rgb=NAVY)
    add_tb(sl, "已有研究基础", l=Inches(0.5), t=Inches(1.1),
           w=Inches(4.3), h=Inches(0.42), size=14, bold=True, color=WHITE)
    add_lines(sl, [
        ("\u25a0 理论基础", 13, True, NAVY, False, 4),
        ("系统阅读FEM-DEM耦合·显式动力学", 12, False, NEAR_BK, False, 2),
        ("相关文献，方法路线认识清晰", 12, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("\u25a0 平台基础", 13, True, NAVY, False, 4),
        ("参与MultiFracS共生耦合模块测试", 12, False, NEAR_BK, False, 2),
        ("InterfaceBond机制检验工作经验", 12, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("\u25a0 数值工具能力", 13, True, NAVY, False, 4),
        ("Gmsh · Abaqus 建模", 12, False, NEAR_BK, False, 2),
        ("Paraview 后处理", 12, False, NEAR_BK),
        ("MATLAB 数据分析", 12, False, NEAR_BK),
        ("", 4, False, NEAR_BK),
        ("\u25a0 指导条件", 13, True, NAVY, False, 4),
        ("课题组长期从事MultiFracS研发", 12, False, NEAR_BK, False, 2),
        ("导师全程方法实现与算例分析指导", 12, False, NEAR_BK),
    ], l=Inches(0.55), t=Inches(1.6), w=Inches(4.2), h=Inches(5.5))

    # 右侧甘特图
    add_rect(sl, Inches(5.2), Inches(1.1), Inches(7.7), Inches(6.15),
             fill_rgb=WHITE, line_rgb=NAVY, line_pt=1)
    add_rect(sl, Inches(5.2), Inches(1.1), Inches(7.7), Inches(0.42), fill_rgb=NAVY)
    add_tb(sl, "学位论文工作计划（时间轴）",
           l=Inches(5.3), t=Inches(1.1), w=Inches(7.5), h=Inches(0.42),
           size=14, bold=True, color=WHITE)

    gantt = [
        ("文献阅读\n平台学习",     BLUE,                           0.0,    0.625),
        ("开题报告",              ORANGE,                         0.625,  0.031),
        ("InterfaceBond\n+拉伸杆", NAVY,                          0.656,  0.078),
        ("巴西劈裂\nMode I",      RGBColor(0x2E, 0x8B, 0x57),    0.734,  0.063),
        ("三维算例\n效能对比",    RGBColor(0x6A, 0x1F, 0x6E),    0.797,  0.063),
        ("写作 · 定稿",           RGBColor(0x2E, 0x6D, 0xA4),    0.860,  0.094),
        ("答辩",                  ORANGE,                         0.953,  0.047),
    ]
    label_w = Inches(1.55)
    bar_l   = Inches(5.2) + label_w
    bar_w2  = Inches(7.7) - label_w - Inches(0.15)
    ctop    = Inches(1.6)
    per_row = Inches(0.78)

    # 时间刻度标签（均匀分布近似）
    tick_data = [("24.09", 0.0), ("25.07", 0.625), ("26.06", 0.656),
                 ("26.09", 0.734), ("27.01", 0.860), ("27.06", 1.0)]
    for tk, tf in tick_data:
        tx = bar_l + tf * bar_w2
        add_tb(sl, tk, l=tx - Inches(0.25), t=ctop - Inches(0.35),
               w=Inches(0.5), h=Inches(0.3), size=9, color=GRAY, align=PP_ALIGN.CENTER)

    for i, (label, color, rel_s, rel_w) in enumerate(gantt):
        ry = ctop + i * per_row
        add_tb(sl, label, l=Inches(5.25), t=ry + Inches(0.08),
               w=label_w - Inches(0.1), h=per_row - Inches(0.12), size=10, color=NEAR_BK)
        bx2 = bar_l + rel_s * bar_w2
        bw3 = rel_w * bar_w2
        bh3 = per_row * 0.58
        by3 = ry + per_row * 0.21
        if bw3 > Inches(0.05):
            add_rect(sl, bx2, by3, bw3, bh3, fill_rgb=color)
        if i < len(gantt) - 1:
            add_rect(sl, Inches(5.2), ry + per_row - Pt(0.5),
                     Inches(7.7), Pt(0.5), fill_rgb=LT_GRAY)


def p24_end(prs, blank):
    sl = prs.slides.add_slide(blank)
    set_bg(sl, WHITE)
    add_rect(sl, 0, 0, W, Inches(0.42), fill_rgb=NAVY)
    add_rect(sl, 0, H - Inches(0.42), W, Inches(0.42), fill_rgb=NAVY)
    add_tb(sl, "感谢各位老师聆听",
           l=Inches(1.0), t=Inches(1.8), w=Inches(11.3), h=Inches(1.2),
           size=42, bold=True, color=NAVY, align=PP_ALIGN.CENTER)
    add_tb(sl, "恳请批评指正",
           l=Inches(1.0), t=Inches(3.1), w=Inches(11.3), h=Inches(0.8),
           size=28, color=BLUE, align=PP_ALIGN.CENTER)
    add_rect(sl, Inches(4.2), Inches(4.05), Inches(5.0), Pt(2), fill_rgb=ORANGE)
    add_tb(sl, "论文题目",
           l=Inches(1.0), t=Inches(4.2), w=Inches(11.3), h=Inches(0.35),
           size=13, bold=True, color=GRAY, align=PP_ALIGN.CENTER)
    add_tb(sl, "显式动力学有限元-离散元共生耦合方法及验证研究",
           l=Inches(1.0), t=Inches(4.6), w=Inches(11.3), h=Inches(0.5),
           size=17, bold=True, color=NAVY, align=PP_ALIGN.CENTER)
    add_tb(sl, "研究生：王  可          2026年6月",
           l=Inches(1.0), t=Inches(5.2), w=Inches(11.3), h=Inches(0.4),
           size=14, color=GRAY, align=PP_ALIGN.CENTER)


# ===== 主函数 =====

def make_ppt():
    prs = Presentation()
    prs.slide_width  = W
    prs.slide_height = H
    blank = prs.slide_layouts[6]

    p01_cover(prs, blank)           # P1  封面
    p02_toc(prs, blank)             # P2  目录
    sl = prs.slides.add_slide(blank)
    section_page(sl, "01", "一、选题依据", "Why this topic?")   # P3
    p04_background(prs, blank)      # P4  研究背景
    p05_methods(prs, blank)         # P5  方法对比
    p06_entry(prs, blank)           # P6  研究切入点
    sl = prs.slides.add_slide(blank)
    section_page(sl, "02", "二、研究内容与目标", "What & How?")  # P7
    p08_model(prs, blank)           # P8  研究对象
    p09_content(prs, blank)         # P9  研究内容
    p10_goals(prs, blank)           # P10 研究目标
    sl = prs.slides.add_slide(blank)
    section_page(sl, "03", "三、研究方案及可行性", "How to do it?")  # P11
    p12_interface(prs, blank)       # P12 InterfaceBond
    p13_explicit(prs, blank)        # P13 显式动力学
    p14_validation(prs, blank)      # P14 验证体系
    p15_beam(prs, blank)            # P15 悬臂梁
    p16_rod(prs, blank)             # P16 拉伸杆
    p17_fracture(prs, blank)        # P17 断裂算例
    p18_roadmap(prs, blank)         # P18 技术路线图
    p19_feasibility(prs, blank)     # P19 可行性
    sl = prs.slides.add_slide(blank)
    section_page(sl, "04", "四、创新点", "What is new?")  # P20
    p21_innovation(prs, blank)      # P21 创新点
    sl = prs.slides.add_slide(blank)
    section_page(sl, "05", "五、研究基础与工作计划", "Foundation & Timeline")  # P22
    p23_foundation(prs, blank)      # P23 基础+计划
    p24_end(prs, blank)             # P24 致谢

    out = r"d:\WK\开题\开题汇报PPT_王可.pptx"
    prs.save(out)
    print(f"OK  ->  {out}")
    print(f"共 {len(prs.slides)} 页")


if __name__ == "__main__":
    make_ppt()
