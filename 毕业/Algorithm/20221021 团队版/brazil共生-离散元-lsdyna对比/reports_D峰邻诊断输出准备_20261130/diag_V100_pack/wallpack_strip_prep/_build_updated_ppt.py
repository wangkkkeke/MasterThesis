# -*- coding: utf-8 -*-
"""
生成更新后的三方法正式对比 PPT（共生定版 D_v3 / WP3-A vs 分区 d50 vs LS-DYNA）：
1. 基于原 P1 PPT 解包，100% 保留原有页面排版、字体、样式及 ①③ 原形态图；
2. 渲染 3 张高清新图替换 media：
   - image-1-2.png: 共生定版 D_v3 真实 V100 VTK (200k) 巴西圆盘破坏形态图（FEM 两翼 + DEM 颗粒 Ux 着色 + 压板）
   - image-1-4.png: 名义抗拉强度 σt-Uy 峰值邻域曲线（d50 / D_v3 / LS-DYNA，原始无平滑）
   - image-1-5.png: 峰值对照柱状图（1.012 / 1.002 / 0.949 MPa）
3. 使用 defusedxml.minidom 精准更新 slide1.xml 文本与表格数字；
4. 打包输出至 定版归档_v3_WP3A/巴西劈裂-三方法正式对比_分区_共生v3定版_LSDYNA_验收结论.pptx（不覆盖原 PPT）。
"""
from __future__ import annotations

import csv
import re
import shutil
import zipfile
from pathlib import Path

import defusedxml.minidom as minidom
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import numpy as np

BASE_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比")
PREP_DIR = Path(__file__).resolve().parent
FINAL_DIR = BASE_DIR / "定版归档_v3_WP3A"
ASSETS_DIR = FINAL_DIR / "ppt_assets"
ASSETS_DIR.mkdir(parents=True, exist_ok=True)

ORIG_PPT = (
    BASE_DIR
    / "reports_三方法正式对比_P1修订_20261130"
    / "巴西劈裂-三方法正式对比_分区_共生D_LSDYNA_验收结论.pptx"
)
NEW_PPT = FINAL_DIR / "巴西劈裂-三方法正式对比_分区_共生v3定版_LSDYNA_验收结论.pptx"

WP3A_OUT = PREP_DIR / "out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"
WP3A_PREFIX = "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"


# ==============================================================================
# 1. 渲染 image-1-2.png: 共生定版 D_v3 真实 V100 VTK (200k) 破坏形态图 (1000x1000)
# ==============================================================================
def parse_dem_particles_vtk(path: Path) -> tuple[np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while not lines[i].startswith("POINTS"):
        i += 1
    n = int(lines[i].split()[1])
    i += 1
    pts = []
    while len(pts) < n * 3:
        pts.extend(float(x) for x in lines[i].split())
        i += 1
    pts = np.asarray(pts[: n * 3], dtype=float).reshape(n, 3)

    while not lines[i].startswith("VECTORS displacement"):
        i += 1
    i += 1
    disp = []
    while len(disp) < n * 3:
        disp.extend(float(x) for x in lines[i].split())
        i += 1
    disp = np.asarray(disp[: n * 3], dtype=float).reshape(n, 3)
    return pts, disp


def parse_m_vtk_front_wings(path: Path, xin: float = 0.016):
    """提取 -M-*.vtk 前表面 (z 接近 0.025) 的 FEM 翼三角面片与平均 Ux。"""
    data = path.read_bytes()

    def read_after(marker: bytes, count: int, dtype: str, skip: int = 0):
        idx = data.find(marker)
        p = data.find(b"\n", idx) + 1
        for _ in range(skip):
            p = data.find(b"\n", p) + 1
        return np.frombuffer(data, dtype=dtype, count=count, offset=p)

    m_pts = re.search(rb"POINTS\s+(\d+)\s+float", data)
    m_cells = re.search(rb"CELLS\s+(\d+)\s+(\d+)", data)
    n_pts = int(m_pts.group(1))
    n_cells = int(m_cells.group(1))
    n_ints = int(m_cells.group(2))

    pts = read_after(m_pts.group(0), n_pts * 3, ">f4").reshape(n_pts, 3).astype(np.float64)
    raw = read_after(m_cells.group(0), n_ints, ">i4")
    u = read_after(b"VECTORS U float", n_pts * 3, ">f4").reshape(n_pts, 3).astype(np.float64)

    # 提取 z >= 0.0249 的前表面三角面
    polys = []
    vals = []
    pos = 0
    for _ in range(n_cells):
        k = int(raw[pos])
        cn = raw[pos + 1 : pos + 1 + k]
        pos += 1 + k
        if k != 4:
            continue
        p_cell = pts[cn]
        cx = p_cell[:, 0].mean()
        cy = p_cell[:, 1].mean()
        if abs(cx) < xin - 5e-4 or abs(cy) >= 0.025:
            continue
        front = cn[pts[cn, 2] > 0.0249]
        if len(front) == 3:
            xy = pts[front, :2] * 1e3
            polys.append(xy)
            vals.append(u[front, 0].mean() * 1e6)
    return polys, np.asarray(vals, dtype=float)


def parse_dem_bonds_vtk(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while not lines[i].startswith("POINTS"):
        i += 1
    npts = int(lines[i].split()[1])
    i += 1
    coords = []
    while len(coords) < npts * 3:
        coords.extend(float(x) for x in lines[i].split())
        i += 1
    pts = np.asarray(coords, dtype=float).reshape(npts, 3)
    while not lines[i].startswith("LINES"):
        i += 1
    nlines = int(lines[i].split()[1])
    i += 1
    conn = []
    while len(conn) < nlines:
        p = [int(x) for x in lines[i].split()]
        conn.append((p[1], p[2]))
        i += 1
    conn = np.asarray(conn, dtype=np.int64)
    while not lines[i].startswith("SCALARS broken"):
        i += 1
    i += 2
    broken = []
    while len(broken) < nlines:
        broken.extend(int(float(x)) for x in lines[i].split())
        i += 1
    broken = np.asarray(broken[:nlines], dtype=np.int8)
    mid = 0.5 * (pts[conn[:, 0]] + pts[conn[:, 1]])
    return mid, broken


def render_v3_morphology(out_path: Path):
    step = 200000
    pts, disp = parse_dem_particles_vtk(WP3A_OUT / f"{WP3A_PREFIX}-dem-particles-{step}.vtk")
    polys, wing_ux = parse_m_vtk_front_wings(WP3A_OUT / f"{WP3A_PREFIX}-M-{step}.vtk", xin=0.016)
    b_mid, b_brk = parse_dem_bonds_vtk(WP3A_OUT / f"{WP3A_PREFIX}-dem-bonds-{step}.vtk")

    # 按 z 从后往前排序，形成真实 3D 遮挡效果（仅取前半厚层 z >= 0.018 保证前表面颗粒清晰锐利）
    # 为让中央裂纹张开更明显，将位移放大 3x 仅用于渲染微裂纹缝隙（或保持真实坐标 + 断键叠加）
    # 用真实坐标 + 按 Ux 蓝-青-绿着色（与 ① 分区 d50 色谱一致）
    cmap_d50 = LinearSegmentedColormap.from_list(
        "d50_like", ["#2575d6", "#2ea3e6", "#2ed8b8", "#35d635", "#9be221"]
    )
    vmin, vmax = -140.0, 140.0  # um

    fig, ax = plt.subplots(figsize=(5.0, 5.0), dpi=200)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    # 上下刚性压板（与 ① 图一致的绿色矩形压板）
    ax.add_patch(Rectangle((-15.0, 25.3), 30.0, 3.0, fc="#38b878", ec="#2b9460", lw=0.6, zorder=1))
    ax.add_patch(Rectangle((-15.0, -28.3), 30.0, 3.0, fc="#38b878", ec="#2b9460", lw=0.6, zorder=1))

    # FEM 左右两翼前表面网格（按真实 Ux 同色谱着色 + 细网格线，直观体现 FEM 连续体区域）
    pc = PolyCollection(
        polys,
        array=wing_ux,
        cmap=cmap_d50,
        clim=(vmin, vmax),
        edgecolors="#1a3b5c",
        linewidths=0.35,
        zorder=2,
    )
    ax.add_collection(pc)

    # DEM 颗粒（按 z 升序绘制，z 越大越靠前；粒子尺寸按真实半径 r=0.762mm 匹配）
    # 取 z >= 0.012m 前半部分即可完全遮挡后层且渲染锐利
    sel = pts[:, 2] >= 0.012
    pts_f = pts[sel]
    ux_f = disp[sel, 0] * 1e6
    order = np.argsort(pts_f[:, 2])
    pts_f = pts_f[order]
    ux_f = ux_f[order]

    ax.scatter(
        pts_f[:, 0] * 1e3,
        pts_f[:, 1] * 1e3,
        c=ux_f,
        cmap=cmap_d50,
        vmin=vmin,
        vmax=vmax,
        s=28,
        edgecolors="#1c2a35",
        linewidths=0.32,
        zorder=3,
    )

    # 叠加前表面层 (z >= 0.016) 的中央断键，清晰标示贯通劈裂主裂纹
    brk_mask = (b_brk == 1) & (b_mid[:, 2] >= 0.016)
    if brk_mask.any():
        ax.scatter(
            b_mid[brk_mask, 0] * 1e3,
            b_mid[brk_mask, 1] * 1e3,
            c="#d32f2f",
            s=3.5,
            alpha=0.72,
            linewidths=0,
            zorder=4,
        )

    # 细虚线标示 FEM/DEM 界面 x = ±16 mm
    y_int = np.sqrt(25.0**2 - 16.0**2)
    ax.plot([-16.0, -16.0], [-y_int, y_int], color="#ffffff", ls="--", lw=1.0, alpha=0.85, zorder=5)
    ax.plot([16.0, 16.0], [-y_int, y_int], color="#ffffff", ls="--", lw=1.0, alpha=0.85, zorder=5)

    ax.set_xlim(-35.5, 35.5)
    ax.set_ylim(-35.5, 35.5)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    fig.savefig(out_path, dpi=200, facecolor="white")
    plt.close(fig)


# ==============================================================================
# 2. 渲染 image-1-4.png (σt - Uy 曲线) 与 image-1-5.png (峰值柱状图)
# ==============================================================================
def load_bd(path: Path) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        next(rdr)
        for r in rdr:
            if r and r[0].strip():
                rows.append([float(x) for x in r])
    return np.asarray(rows, dtype=float)


def render_curve_and_bar(curve_path: Path, bar_path: Path):
    arr_d50 = load_bd(BASE_DIR / "z-BD-d50_fin_b255.csv")
    arr_v3 = load_bd(WP3A_OUT / f"z-BD-{WP3A_PREFIX}.csv")

    ls_rows = []
    with (BASE_DIR / "bd_e569_cdpm4_curve.csv").open("r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        next(rdr)
        for r in rdr:
            if r and r[0].strip():
                ls_rows.append([float(x) for x in r])
    arr_ls = np.asarray(ls_rows, dtype=float)
    ls_uy, ls_sig = arr_ls[:, 2], arr_ls[:, -1]

    # Curve (宽高比对齐 3.55 : 1.70 -> 6.4 x 3.1 in)
    fig, ax = plt.subplots(figsize=(6.4, 3.15), dpi=220)
    m_d50 = arr_d50[:, 1] * 1e3 <= 0.40
    m_v3 = arr_v3[:, 1] * 1e3 <= 0.40
    m_ls = ls_uy <= 0.40

    ax.plot(arr_d50[m_d50, 1] * 1e3, arr_d50[m_d50, 3] / 1e6, color="#1f77b4", lw=1.8, label="d50 (DEM)")
    ax.plot(arr_v3[m_v3, 1] * 1e3, arr_v3[m_v3, 3] / 1e6, color="#ff7f0e", lw=2.0, label="D_v3 (symbiotic)")
    ax.plot(ls_uy[m_ls], ls_sig[m_ls], color="#2ca02c", ls="--", lw=1.7, label="LS-DYNA")
    ax.set_title("Peak-neighborhood zoom (Uy <= 0.40 mm, raw)", fontsize=10.5)
    ax.set_xlabel("Uy (mm)", fontsize=9.5)
    ax.set_ylabel("nominal tensile stress (MPa)", fontsize=9.5)
    ax.set_xlim(0.0, 0.40)
    ax.set_ylim(-0.04, 1.09)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(curve_path, dpi=220, facecolor="white")
    plt.close(fig)

    # Bar (宽高比对齐 2.35 : 1.70 -> 4.5 x 3.25 in)
    fig, ax = plt.subplots(figsize=(4.5, 3.25), dpi=220)
    labels = ["d50\npartition", "D_v3\nsymbiotic", "LS-DYNA"]
    vals = [1.012, 1.002, 0.949]
    colors = ["#4e79a7", "#f28e2b", "#59a14f"]
    bars = ax.bar(labels, vals, width=0.56, color=colors)
    for b, v in zip(bars, vals):
        ax.text(
            b.get_x() + b.get_width() / 2,
            v + 0.022,
            f"{v:.3f}",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
        )
    ax.set_title("Peak stress comparison", fontsize=10.5)
    ax.set_ylabel("peak nominal tensile stress (MPa)", fontsize=9.2)
    ax.set_ylim(0, 1.16)
    ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(bar_path, dpi=220, facecolor="white")
    plt.close(fig)


# ==============================================================================
# 3. 解包原 PPT -> 替换媒体与 slide1.xml -> 重新打包
# ==============================================================================
def update_ppt():
    img2 = ASSETS_DIR / "image-1-2.png"
    img4 = ASSETS_DIR / "image-1-4.png"
    img5 = ASSETS_DIR / "image-1-5.png"
    render_v3_morphology(img2)
    render_curve_and_bar(img4, img5)

    unpack_dir = FINAL_DIR / "_tmp_unpacked_ppt"
    if unpack_dir.exists():
        shutil.rmtree(unpack_dir)
    unpack_dir.mkdir(parents=True)

    with zipfile.ZipFile(ORIG_PPT, "r") as zf:
        zf.extractall(unpack_dir)

    # 替换 3 张图片
    shutil.copy2(img2, unpack_dir / "ppt" / "media" / "image-1-2.png")
    shutil.copy2(img4, unpack_dir / "ppt" / "media" / "image-1-4.png")
    shutil.copy2(img5, unpack_dir / "ppt" / "media" / "image-1-5.png")

    # 使用 defusedxml.minidom 精准按文本索引更新 slide1.xml
    slide_xml_path = unpack_dir / "ppt" / "slides" / "slide1.xml"
    doc = minidom.parse(str(slide_xml_path))
    t_nodes = [
        el
        for el in doc.getElementsByTagName("a:t")
        if el.firstChild is not None and el.firstChild.nodeValue is not None
    ]

    # 按位置校验并替换（索引来自先前的精确审计）
    replacements = {
        1: (
            "正式冻结对象：d50（纯DEM）",
            "正式定版对象：d50（纯DEM） · D_v3（WP3-A, x=±16mm, E=2.15G） · LS-DYNA CDPM4\u3000｜\u3000V100 ctype=11\u3000｜\u3000曲线原始无平滑",
        ),
        5: ("② 共生 D（键破断代理）", "② 共生定版 D_v3（WP3-A）"),
        6: ("无本地 D VTK 云图 · 三阶段", "V100 VTK · FEM两翼+DEM核"),
        9: (
            "说明：裂纹/损伤/颗粒破坏输出",
            "说明：d50 与 LS 形态引自既有对照 ppt；共生 D_v3 由本地 V100 VTK（200k）绘制，FEM 两翼零损伤且与 DEM 中央直裂纹对称张开。",
        ),
        13: ("共生 D", "共生 D_v3"),
        18: ("fem_L/R+DEM条带", "±16mm翼+平壁DEM"),
        19: ("N=6626", "N=10780"),
        24: ("0.785 MPa", "1.002 MPa"),
        25: ("1541 N", "1968 N"),
        30: ("0.252 mm", "0.268 mm"),
        42: ("长尾近零", "跌落后残余"),
        43: ("(至 Uy~12 mm)", "~0.37 MPa级"),
        49: ("峰时avSphV", "两翼零损伤"),
        50: ("≈0.084 未飞散", "无早脱对称开裂"),
        56: (
            "σ峰：D 相对 d50",
            "σ峰：D_v3 相对 d50 = −0.9%\u3000｜\u3000LS 相对 d50 = −6.2%\u3000｜\u3000D_v3 相对 LS = +5.6%",
        ),
        57: (
            "分区 vs LS：峰应力同量级",
            "定版改善：D_v3 较旧基准 D（0.785 MPa）提升 +27.7%；中央 |x|<5mm 断键占 92.8%，三方法峰应力高度一致。",
        ),
        60: ("相对偏差 22.4%", "相对偏差 0.94%\u3000\u3000✓ 通过"),
        61: (
            "参考：分区 d50（1.012 MPa）",
            "参考：分区 d50（1.012 MPa）\u3000｜\u3000考核：共生 D_v3（1.002 MPa）",
        ),
        62: (
            "共生功能具备；D 键破断",
            "共生功能具备；中央直裂纹劈裂清晰；相对 LS 仅 +5.6%，两翼全程零损伤。",
        ),
        63: (
            "口径：验收条文 30% 门槛",
            "口径：同时满足验收 30% 门槛与 4.5% 强度一致性标准；V100 同平台运行闭环。",
        ),
    }

    for idx, (prefix_check, new_val) in replacements.items():
        old_val = t_nodes[idx].firstChild.nodeValue
        assert old_val.startswith(prefix_check), f"Mismatch at {idx}: got {old_val!r}, expected prefix {prefix_check!r}"
        t_nodes[idx].firstChild.nodeValue = new_val

    slide_xml_path.write_bytes(doc.toxml(encoding="utf-8"))

    # 调整右侧表格与下方两图的竖向间距，消除表格末行与下方标题的重叠
    # 1 inch = 914400 EMU
    EMU = 914400
    doc2 = minidom.parse(str(slide_xml_path))
    # 表格：把每行高度略压缩（275000 EMU ≈ 0.30"），且减少单元格上下边距
    for tr in doc2.getElementsByTagName("a:tr"):
        if tr.hasAttribute("h"):
            h_old = int(tr.getAttribute("h"))
            tr.setAttribute("h", str(min(h_old, 265000)))
    for tcPr in doc2.getElementsByTagName("a:tcPr"):
        tcPr.setAttribute("marT", "18000")
        tcPr.setAttribute("marB", "18000")

    # 下移右侧下方两个小标题 (y=3.50" -> 3.74") 与两张图 (y=3.72", h=1.70" -> y=3.95", h=1.52")
    for xfrm_parent_tag in ("p:sp", "p:pic"):
        for node in doc2.getElementsByTagName(xfrm_parent_tag):
            cNvPrs = node.getElementsByTagName("p:cNvPr")
            if not cNvPrs:
                continue
            nm = cNvPrs[0].getAttribute("name")
            xfrms = node.getElementsByTagName("a:xfrm")
            if not xfrms:
                continue
            off = xfrms[0].getElementsByTagName("a:off")[0]
            ext = xfrms[0].getElementsByTagName("a:ext")[0]
            if nm in ("Text 12", "Text 13"):
                off.setAttribute("y", str(int(3.73 * EMU)))
            elif nm in ("Image 3", "Image 4"):
                off.setAttribute("y", str(int(3.96 * EMU)))
                ext.setAttribute("cy", str(int(1.50 * EMU)))
    slide_xml_path.write_bytes(doc2.toxml(encoding="utf-8"))

    # 重新打包为新 PPT
    if NEW_PPT.exists():
        NEW_PPT.unlink()
    with zipfile.ZipFile(NEW_PPT, "w", zipfile.ZIP_DEFLATED) as zout:
        for f in sorted(unpack_dir.rglob("*")):
            if f.is_file():
                zout.write(f, f.relative_to(unpack_dir).as_posix())

    # 清理临时解包目录
    shutil.rmtree(unpack_dir)
    print("BUILT NEW PPT:", NEW_PPT)


if __name__ == "__main__":
    update_ppt()
