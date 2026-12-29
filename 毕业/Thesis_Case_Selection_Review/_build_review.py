# -*- coding: utf-8 -*-
"""
第一轮候选算例技术审查建库脚本（只读源库，写出 Thesis_Case_Selection_Review/）。
证据标签约定：
  [原文事实] 直接来自 Gemini/Cursor 库字段或 PDF 归档清单
  [数据库提取] 从两套库字段映射、合并、去重得到
  [技术判断] 基于字段证据的方法归类/打分/能力匹配
  [待核实] 缺字段、图中参数、文件名错误、需回查原文
"""
from __future__ import annotations

import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

ROOT = Path(r"D:\WK\毕业\Thesis_Case_Selection_Review")
GEMINI_DIR = Path(r"D:\WK\毕业\算例文献\gemini文献库")
CURSOR_DIR = Path(r"D:\WK\毕业\算例文献\consensus文献库")

NAVY = PatternFill("solid", fgColor="1F4E79")
TEAL = PatternFill("solid", fgColor="0F6E6E")
ORANGE = PatternFill("solid", fgColor="C65911")
THIN = Border(
    left=Side(style="thin", color="D0D5DD"),
    right=Side(style="thin", color="D0D5DD"),
    top=Side(style="thin", color="D0D5DD"),
    bottom=Side(style="thin", color="D0D5DD"),
)


def load_json(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def norm_doi(s):
    if not s:
        return ""
    s = str(s).strip()
    m = re.search(r"10\.\d{4,9}/[^\s\"'<>]+", s, re.I)
    if m:
        return m.group(0).rstrip(".,);]")
    return ""


def norm_title(s):
    if not s:
        return ""
    s = re.sub(r"\s+", " ", str(s).lower())
    s = re.sub(r"[^a-z0-9\u4e00-\u9fff ]+", "", s)
    return s.strip()[:120]


def classify_method(text, source=""):
    """[技术判断] A–G 方法类型。"""
    t = (text or "") + " " + (source or "")
    tl = t.lower()
    # order matters
    if any(k in t for k in ["层次", "RVE", "高斯点", "数值均匀化", "FE²", "嵌入式", "hierarchical"]):
        return "F", "层次嵌入式 FEM-DEM"
    if any(k in t for k in ["自适应重划分", "FE→DEM", "FE-to-DE", "消元转换", "单元转换", "损伤消元", "remeshing", "自适应转换"]):
        return "D", "FEM→DEM 自适应转换"
    if any(k in t for k in ["Ball-Zone", "体积重叠", "重叠域", "bridging", "桥接", "Arlequin", "Volume Overlapping", "BDM", "separate edge", "分离边"]):
        return "B", "重叠域并发耦合"
    if any(k in t for k in ["Lagrange", "拉格朗日乘子", "ghost particle", "虚颗粒", "节点共生", "自由度", "InterfaceBond", "形函数插值", "主从节点"]):
        # edge-to-edge LM without overlap is closer to C or A; treat LM interface as C
        if any(k in t for k in ["重叠", "bridging", "Ball-Zone", "Volume"]):
            return "B", "重叠域并发耦合"
        return "C", "节点/自由度共生耦合"
    if any(k in t for k in ["Wall-Zone", "Zone-Block", "区域分区", "区域边界", "表面分区", "Surface Coupling", "PFC-FLAC", "FDM-DEM", "分区耦合"]):
        return "A", "区域分区界面耦合"
    if any(k in t for k in ["FDEM", "ICZM", "ECZM", "CDEM", "内聚力", "连续-非连续", "Y-Geo", "HOSS", "Munjiza", "CZM-FDEM", "HFDEM"]):
        return "E", "单体 FDEM/CDEM"
    if any(k in t for k in ["Hertz", "热传导", "热-力", "CFD", "手册", "基准", "Calibration", "标定"]):
        return "G", "其他相关方法"
    return "G", "其他相关方法"


def chapter_hint(name, phys, method_code, has_anal, has_exp, dim):
    """[技术判断] 粗分第四/五章审查方向。"""
    blob = f"{name} {phys}".lower()
    ch4_kw = ["wave", "波", "悬臂", "cantilever", "拉伸界面", "tension", "弯曲", "bending", "settlement", "沉降", "hertz", "摩擦滑移", "elastic", "弹性"]
    ch5_kw = ["巴西", "brazil", "三点", "bending", "sendb", "kalthoff", "断裂", "fracture", "crack", "ucs", "bts", "滚刀", "cutting", "blast", "剪切带", "dog-bone", "哑铃", "缺口"]
    score4 = sum(1 for k in ch4_kw if k in blob)
    score5 = sum(1 for k in ch5_kw if k in blob)
    if method_code == "F":
        return "方法对比/非直接验证"
    if method_code == "E" and score5:
        return "第五章参考（单体FDEM）"
    if method_code in ("A", "B", "C") and (has_anal or "波" in blob or "悬臂" in blob or "elastic" in blob):
        if score5 and not has_anal:
            return "第五章候选"
        return "第四章候选"
    if score5 or has_exp:
        return "第五章候选"
    if score4 or has_anal:
        return "第四章候选"
    return "待分类"


def difficulty(info, text):
    t = f"{info} {text}".lower()
    if "低" in t or "low" in t or "★☆☆" in t:
        return "低"
    if "高" in t or "high" in t or "★★★" in t:
        return "高"
    if "中" in t or "medium" in t:
        return "中"
    return "待核实"


def mark(v, default="待核实"):
    if v is None or str(v).strip() == "":
        return default
    return str(v).strip()


def style_header(ws, headers, fill):
    ws.append(headers)
    for i, h in enumerate(headers, 1):
        cell = ws.cell(1, i, h)
        cell.font = Font(name="Arial", bold=True, color="FFFFFF", size=9)
        cell.fill = fill
        cell.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}1"
    ws.row_dimensions[1].height = 36


def style_body(ws, widths):
    for r in range(2, ws.max_row + 1):
        ws.row_dimensions[r].height = 48
        for c in range(1, ws.max_column + 1):
            cell = ws.cell(r, c)
            cell.font = Font(name="Arial", size=8)
            cell.alignment = Alignment(wrap_text=True, vertical="top")
            cell.border = THIN
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    ws.auto_filter.ref = f"A1:{get_column_letter(ws.max_column)}{ws.max_row}"
    ws.page_setup.orientation = "landscape"
    ws.page_setup.paperSize = ws.PAPERSIZE_A3
    ws.page_setup.fitToPage = True
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.print_title_rows = "1:1"


def score_case(row):
    """
    硬性筛选后打分。[技术判断] 每项给出证据字符串。
    权重：共生相关25 / 验证可靠20 / 三维15 / 参数完整15 / 可实现15 / 论文价值10
    """
    evidence = {}
    # hard filter flags
    hard_fail = []
    method = row["method_code"]
    if row["name"] in (None, "") or row["name"] == "待核实":
        hard_fail.append("无算例名")
    # symbiotic relevance
    if method in ("A", "B", "C"):
        s_rel = 22 if row["fem_dem_interact"] not in ("否", "无", "待核实", "") else 18
        if "双向" in str(row.get("coupling_mech", "")) or row["fem_dem_interact"] in ("是", "有", "Yes", "true", "TRUE"):
            s_rel = 25
        evidence["共生耦合相关性"] = f"{s_rel}/25；方法={method}；FEM-DEM交互={row['fem_dem_interact']} [技术判断+数据库提取]"
    elif method == "D":
        s_rel = 14
        evidence["共生耦合相关性"] = f"{s_rel}/25；自适应转换可对标破坏演化，但非预分区共生 [技术判断]"
    elif method == "E":
        s_rel = 8
        evidence["共生耦合相关性"] = f"{s_rel}/25；单体FDEM/CDEM，无异构颗粒-连续体界面 [技术判断]"
    elif method == "F":
        s_rel = 6
        evidence["共生耦合相关性"] = f"{s_rel}/25；层次嵌入传递应变/应力，非界面力 [技术判断]"
    else:
        s_rel = 10
        evidence["共生耦合相关性"] = f"{s_rel}/25；其他/接触基准 [技术判断]"

    # validation reliability
    has_a = str(row["has_analytical"]).lower() not in ("", "待核实", "无", "no", "false", "否")
    has_e = str(row["has_experiment"]).lower() not in ("", "待核实", "无", "no", "false", "否")
    err = row["error_metric"]
    has_err = err not in ("", "待核实", "无")
    if has_a and has_err:
        s_val = 20
    elif has_a or (has_e and has_err):
        s_val = 16
    elif has_e or has_err:
        s_val = 12
    else:
        s_val = 6
    evidence["验证可靠性"] = f"{s_val}/20；解析={has_a}；实验={has_e}；误差字段={has_err} [数据库提取]"

    # 3D
    dim = str(row["dim"]).upper()
    if "3D" in dim or "三维" in dim:
        s_3d = 15
    elif "准二维" in dim or "2.5" in dim:
        s_3d = 8
    elif "2D" in dim or "二维" in dim or "1D" in dim or "一维" in dim:
        s_3d = 5
    else:
        s_3d = 3
    evidence["三维适用性"] = f"{s_3d}/15；维度={row['dim']} [数据库提取]"

    # parameter completeness
    miss = sum(
        1
        for k in [
            "geometry",
            "material",
            "micro_contact",
            "bc",
            "loading",
            "coupling_mech",
        ]
        if row[k] in ("待核实", "", "见原文", None)
    )
    if miss == 0 and row["info_completeness"] in ("高", "High", "HIGH"):
        s_par = 15
    elif miss <= 2:
        s_par = 11
    elif miss <= 4:
        s_par = 7
    else:
        s_par = 3
    evidence["参数完整性"] = f"{s_par}/15；关键字段缺失数={miss}；完整度标={row['info_completeness']} [数据库提取]"

    # MultiFracS/Prototype realizability
    # [技术判断] based on frozen architecture: Prototype strip/partition symbiotic, BPM, explicit; MultiFracS=reference FDEM
    realiz = row["realizability"]
    s_imp = {"高": 15, "中": 10, "低": 4, "待核实": 6}.get(realiz, 6)
    evidence["可实现性"] = f"{s_imp}/15；评定={realiz}；依据={row['realizability_note']} [技术判断]"

    # thesis value
    ch = row["chapter_hint"]
    if "第四章候选" in ch or "第五章候选" in ch:
        s_th = 10 if method in ("A", "B", "C", "D") else 7
    elif "参考" in ch:
        s_th = 5
    else:
        s_th = 3
    evidence["论文研究价值"] = f"{s_th}/10；章节提示={ch} [技术判断]"

    total = s_rel + s_val + s_3d + s_par + s_imp + s_th
    return total, {
        "共生耦合相关性": s_rel,
        "验证可靠性": s_val,
        "三维适用性": s_3d,
        "参数完整性": s_par,
        "可实现性": s_imp,
        "论文研究价值": s_th,
    }, evidence, hard_fail


def assess_realizability(method_code, name, phys, dim, fem_dem):
    """
    [技术判断] 对照 MasterThesis README / 验证算例选取依据 / Architecture：
    Prototype：预分区条带共生、BPM、力回传 FEM、显式；巴西条带已通过。
    MultiFracS：单体 FDEM 参考，非当前运行依赖。
    """
    blob = f"{name} {phys}".lower()
    # not matching current symbiotic thesis if pure FDEM / hierarchical / fluid
    if method_code == "F":
        return "低", "层次RVE非Prototype目标架构"
    if method_code == "E":
        if any(k in blob for k in ["巴西", "brazil", "三点", "ucs", "bts", "kalthoff"]):
            return "中", "单体FDEM可作路径/曲线对照，不能直接验证异构共生界面"
        return "低", "单体FDEM/CDEM，与颗粒-连续体共生不同构"
    if any(k in blob for k in ["水力", "hydraulic", "热", "thermal", "cfd", "注浆", "grout"]):
        return "低", "多物理场超出当前Prototype冻结范围"
    if method_code in ("A", "B", "C"):
        if any(k in blob for k in ["波", "wave", "悬臂", "cantilever", "拉伸", "tension", "沉降", "三点", "巴西", "brazil", "弯曲"]):
            return "高", "区域/重叠/节点耦合与Prototype预分区共生可对标"
        return "中", "异构FEM-DEM交互存在，但工程场景可能需额外接触/断裂模块"
    if method_code == "D":
        return "中", "自适应FE→DE转换当前Prototype未实现，可作方法对照"
    return "待核实", "需对照原文机制再判"


def main():
    gem_lits = [x for x in load_json("_raw_gemini_lit.json") if x.get("文献编号") and x["文献编号"] != "合计"]
    gem_mat = {x["文献编号"]: x for x in load_json("_raw_gemini_matrix.json") if x.get("文献编号")}
    gem_cases = [x for x in load_json("_raw_gemini_cases.json") if x.get("Case ID")]
    cur_papers = load_json("_raw_cursor_papers.json")
    cur_cases = load_json("_raw_cursor_cases.json")

    # PDF presence from Gemini archive list text
    gemini_pdf_ok = {f"LIT-{i:02d}" for i in range(1, 37)}  # [原文事实] PDF归档清单 36/36

    # Cursor PDF status from previous review [数据库提取]
    cursor_pdf_status = {
        "L01": ("有", "完整", "一致"),
        "L02": ("有", "完整", "文件名错误：标An2021实为Rojek2008"),
        "L03": ("有", "完整", "一致"),
        "L04": ("有", "完整", "一致"),
        "L05": ("有", "完整", "年份文件名2022/卷期2023"),
        "L06": ("有", "完整", "一致"),
        "L07": ("有", "完整", "一致"),
        "L08": ("有", "完整", "大文件误名为Huang2024；另有正确An副本"),
        "L09": ("有", "完整", "一致"),
        "L10": ("有", "完整", "与TCAL1de1重复"),
        "L11": ("有", "完整", "一致"),
        "L12": ("有", "完整", "一致"),
        "L13": ("有", "排版重复", "一致"),
        "L14": ("有", "完整", "一致"),
        "L15": ("有", "完整", "一致"),
        "L16": ("有", "完整", "一致"),
        "L17": ("有", "完整", "一致"),
        "L18": ("有", "短会议稿", "一致"),
        "L19": ("有", "错误全文", "文件内容错误：非Wang2021"),
    }

    # ---------- unify literature ----------
    unified_lit = []
    doi_to_m = {}
    title_to_m = {}
    mid = 0

    def add_lit(rec):
        nonlocal mid
        doi = rec["doi_norm"]
        title_key = norm_title(rec["title"])
        if doi and doi in doi_to_m:
            m = doi_to_m[doi]
            for u in unified_lit:
                if u["M_ID"] == m:
                    u["sources"].add(rec["source"])
                    if rec.get("G_ID"):
                        u["G_IDs"].add(rec["G_ID"])
                    if rec.get("C_ID"):
                        u["C_IDs"].add(rec["C_ID"])
                    return m
        if title_key and title_key in title_to_m and len(title_key) > 20:
            m = title_to_m[title_key]
            for u in unified_lit:
                if u["M_ID"] == m:
                    u["sources"].add(rec["source"])
                    if rec.get("G_ID"):
                        u["G_IDs"].add(rec["G_ID"])
                    if rec.get("C_ID"):
                        u["C_IDs"].add(rec["C_ID"])
                    # merge doi if missing
                    if not u["doi_norm"] and doi:
                        u["doi_norm"] = doi
                        doi_to_m[doi] = m
                    return m
        mid += 1
        m = f"M{mid:03d}"
        if doi:
            doi_to_m[doi] = m
        if title_key:
            title_to_m[title_key] = m
        unified_lit.append(
            {
                "M_ID": m,
                "G_IDs": set([rec["G_ID"]] if rec.get("G_ID") else []),
                "C_IDs": set([rec["C_ID"]] if rec.get("C_ID") else []),
                "sources": set([rec["source"]]),
                "authors": rec["authors"],
                "year": rec["year"],
                "title": rec["title"],
                "venue": rec["venue"],
                "doi_raw": rec["doi_raw"],
                "doi_norm": doi,
                "method_raw": rec["method_raw"],
                "method_code": rec["method_code"],
                "method_label": rec["method_label"],
                "pdf_exists": rec["pdf_exists"],
                "fulltext": rec["fulltext"],
                "review_status": rec["review_status"],
                "dup_file": rec.get("dup_file", "否"),
                "name_mismatch": rec.get("name_mismatch", "否"),
                "notes": rec.get("notes", ""),
            }
        )
        return m

    for g in gem_lits:
        gid = g["文献编号"]
        method_raw = g.get("耦合方法分类") or ""
        mat = gem_mat.get(gid, {})
        if mat.get("耦合流派归类"):
            method_raw = str(mat.get("耦合流派归类")) + " | " + method_raw
        code, label = classify_method(method_raw, g.get("软件或求解器平台") or "")
        doi_raw = g.get("DOI 或原始网址") or ""
        add_lit(
            dict(
                source="Gemini",
                G_ID=gid,
                C_ID=None,
                authors=g.get("作者"),
                year=g.get("年份"),
                title=g.get("文献标题"),
                venue=g.get("期刊/会议/手册来源"),
                doi_raw=doi_raw,
                doi_norm=norm_doi(doi_raw),
                method_raw=method_raw,
                method_code=code,
                method_label=label,
                pdf_exists="是" if gid in gemini_pdf_ok else "待核实",
                fulltext=mark(g.get("全文与参数核实状态")),
                review_status="Gemini已建档；本轮仅统一审查未逐页复核" if gid in gemini_pdf_ok else "待核实",
                dup_file="否",
                name_mismatch="否",
                notes=f"Gemini参考价值={g.get('参考价值')}",
            )
        )

    for c in cur_papers:
        cid = c["编号"]
        pdf_e, fullt, mismatch = cursor_pdf_status.get(cid, ("待核实", "待核实", "待核实"))
        code, label = classify_method(c.get("数值方法"), c.get("耦合方式与信息传递"))
        add_lit(
            dict(
                source="Cursor",
                G_ID=None,
                C_ID=cid,
                authors=c.get("作者"),
                year=c.get("年份"),
                title=c.get("题目"),
                venue=c.get("出处"),
                doi_raw=c.get("DOI"),
                doi_norm=norm_doi(c.get("DOI")),
                method_raw=(c.get("数值方法") or "") + " | " + (c.get("耦合方式与信息传递") or ""),
                method_code=code,
                method_label=label,
                pdf_exists=pdf_e,
                fulltext=fullt,
                review_status="Cursor全文分析已入库；Wang等除外" if cid != "L19" else "全文错误，无法审查",
                dup_file="是" if cid in ("L01", "L08", "L10", "L02") else "否",
                name_mismatch="是" if "错误" in mismatch or "误名" in mismatch else "否",
                notes=mismatch,
            )
        )

    # related-not-duplicate notes
    related_pairs = [
        ("M?", "Cursor L02 Rojek&Oñate 2008 与 Gemini LIT-13 Oñate&Rojek 2004 同团队不同论文", "related"),
        ("M?", "Cursor L08 An2021爆破 与 Gemini LIT-16 An2022断裂模式 同作者不同算例文", "related"),
        ("M?", "Cursor L09 HOSS综述 与 Gemini LIT-28 Lei2021玻璃冲击 同平台不同文", "related"),
    ]

    # map G/C to M
    g_to_m, c_to_m = {}, {}
    for u in unified_lit:
        for g in u["G_IDs"]:
            g_to_m[g] = u["M_ID"]
        for c in u["C_IDs"]:
            c_to_m[c] = u["M_ID"]

    # ---------- unify cases ----------
    unified_cases = []
    case_n = 0

    def add_case(d):
        nonlocal case_n
        case_n += 1
        d["UCASE_ID"] = f"UC{case_n:03d}"
        total, parts, evid, hard = score_case(d)
        d["score_total"] = total
        d["score_parts"] = parts
        d["score_evidence"] = evid
        d["hard_fail"] = ";".join(hard) if hard else "通过"
        unified_cases.append(d)

    for gc in gem_cases:
        gid_guess = None
        # try match by DOI/title to M
        doi = norm_doi(gc.get("DOI 或原始网址"))
        m_id = doi_to_m.get(doi) if doi else None
        if not m_id:
            m_id = title_to_m.get(norm_title(gc.get("文献标题")))
        # find G from title match in gem lit
        for g in gem_lits:
            if norm_title(g.get("文献标题")) == norm_title(gc.get("文献标题")) or (
                doi and norm_doi(g.get("DOI 或原始网址")) == doi and doi
            ):
                gid_guess = g["文献编号"]
                m_id = g_to_m.get(gid_guess, m_id)
                break
        method_raw = gc.get("耦合类型") or ""
        code, label = classify_method(method_raw, gc.get("软件") or "")
        fem_dem = mark(gc.get("是否涉及 FEM-DEM 交互"))
        has_a = mark(gc.get("是否有解析解"))
        has_e = mark(gc.get("是否有实验数据"))
        realiz, realiz_note = assess_realizability(code, gc.get("算例名称"), gc.get("物理问题"), gc.get("2D/3D"), fem_dem)
        ch = chapter_hint(gc.get("算例名称"), gc.get("物理问题"), code, has_a not in ("无", "否", "No"), has_e not in ("无", "否", "No"), gc.get("2D/3D"))
        add_case(
            dict(
                source="Gemini",
                origin_case_id=gc.get("Case ID"),
                origin_lit_id=gid_guess or "待核实",
                M_ID=m_id or "待核实",
                name=mark(gc.get("算例名称")),
                phys=mark(gc.get("物理问题")),
                dim=mark(gc.get("2D/3D")),
                geometry=mark(gc.get("几何尺寸")),
                fem_region="待核实",
                dem_region="待核实",
                couple_region="待核实",
                material=mark(gc.get("材料参数")),
                micro_contact=mark(gc.get("接触或建键方式")),
                ic="待核实",
                bc=mark(gc.get("边界条件")),
                loading=mark(gc.get("加载条件")),
                load_rate="待核实",
                dt="待核实",
                damping="待核实",
                coupling_mech=mark(method_raw),
                fem_fem="待核实",
                dem_dem="待核实",
                fem_dem_interact=fem_dem,
                validation=mark(gc.get("对比对象")) + " | " + mark(gc.get("评价指标")),
                has_analytical=has_a,
                has_experiment=has_e,
                error_metric=mark(gc.get("评价指标")),
                info_completeness=mark(gc.get("信息完整度")),
                repro=difficulty(gc.get("复现难度"), ""),
                method_code=code,
                method_label=label,
                chapter_hint=ch,
                realizability=realiz,
                realizability_note=realiz_note,
                source_trace=mark(gc.get("原文图号、表号、页码")),
                value_note=mark(gc.get("对本论文的参考价值")),
                evidence_tag="[数据库提取] Gemini case_master.xlsx",
            )
        )

    # Cursor cases: need to attach parent paper fields
    cur_by_id = {p["编号"]: p for p in cur_papers}
    for i, cc in enumerate(cur_cases, 1):
        cid = cc.get("文献编号")
        parent = cur_by_id.get(cid, {})
        m_id = c_to_m.get(cid, "待核实")
        code, label = classify_method(parent.get("数值方法"), parent.get("耦合方式与信息传递"))
        # infer fem-dem interact
        if code in ("A", "B", "C", "D"):
            fem_dem = "是"
        elif code == "E":
            fem_dem = "否（单体连续-非连续）"
        elif code == "F":
            fem_dem = "否（应变/应力传递）"
        else:
            fem_dem = "待核实"
        has_a = "是" if "解析" in str(cc.get("验证依据") or "") else ("待核实" if not cc.get("验证依据") else "可能无")
        has_e = "是" if "实验" in str(cc.get("验证依据") or "") else ("待核实" if not cc.get("验证依据") else "可能无")
        if "解析" in str(cc.get("验证依据") or ""):
            has_a = "是"
        if "实验" in str(cc.get("验证依据") or ""):
            has_e = "是"
        realiz, realiz_note = assess_realizability(code, cc.get("算例"), cc.get("用法"), cc.get("维度"), fem_dem)
        ch = chapter_hint(cc.get("算例"), cc.get("用法"), code, has_a == "是", has_e == "是", cc.get("维度"))
        # parse FEM/DEM regions if mentioned in geometry text
        geom = mark(cc.get("几何"))
        fem_r = dem_r = couple_r = "待核实"
        if "FEM" in geom or "FE " in geom or "FDM" in geom or "FLAC" in geom:
            fem_r = "见几何字段描述 [数据库提取]"
        if "DEM" in geom or "DE " in geom or "PFC" in geom or "颗粒" in geom:
            dem_r = "见几何字段描述 [数据库提取]"
        if "重叠" in geom or "耦合" in geom or "桥接" in geom or "中部" in geom:
            couple_r = "见几何字段描述 [数据库提取]"
        add_case(
            dict(
                source="Cursor",
                origin_case_id=f"{cid}-C{i:02d}",
                origin_lit_id=cid,
                M_ID=m_id,
                name=mark(cc.get("算例")),
                phys=mark(cc.get("放入论文时的用法")),
                dim=mark(cc.get("维度")),
                geometry=geom,
                fem_region=fem_r,
                dem_region=dem_r,
                couple_region=couple_r,
                material=mark(cc.get("材料参数")),
                micro_contact="待核实",
                ic="待核实",
                bc=mark(cc.get("边界与加载")),
                loading=mark(cc.get("边界与加载")),
                load_rate="待核实",
                dt="待核实",
                damping="待核实",
                coupling_mech=mark(parent.get("耦合方式与信息传递")),
                fem_fem="待核实",
                dem_dem="待核实",
                fem_dem_interact=fem_dem,
                validation=mark(cc.get("验证依据")),
                has_analytical=has_a,
                has_experiment=has_e,
                error_metric=mark(cc.get("误差或定量结果")),
                info_completeness=mark(parent.get("参数可复现性")),
                repro=difficulty(parent.get("参数可复现性"), ""),
                method_code=code,
                method_label=label,
                chapter_hint=ch,
                realizability=realiz,
                realizability_note=realiz_note,
                source_trace=f"Cursor文献全文分析库 / {cid}",
                value_note=mark(parent.get("建议用途")),
                evidence_tag="[数据库提取] Cursor 文献全文分析库.xlsx",
            )
        )

    # ---------- write Excel 01 ----------
    wb1 = Workbook()
    ws = wb1.active
    ws.title = "统一文献主表"
    headers = [
        "M_ID",
        "G_IDs",
        "C_IDs",
        "来源平台",
        "作者",
        "年份",
        "标题",
        "期刊/会议/手册",
        "DOI_规范",
        "DOI_原始",
        "方法类型代码",
        "方法类型",
        "方法原文摘录",
        "PDF是否存在",
        "全文是否完整",
        "技术审查状态",
        "是否重复文件",
        "文件名与正文不一致",
        "备注",
        "证据标签",
    ]
    style_header(ws, headers, NAVY)
    for u in sorted(unified_lit, key=lambda x: x["M_ID"]):
        ws.append(
            [
                u["M_ID"],
                ",".join(sorted(u["G_IDs"])) or "—",
                ",".join(sorted(u["C_IDs"])) or "—",
                "+".join(sorted(u["sources"])),
                u["authors"],
                u["year"],
                u["title"],
                u["venue"],
                u["doi_norm"] or "无DOI/手册URL",
                u["doi_raw"],
                u["method_code"],
                u["method_label"],
                (u["method_raw"] or "")[:500],
                u["pdf_exists"],
                u["fulltext"],
                u["review_status"],
                u["dup_file"],
                u["name_mismatch"],
                u["notes"],
                "[数据库提取] 双库合并；方法代码=[技术判断]",
            ]
        )
    style_body(ws, [8, 12, 10, 12, 28, 8, 40, 24, 28, 28, 8, 18, 36, 12, 16, 22, 12, 18, 28, 28])

    ws2 = wb1.create_sheet("去重统计")
    style_header(ws2, ["统计项", "数值", "说明", "证据标签"], TEAL)
    both = sum(1 for u in unified_lit if len(u["sources"]) > 1)
    only_g = sum(1 for u in unified_lit if u["sources"] == {"Gemini"})
    only_c = sum(1 for u in unified_lit if u["sources"] == {"Cursor"})
    stats = [
        ("Gemini原始文献条目", len(gem_lits), "LIT-01..36，不含合计行", "[原文事实] literature_master"),
        ("Cursor原始文献条目", len(cur_papers), "L01..L19", "[原文事实] 文献全文分析库"),
        ("简单相加", len(gem_lits) + len(cur_papers), "禁止当作唯一总量", "[技术判断]"),
        ("统一去重后文献数", len(unified_lit), "DOI优先，其次长标题", "[数据库提取]"),
        ("两库均收录", both, "DOI或标题命中", "[数据库提取]"),
        ("仅Gemini", only_g, "", "[数据库提取]"),
        ("仅Cursor", only_c, "", "[数据库提取]"),
        ("Gemini算例原始条数", len(gem_cases), "readme写46，库内实际见本数", "[数据库提取]"),
        ("Cursor算例原始条数", len(cur_cases), "", "[数据库提取]"),
        ("统一算例条数（未去重物理重复）", len(unified_cases), "双库算例并列保留，用M_ID关联", "[数据库提取]"),
    ]
    for row in stats:
        ws2.append(list(row))
    style_body(ws2, [28, 12, 40, 28])
    wb1.save(ROOT / "01_统一文献主表.xlsx")

    # ---------- write Excel 02 ----------
    wb2 = Workbook()
    ws = wb2.active
    ws.title = "统一独立算例"
    ch = [
        "统一算例ID",
        "来源平台",
        "原始算例ID",
        "原始文献ID",
        "M_ID",
        "算例名称",
        "物理问题",
        "空间维度",
        "几何尺寸",
        "FEM区域",
        "DEM区域",
        "耦合区域",
        "材料参数",
        "微观接触参数",
        "初始条件",
        "边界条件",
        "加载方式",
        "加载速率",
        "时间步",
        "阻尼",
        "耦合信息传递机制",
        "FEM-FEM交互",
        "DEM-DEM交互",
        "FEM-DEM交互",
        "验证依据",
        "解析解",
        "实验数据",
        "量化误差",
        "复现难度",
        "信息完整度",
        "方法类型代码",
        "方法类型",
        "章节提示",
        "MultiFracS/Prototype可实现性",
        "可实现性说明",
        "溯源图/表/页",
        "硬性筛选",
        "总分",
        "共生25",
        "验证20",
        "三维15",
        "参数15",
        "可实现15",
        "价值10",
        "评分证据摘要",
        "证据标签",
    ]
    style_header(ws, ch, TEAL)
    for d in unified_cases:
        evid_s = "；".join(f"{k}:{v}" for k, v in d["score_evidence"].items())
        ws.append(
            [
                d["UCASE_ID"],
                d["source"],
                d["origin_case_id"],
                d["origin_lit_id"],
                d["M_ID"],
                d["name"],
                d["phys"],
                d["dim"],
                d["geometry"],
                d["fem_region"],
                d["dem_region"],
                d["couple_region"],
                d["material"],
                d["micro_contact"],
                d["ic"],
                d["bc"],
                d["loading"],
                d["load_rate"],
                d["dt"],
                d["damping"],
                d["coupling_mech"],
                d["fem_fem"],
                d["dem_dem"],
                d["fem_dem_interact"],
                d["validation"],
                d["has_analytical"],
                d["has_experiment"],
                d["error_metric"],
                d["repro"],
                d["info_completeness"],
                d["method_code"],
                d["method_label"],
                d["chapter_hint"],
                d["realizability"],
                d["realizability_note"],
                d["source_trace"],
                d["hard_fail"],
                d["score_total"],
                d["score_parts"]["共生耦合相关性"],
                d["score_parts"]["验证可靠性"],
                d["score_parts"]["三维适用性"],
                d["score_parts"]["参数完整性"],
                d["score_parts"]["可实现性"],
                d["score_parts"]["论文研究价值"],
                evid_s[:800],
                d["evidence_tag"],
            ]
        )
    style_body(ws, [10, 10, 14, 12, 8, 28, 20, 12, 28, 14, 14, 14, 24, 18, 10, 18, 18, 10, 8, 8, 28, 10, 10, 12, 22, 10, 10, 18, 8, 10, 8, 16, 16, 10, 22, 18, 10, 8, 8, 8, 8, 8, 8, 8, 40, 20])
    wb2.save(ROOT / "02_统一独立算例数据库.xlsx")

    # prepare ranked lists
    ch4 = [d for d in unified_cases if "第四章" in d["chapter_hint"] and d["hard_fail"] == "通过"]
    ch5 = [d for d in unified_cases if "第五章" in d["chapter_hint"] and d["hard_fail"] == "通过"]
    ch4_sorted = sorted(ch4, key=lambda x: (-x["score_total"], x["UCASE_ID"]))
    ch5_sorted = sorted(ch5, key=lambda x: (-x["score_total"], x["UCASE_ID"]))
    bidirectional = [
        d
        for d in unified_cases
        if d["method_code"] in ("A", "B", "C")
        and str(d["fem_dem_interact"]).startswith(("是", "有", "Yes", "见"))
        or (d["method_code"] in ("A", "B", "C") and d["fem_dem_interact"] == "是")
    ]
    # fix bidirectional filter cleanly
    bidirectional = [
        d
        for d in unified_cases
        if d["method_code"] in ("A", "B", "C")
        and (
            str(d["fem_dem_interact"]).startswith("是")
            or "交互" in str(d["fem_dem_interact"])
            or d["fem_dem_interact"] == "是"
        )
    ]
    mono = [d for d in unified_cases if d["method_code"] == "E"]
    mismatch = [d for d in unified_cases if d["realizability"] == "低"]
    need_pdf = [u for u in unified_lit if u["pdf_exists"] != "是" or "错误" in str(u["fulltext"]) or u["name_mismatch"] == "是"]

    # top fulltext review candidates: high score + missing fields or high value
    review_cands = sorted(
        [
            d
            for d in unified_cases
            if d["score_total"] >= 60 and d["method_code"] in ("A", "B", "C", "D")
        ],
        key=lambda x: -x["score_total"],
    )

    # save sidecar json for md writers
    sidecar = {
        "n_unified_lit": len(unified_lit),
        "n_gemini_lit": len(gem_lits),
        "n_cursor_lit": len(cur_papers),
        "both": both,
        "only_g": only_g,
        "only_c": only_c,
        "n_cases": len(unified_cases),
        "method_counts": dict(Counter(d["method_code"] for d in unified_cases)),
        "ch4_top": [
            {
                "id": d["UCASE_ID"],
                "name": d["name"],
                "score": d["score_total"],
                "method": d["method_code"],
                "M": d["M_ID"],
                "origin": d["origin_case_id"],
                "dim": d["dim"],
                "error": d["error_metric"][:120],
                "realiz": d["realizability"],
                "src": d["source"],
            }
            for d in ch4_sorted[:20]
        ],
        "ch5_top": [
            {
                "id": d["UCASE_ID"],
                "name": d["name"],
                "score": d["score_total"],
                "method": d["method_code"],
                "M": d["M_ID"],
                "origin": d["origin_case_id"],
                "dim": d["dim"],
                "error": d["error_metric"][:120],
                "realiz": d["realizability"],
                "src": d["source"],
            }
            for d in ch5_sorted[:20]
        ],
        "bidirectional_ids": [d["UCASE_ID"] for d in bidirectional[:40]],
        "mono_n": len(mono),
        "mismatch_n": len(mismatch),
        "review_top": [
            {
                "id": d["UCASE_ID"],
                "name": d["name"],
                "score": d["score_total"],
                "M": d["M_ID"],
                "origin_lit": d["origin_lit_id"],
                "method": d["method_code"],
                "trace": d["source_trace"][:100],
                "src": d["source"],
            }
            for d in review_cands[:15]
        ],
        "lit_mismatch": [
            {
                "M": u["M_ID"],
                "G": ",".join(u["G_IDs"]),
                "C": ",".join(u["C_IDs"]),
                "title": (u["title"] or "")[:80],
                "note": u["notes"],
                "fulltext": u["fulltext"],
            }
            for u in unified_lit
            if u["name_mismatch"] == "是" or "错误" in str(u["fulltext"])
        ],
        "related_pairs": related_pairs,
    }
    (ROOT / "_sidecar_stats.json").write_text(json.dumps(sidecar, ensure_ascii=False, indent=2), encoding="utf-8")
    # also dump lit and cases compact for md
    (ROOT / "_sidecar_lit.json").write_text(
        json.dumps(
            [
                {
                    "M_ID": u["M_ID"],
                    "G": sorted(u["G_IDs"]),
                    "C": sorted(u["C_IDs"]),
                    "src": sorted(u["sources"]),
                    "year": u["year"],
                    "title": u["title"],
                    "doi": u["doi_norm"],
                    "method": u["method_code"],
                    "pdf": u["pdf_exists"],
                    "fulltext": u["fulltext"],
                    "mismatch": u["name_mismatch"],
                    "notes": u["notes"],
                }
                for u in unified_lit
            ],
            ensure_ascii=False,
            indent=1,
        ),
        encoding="utf-8",
    )
    print(
        "OK lit",
        len(unified_lit),
        "cases",
        len(unified_cases),
        "ch4",
        len(ch4_sorted),
        "ch5",
        len(ch5_sorted),
        "methods",
        sidecar["method_counts"],
    )


if __name__ == "__main__":
    main()
