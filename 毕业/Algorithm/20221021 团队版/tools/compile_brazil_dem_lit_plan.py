# -*- coding: utf-8 -*-
"""Compile Consensus CSV + local PDF inventory into executable DEM trial plan.

Read-only. Separates literature-supported claims vs case-specific inference.
Output: REPORT_dem_brazil_lit_trial_plan.md under first_bond audit folder
        AND a copy under 巴西劈裂 for the lit workspace.
"""
from __future__ import annotations

import csv
import re
from collections import OrderedDict
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
LIT = Path(r"D:\WK\毕业\Algorithm\巴西劈裂")
NOTES = (
    ROOT
    / "scans"
    / "four_new_femdem_compare"
    / "bond_fail_contact_audit"
    / "first_bond_13927_15262"
)

TAG_RULES = [
    ("loading_boundary", r"platen|loading|contact|arc|curved|flat[- ]to[- ]flat|jaw|bearing"),
    ("packing_fabric", r"packing|fabric|coordination|assembly|random|seed|particle size|polydisperse"),
    ("bonding_rule", r"bond|cement|parallel bond|pb |bpm|glue|cohesive|contact bond"),
    ("constitutive", r"tensile|shear|softening|strength ratio|pb_ten|pb_coh|failure criter"),
    ("brazilian_3d", r"brazilian|splitting|3[- ]?d|three[- ]dimensional|pfc|dem"),
    ("crack_path", r"crack|initiation|propagation|fracture|central"),
]


def tag_text(text: str):
    t = text.lower()
    return [name for name, pat in TAG_RULES if re.search(pat, t)]


def load_papers():
    papers = OrderedDict()
    for f in sorted(LIT.glob("_- 2026*.csv")):
        with f.open(encoding="utf-8-sig", newline="") as fh:
            for r in csv.DictReader(fh):
                title = (r.get("Title") or "").strip()
                if not title:
                    continue
                key = title.lower()
                blob = f"{title} {r.get('Takeaway','')} {r.get('Abstract','')}"
                if key not in papers:
                    papers[key] = dict(
                        title=title,
                        takeaway=(r.get("Takeaway") or "").strip(),
                        authors=(r.get("Authors") or "").strip(),
                        year=(r.get("Year") or "").strip(),
                        citations=(r.get("Citations") or "").strip(),
                        doi=(r.get("DOI") or "").strip(),
                        journal=(r.get("Journal") or "").strip(),
                        sources=[f.name],
                        tags=tag_text(blob),
                    )
                else:
                    papers[key]["sources"].append(f.name)
                    if not papers[key]["takeaway"] and r.get("Takeaway"):
                        papers[key]["takeaway"] = r["Takeaway"].strip()
                    papers[key]["tags"] = sorted(set(papers[key]["tags"]) | set(tag_text(blob)))
    return list(papers.values())


def local_pdfs():
    return sorted([p.name for p in LIT.glob("*.pdf")])


def main():
    papers = load_papers()
    pdfs = local_pdfs()
    # sort by citations numeric if possible
    def cit(p):
        try:
            return int(float(p["citations"]))
        except Exception:
            return -1

    papers_sorted = sorted(papers, key=lambda p: (-cit(p), p["year"], p["title"]))

    # bucket
    buckets = {k: [] for k, _ in TAG_RULES}
    for p in papers_sorted:
        for t in p["tags"]:
            if t in buckets:
                buckets[t].append(p)

    md = []
    md.append("# 三维 DEM/BPM 巴西劈裂：文献落地与可执行试验方案")
    md.append("")
    md.append("## 范围与原则")
    md.append("")
    md.append("- 资料：`D:\\WK\\毕业\\Algorithm\\巴西劈裂` 下 Consensus 导出 CSV 与本地 PDF（只读）。")
    md.append("- **不改 inp、不启动计算、不改材料/接触/布球/分区参数**（本文件仅为方案）。")
    md.append("- 区分：**文献直接支持** vs **针对当前 FemDem 算例的推论** vs **未知/需软件输出**。")
    md.append("- 既定原则：**不把重新布球当第一步**；当前颗粒非规则点阵，配位与初始 fabric 未见明显缺陷。")
    md.append(
        "- 与现有首断审查衔接：普通 VTK 网络分析已收束；机制因果优先申请 **bond failure event** 日志。"
    )
    md.append("")
    md.append(f"- Consensus 去重后文献数：**{len(papers)}**；本地 PDF：**{len(pdfs)}**")
    md.append("")

    md.append("## 一、与当前算例相关的文献要点（文献直接支持）")
    md.append("")
    md.append("### 1. 加载边界 / 接触拓扑")
    md.append("")
    md.append(
        "- 多篇巴西试验数值工作强调加载端几何与接触拓扑会影响起裂位置；"
        "平压板接触被一些研究认为更利于中心张拉起裂、减轻端部压溃（例如 cohesive interface / flat-to-flat 相关 takeaway）。"
    )
    md.append(
        "- **文献支持**：边界条件是破坏模式的一阶因素之一。"
    )
    md.append(
        "- **对本算例推论（非文献直接测量）**：当前已用弧形/条带类压板代理几何；"
        "首断位于加载端附近而非经典中心张拉，优先做**加载边界单因素对照**，"
        "并核对实际压板–DEM/FEM 接触对，而不是先改布球。"
    )
    md.append(
        "- **不可照搬**：不同研究对平压板 vs 弧形压板结论不完全一致；角度/曲率参数必须按当前几何验证。"
    )
    md.append("")
    md.append("### 2. 堆积、组构与随机性")
    md.append("")
    md.append(
        "- Ma & Huang（2018）类三维 PFC 工作表明：随机球形堆积也可出现中心张拉起裂；"
        "破坏模式还受压拉比、尺寸、位移软化等影响（据 Consensus/综述叙述）。"
    )
    md.append(
        "- Wessling 等（2021）类工作：颗粒组构、胶结强度、材料非均质性影响起裂位置与路径。"
    )
    md.append(
        "- **文献支持**：组构/胶结/非均质可改变起裂；随机堆积本身不必然阻止中心起裂。"
    )
    md.append(
        "- **对本算例推论**：现有审查**不支持**低配位或初始方向织构缺陷；"
        "故独立随机种子重建 DEM 核区可作为**第二阶段对照**（检验“特定堆积实现”敏感性），"
        "不是修复已知缺陷的必需步骤。"
    )
    md.append("")
    md.append("### 3. 建键规则与失效本构")
    md.append("")
    md.append(
        "- BPM/平行粘结类文献普遍将抗拉强度、抗剪强度（或压拉比）、软化/断裂能作为裂纹模式控制参数。"
    )
    md.append(
        "- **文献支持**：建键距离/粘结强度组合可改变裂纹形态。"
    )
    md.append(
        "- **对本算例推论**：**不要**在尚未获得 Ft、失效模式与判据利用率前，"
        "直接提高抗剪或扩大建键距离；否则无法判断改的是接触路径问题还是本构阈值问题。"
    )
    md.append("")

    md.append("## 二、Consensus 文献清单（去重）")
    md.append("")
    md.append("| Year | Cit. | Title | Tags | DOI |")
    md.append("|---:|---:|---|---|---|")
    for p in papers_sorted:
        tags = ",".join(p["tags"]) if p["tags"] else "-"
        title = p["title"].replace("|", "/")
        md.append(
            f"| {p['year']} | {p['citations']} | {title} | {tags} | {p['doi'] or '-'} |"
        )
    md.append("")
    md.append("### 分主题 takeaway（摘录）")
    md.append("")
    for bucket, label in (
        ("loading_boundary", "加载边界"),
        ("packing_fabric", "堆积/组构"),
        ("bonding_rule", "建键/粘结"),
        ("constitutive", "强度/本构"),
        ("crack_path", "起裂路径"),
    ):
        md.append(f"#### {label}")
        md.append("")
        items = buckets.get(bucket, [])[:12]
        if not items:
            md.append("- （CSV takeaway 中无明显命中，需结合本地 PDF 精读）")
        for p in items:
            tw = (p["takeaway"] or "(无 takeaway)").replace("\n", " ")
            md.append(f"- **{p['year']} {p['title']}**：{tw}")
        md.append("")

    md.append("## 三、本地 PDF 库存（待精读，不作已读结论）")
    md.append("")
    for name in pdfs:
        md.append(f"- `{name}`")
    md.append("")
    md.append(
        "**未知**：本方案未逐篇精读全部 PDF 全文；下列试验顺序以 Consensus takeaway +"
        "当前算例既有审查 + 用户已给出的综述判断为准。PDF 精读后可修订假设，但不改变“先边界、后种子、再建键、最后本构”的优先级，除非新证据明确要求。"
    )
    md.append("")

    md.append("## 四、分阶段可执行方案（针对当前 FemDem）")
    md.append("")
    md.append("### 阶段 0（并行，最高优先）：失效事件诊断输出")
    md.append("")
    md.append("**目的**：回答“求解器在什么条件下判定 `(13927,15262)` 失效”。")
    md.append("")
    md.append("| 输出 | 用途 | 证据类型 |")
    md.append("|---|---|---|")
    md.append("| Step / 时间 / 实际 Uy | 定位首断 | 观测 |")
    md.append("| 两端粒子 ID | 锁定对象 | 观测 |")
    md.append("| 断裂前 Fn、Ft（分量+符号） | 完整键载荷 | 观测 |")
    md.append("| 失效模式、判据分量、利用率 | 触发分支 | 观测 |")
    md.append("| 本构阈值定义/公式 | 解释利用率 | 软件说明 |")
    md.append("| 压板–DEM/FEM 接触对力（局部） | 接触路径 | 观测 |")
    md.append("")
    md.append("**推论**：无此阶段，后续参数对照只能描述宏观响应差异，不能写首断因果。")
    md.append("")
    md.append("### 阶段 1：加载边界单因素对照")
    md.append("")
    md.append("**假设（推论）**：端部接触拓扑驱动端区首断；改变边界可改变首断位置/次序。")
    md.append("**文献支持**：边界几何影响破坏模式（见上）。")
    md.append("**做法**：")
    md.append("1. 先只读核对当前压板–DEM/FEM 实际接触拓扑与建键流程文档（不改参）。")
    md.append("2. 再设计单因素：平压板 vs 现弧/条带；保持 DEM 核、建键、本构不变。")
    md.append("3. 验收：首断是否离开原端区键；中心张拉迹象；Fy–Uy 是否可对照。")
    md.append("**禁止**：同时改布球或 τ/σ 阈值。")
    md.append("")
    md.append("### 阶段 2：独立随机种子重建 DEM 核区")
    md.append("")
    md.append("**假设（推论）**：特定堆积实现使该旧核键成为端区薄弱通道；换种子可改变首断对象。")
    md.append("**文献支持**：组构/随机堆积影响起裂，但随机堆积也可中心起裂。")
    md.append("**触发条件**：阶段 1 后仍稳定端区首断，或需排除“单次堆积偶然性”。")
    md.append("**做法**：固定边界与本构；仅换 DEM 生成种子；对比首断键位置分区与 `|Fn|` 邻域结构。")
    md.append("**禁止**：把它当“修复配位缺陷”（现有证据不支持该缺陷）。")
    md.append("")
    md.append("### 阶段 3：建键规则对照")
    md.append("")
    md.append("**假设（推论）**：建键距离/粘结选择放大端区键网络连通或弱面。")
    md.append("**文献支持**：粘结参数影响裂纹路径。")
    md.append("**触发条件**：阶段 0 显示失效与键网络相关，或阶段 1–2 仍无法移动起裂位置。")
    md.append("**做法**：单因素改建键距离或粘结安装规则；输出初始键网络统计（配位、跨界面键）。")
    md.append("**禁止**：与抗剪强度同时改。")
    md.append("")
    md.append("### 阶段 4：失效本构调整")
    md.append("")
    md.append("**假设（推论）**：拉伸/剪切/组合判据利用率使该键先临界。")
    md.append("**文献支持**：压拉比、软化影响破坏模式。")
    md.append("**前置条件**：**必须先有** Ft、失效模式或判据公式。")
    md.append("**做法**：按阶段 0 指明的触发分支，只改对应阈值/软化；做利用率对照。")
    md.append("**禁止**：盲目统一提高抗剪或扩大建键“碰运气”。")
    md.append("")

    md.append("## 五、与已完成 VTK 审查的接口")
    md.append("")
    md.append("| 已有结论 | 对试验方案的约束 |")
    md.append("|---|---|")
    md.append("| 无低配位/初始 fabric 异常 | 不优先重布球“修缺陷” |")
    md.append("| 同 Uy 下 strip `|Fn|`≈1.96×xin135 | 分区/边界效应值得做单因素 |")
    md.append("| 目标非局部 `|Fn|` 极端峰值但在高载网络中 | 需失效判据，而非再加 `|Fn|` 分位图 |")
    md.append("| strip_15 全域 2084 为边界连接拓扑敏感 | 不用全域分量规模当传力能力证据 |")
    md.append("| 缺 Ft/失效模式/接触对力 | 阶段 0 阻塞阶段 4 |")
    md.append("")

    md.append("## 六、建议的最小下一步（本周）")
    md.append("")
    md.append("1. 向软件侧提交 bond failure event + 局部压板接触力字段清单（见阶段 0）。")
    md.append("2. 只读梳理当前算例压板几何与接触/建键输入文档，列出阶段 1 的单因素矩阵。")
    md.append("3. 可选：精读本地 PDF 中与 platen/BPM bond 直接相关的 2–3 篇，回填本方案“文献支持”条目的页码级引用。")
    md.append("")
    md.append("## 输出说明")
    md.append("")
    md.append("- 本文件由 Consensus CSV 自动去重 + 既有算例结论汇总生成。")
    md.append("- 未声称已精读全部 PDF；PDF 文件名清单见第三节。")
    md.append("")

    text = "\n".join(md)
    out1 = NOTES / "REPORT_dem_brazil_lit_trial_plan.md"
    out2 = LIT / "REPORT_dem_brazil_lit_trial_plan.md"
    out1.write_text(text, encoding="utf-8")
    out2.write_text(text, encoding="utf-8")
    print("papers", len(papers), "pdfs", len(pdfs))
    print("WROTE", out1)
    print("WROTE", out2)


if __name__ == "__main__":
    main()
