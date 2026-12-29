#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase V: V0 vs V1 C1 spoke-bias gates (no M2)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseV", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseV_Result.md")
CASES = ["V0", "V1"]
EPS_U = 1.0e-12
EPS_DU = 1.0e-16


def kv(path):
    d = {}
    if not os.path.isfile(path):
        return d
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] not in ("metric", "gate"):
                d[row[0]] = row[1]
    return d


def fnum(x):
    try:
        return float(x)
    except Exception:
        return 0.0


def load_case(tag):
    base = os.path.join(ROOT, "Result", "BR2_Projection_PhaseV_%s" % tag, "report")
    fm = kv(os.path.join(base, "force_matrix_summary.csv"))
    met = kv(os.path.join(base, "metrics.csv"))
    cen = kv(os.path.join(base, "v_center_summary.csv"))
    fb_step = int(float(met.get("first_break_step", "-1")))
    hop = {}
    path = os.path.join(base, "hop_layer.csv")
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        best = None
        best_d = 10 ** 9
        by = {}
        for r in rows:
            s = int(float(r["step"]))
            by.setdefault(s, []).append(r)
            d = abs(s - fb_step) if fb_step >= 0 else s
            if d < best_d:
                best_d = d
                best = s
        for r in by.get(best, []):
            hop[int(float(r["hop"]))] = r
    return {
        "tag": tag,
        "base": base,
        "fm": fm,
        "met": met,
        "cen": cen,
        "hop": hop,
        "fb_step": fb_step,
        "proxy": int(float(met.get("n_proxy", "1"))),
    }


def evaluate(c):
    fm = c["fm"]
    hop = c["hop"]
    met = c["met"]
    cen = c["cen"]
    c01_net = fnum(fm.get("cross_0_1_Fx_out_net", 0))
    c01_n = int(float(fm.get("cross_0_1_n", 0)))
    n_hop1 = int(float(met.get("n_hop1", 0)))
    n_unreach = int(float(met.get("n_hop_unreach", 0)))
    n_cut = int(float(met.get("n_spoke_cut", 0)))
    max_hop = int(float(met.get("max_hop", 0)))

    def hu(h, key):
        r = hop.get(h)
        return fnum(r[key]) if r else 0.0

    u0 = hu(0, "ux_out_mean")
    a0 = hu(0, "abs_ux_mean")
    u1 = hu(1, "ux_out_mean")
    a1 = hu(1, "abs_ux_mean")
    u2 = hu(2, "ux_out_mean")
    a2 = hu(2, "abs_ux_mean")

    no_path = (n_hop1 <= 0) or (c01_n <= 0) or (max_hop <= 0 and n_unreach > 0)

    g1 = "PASS" if (u0 > EPS_U or a0 > EPS_U) else "FAIL"
    if no_path:
        g2 = "FAIL_NO_PATH"
        g3 = "FAIL_NO_PATH"
        g4 = "FAIL_NO_PATH"
    else:
        g2 = "PASS" if c01_net >= 0.0 else "FAIL"
        if a0 > EPS_U and a1 > 0.05 * a0:
            if abs(u0) > EPS_U and abs(u1) > EPS_U and (u0 > 0) != (u1 > 0):
                g3 = "FAIL"
            else:
                g3 = "PASS"
        else:
            g3 = "FAIL"
        same12 = True
        if abs(u1) > EPS_U and abs(u2) > EPS_U:
            same12 = (u1 > 0) == (u2 > 0)
        g4 = "PASS" if (a0 > EPS_U and a2 > 0.02 * a0 and same12) else "FAIL"

    du = fnum(cen.get("du_axial_mean", 0))
    n_sep = int(float(cen.get("n_sep", 0)))
    n_ch = int(float(cen.get("n_center_horiz", 0)))
    g5 = "PASS" if (n_ch > 0 and du > EPS_DU and n_sep > 0) else "FAIL"
    g6 = "PASS" if c["proxy"] == 0 else "FAIL"

    force_ok = (g2 == "PASS" and g3 == "PASS" and g4 == "PASS" and g6 == "PASS")
    if no_path:
        overall = "FAIL_NO_PATH"
    elif force_ok and g5 == "PASS":
        overall = "PASS"
    elif force_ok:
        overall = "PASS_PARTIAL"
    else:
        overall = "FAIL"

    return {
        "G1_ATTACH_outward": g1,
        "G2_cross01_net_ge0": g2,
        "G3_hop1_no_first_cancel": g3,
        "G4_hop1_hop2_outward": g4,
        "G5_center_horiz_sep": g5,
        "G6_proxy0": g6,
        "overall": overall,
        "no_path": no_path,
        "c01_net": c01_net,
        "c01_n": c01_n,
        "n_hop1": n_hop1,
        "n_unreach": n_unreach,
        "n_cut": n_cut,
        "max_hop": max_hop,
        "u0": u0, "a0": a0, "u1": u1, "a1": a1, "u2": u2, "a2": a2,
        "du": du, "n_sep": n_sep, "n_ch": n_ch,
        "proxy": c["proxy"],
    }


def md_escape(s):
    return s.replace("|", "/")


def main():
    os.makedirs(OUT, exist_ok=True)
    cases = []
    evs = []
    for tag in CASES:
        c = load_case(tag)
        e = evaluate(c)
        cases.append(c)
        evs.append(e)

    e0, e1 = evs[0], evs[1]
    v0_in = e0["c01_net"] < 0.0
    v1_flip = e1["c01_net"] >= 0.0 and not e1["no_path"]
    causal = (
        "C1 inward spokes are causal for hop1 net inward"
        if (v0_in and v1_flip)
        else (
            "removing inward spokes disconnects ATTACH from hop1 (FAIL_NO_PATH); "
            "no remaining equal-r/circumferential ATTACH path to carry load"
            if e1["no_path"]
            else (
                "inward spokes not sufficient: V1 still net inward"
                if (v0_in and e1["c01_net"] < 0.0)
                else "see gates; V0 already non-negative or mixed"
            )
        )
    )

    with open(os.path.join(OUT, "v_compare.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "case", "n_spoke_cut", "n_hop1", "n_unreach", "max_hop", "c01_n",
            "c01_net", "u0", "u1", "u2", "du_center", "n_sep",
            "G2", "G3", "G4", "G5", "G6", "overall",
        ])
        for c, e in zip(cases, evs):
            w.writerow([
                c["tag"], e["n_cut"], e["n_hop1"], e["n_unreach"], e["max_hop"],
                e["c01_n"], "%.8e" % e["c01_net"],
                "%.8e" % e["u0"], "%.8e" % e["u1"], "%.8e" % e["u2"],
                "%.8e" % e["du"], e["n_sep"],
                e["G2_cross01_net_ge0"], e["G3_hop1_no_first_cancel"],
                e["G4_hop1_hop2_outward"], e["G5_center_horiz_sep"],
                e["G6_proxy0"], e["overall"],
            ])

    lines = []
    lines.append("# ADR027 — Phase V: C1 Attach Topology Causal Test")
    lines.append("")
    lines.append("**状态：** COMPLETE")
    lines.append("**日期：** 2026-08-13")
    lines.append("**配置：** 固定 O1/T0 C2；V0=当前拓扑；V1=只删 ATTACH 朝内辐条")
    lines.append("**红线：** 不改 packing/strip/kn/加载/k_ch；不 Proxy；不判 M2/峰值")
    lines.append("**OUT：** `Result/BR2_Projection_PhaseV_V0/` `..._V1/`")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 0. 因果句")
    lines.append("")
    lines.append("> %s" % causal)
    lines.append("")
    lines.append("V0 overall=%s；V1 overall=%s。" % (e0["overall"], e1["overall"]))
    lines.append("")
    lines.append("## 1. 拓扑")
    lines.append("")
    lines.append("| | V0 | V1 |")
    lines.append("|---|---|---|")
    lines.append("| n_spoke_cut | %d | %d |" % (e0["n_cut"], e1["n_cut"]))
    lines.append("| n_hop1 | %d | %d |" % (e0["n_hop1"], e1["n_hop1"]))
    lines.append("| n_unreach | %d | %d |" % (e0["n_unreach"], e1["n_unreach"]))
    lines.append("| max_hop | %d | %d |" % (e0["max_hop"], e1["max_hop"]))
    lines.append("| cross_0_1_n | %d | %d |" % (e0["c01_n"], e1["c01_n"]))
    lines.append("")
    lines.append("## 2. 传力门（不判峰值/M2）")
    lines.append("")
    lines.append("| gate | V0 | V1 |")
    lines.append("|---|---|---|")
    for k in (
        "G2_cross01_net_ge0",
        "G3_hop1_no_first_cancel",
        "G4_hop1_hop2_outward",
        "G5_center_horiz_sep",
        "G6_proxy0",
        "overall",
    ):
        lines.append("| %s | %s | %s |" % (k, e0[k], e1[k]))
    lines.append("")
    lines.append("## 3. 数值")
    lines.append("")
    lines.append("| | V0 | V1 |")
    lines.append("|---|---|---|")
    lines.append("| c01_net | %.3e | %.3e |" % (e0["c01_net"], e1["c01_net"]))
    lines.append("| hop0 ux_out | %.3e | %.3e |" % (e0["u0"], e1["u0"]))
    lines.append("| hop1 ux_out | %.3e | %.3e |" % (e0["u1"], e1["u1"]))
    lines.append("| hop2 ux_out | %.3e | %.3e |" % (e0["u2"], e1["u2"]))
    lines.append("| center du_axial_mean | %.3e | %.3e |" % (e0["du"], e1["du"]))
    lines.append("| center n_sep / n | %d/%d | %d/%d |" % (
        e0["n_sep"], e0["n_ch"], e1["n_sep"], e1["n_ch"]))
    lines.append("| proxy | %d | %d |" % (e0["proxy"], e1["proxy"]))
    lines.append("")
    lines.append("## 4. 结论")
    lines.append("")
    if e1["no_path"]:
        lines.append(
            "V1 删朝内辐条后 ATTACH 到 hop1 无路径。这是合法因果："
            "当前 packing 下 ATTACH–内部键几乎全是朝内辐条，没有可保留的周向/等径传力边。"
            "不补 packing、不补键。"
        )
    elif v0_in and v1_flip:
        lines.append("V1 使 cross_0_1 净外向由负转非负，C1 朝内辐条是 hop1 内向净力的充分原因之一。")
    else:
        lines.append("V1 未单独翻转净外向。C1 滤辐条不是本阶段可治愈点；下一步另令，不调 kn/packing。")
    lines.append("")
    lines.append("*Phase V C1 causal. No M2. No packing cure.*")
    lines.append("")
    text = "\n".join(lines)
    with open(DOC, "w", encoding="utf-8") as f:
        f.write(text)
    with open(os.path.join(OUT, "v_verdict.txt"), "w", encoding="utf-8") as f:
        f.write(causal + "\n")
        f.write("V0=%s V1=%s\n" % (e0["overall"], e1["overall"]))
    print(causal)
    print("V0", e0["overall"], "V1", e1["overall"])
    print("wrote", DOC)


if __name__ == "__main__":
    main()
