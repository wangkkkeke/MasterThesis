#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase T: T0/T1/T2 boundary load form gates (no M2)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseT", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseT_Result.md")
CASES = ["T0", "T1", "T2"]
EPS_U = 1.0e-12
EPS_F = 1.0e-3


def kv(path):
    d = {}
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
    base = os.path.join(ROOT, "Result", "BR2_Projection_PhaseT_%s" % tag, "report")
    fm = kv(os.path.join(base, "force_matrix_summary.csv"))
    met = kv(os.path.join(base, "metrics.csv"))
    # hop layer at first_break
    layers = []
    path = os.path.join(base, "hop_layer.csv")
    fb_step = int(float(met.get("first_break_step", "-1")))
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    # nearest to fb
    best = None
    best_d = 10 ** 9
    by = {}
    for r in rows:
        s = int(float(r["step"]))
        by.setdefault(s, []).append(r)
        d = abs(s - fb_step)
        if d < best_d:
            best_d = d
            best = s
    layers = by.get(best, [])
    hop = {}
    for r in layers:
        h = int(float(r["hop"]))
        hop[h] = r
    return {
        "tag": tag,
        "fm": fm,
        "met": met,
        "hop": hop,
        "fb_step": fb_step,
        "proxy": int(float(met.get("n_proxy", "1"))),
        "form": int(float(met.get("force_channel_form", "-1"))),
    }


def evaluate(c):
    fm = c["fm"]
    hop = c["hop"]
    c01_net = fnum(fm.get("cross_0_1_Fx_out_net", 0))
    c01_pos = fnum(fm.get("cross_0_1_Fx_out_pos", 0))
    c01_neg = fnum(fm.get("cross_0_1_Fx_out_neg", 0))

    def hu(h, key):
        r = hop.get(h)
        return fnum(r[key]) if r else 0.0

    u0 = hu(0, "ux_out_mean")
    a0 = hu(0, "abs_ux_mean")
    u1 = hu(1, "ux_out_mean")
    a1 = hu(1, "abs_ux_mean")
    u2 = hu(2, "ux_out_mean")
    a2 = hu(2, "abs_ux_mean")

    # G1 ATTACH outward
    g1 = "PASS" if (u0 > EPS_U or a0 > EPS_U) else "FAIL"
    # G2 cross net >= 0
    g2 = "PASS" if c01_net >= 0.0 else "FAIL"
    # G3 hop1 no first cancel: abs_ux not tiny vs attach, and signed ux same sign as attach if both live
    if a0 > EPS_U and a1 > 0.05 * a0:
        if abs(u0) > EPS_U and abs(u1) > EPS_U and (u0 > 0) != (u1 > 0):
            g3 = "FAIL"  # sign flip cancel
        else:
            g3 = "PASS"
    else:
        g3 = "FAIL"
    # G4 to hop2
    g4 = "PASS" if (a0 > EPS_U and a2 > 0.02 * a0) else "FAIL"
    # G5 proxy
    g5 = "PASS" if c["proxy"] == 0 else "FAIL"

    ok = g1 == "PASS" and g2 == "PASS" and g3 == "PASS" and g4 == "PASS" and g5 == "PASS"
    return {
        "G1_ATTACH_outward": g1,
        "G2_cross01_net_ge0": g2,
        "G3_hop1_no_first_cancel": g3,
        "G4_to_hop2": g4,
        "G5_proxy0": g5,
        "all_pass": ok,
        "c01_net": c01_net,
        "c01_pos": c01_pos,
        "c01_neg": c01_neg,
        "u0": u0, "a0": a0, "u1": u1, "a1": a1, "u2": u2, "a2": a2,
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    results = []
    for tag in CASES:
        c = load_case(tag)
        e = evaluate(c)
        e["tag"] = tag
        e["form"] = c["form"]
        e["proxy"] = c["proxy"]
        e["fb_step"] = c["fb_step"]
        results.append(e)

    t0 = results[0]
    # where does -97 appear: T0 must FAIL G2
    t0_repro = t0["G2_cross01_net_ge0"] == "FAIL" and t0["c01_net"] < 0

    winners = [r for r in results if r["all_pass"]]
    if winners:
        verdict = "LOAD_FORM_RECOVERED"
        meaning = (
            "Form(s) %s restore ATTACH->hop1->hop2 outward path "
            "(cross_0_1 net>=0). Next: center stretch kinematics (not M2 yet)."
            % ",".join(r["tag"] for r in winners)
        )
        next_hint = "进入盘心水平键拉伸检查（另令）；仍不调 kn/packing/strip"
    elif any(r["G2_cross01_net_ge0"] == "PASS" for r in results[1:]):
        verdict = "PARTIAL_NET_FIX"
        meaning = (
            "Some form flips cross_0_1 net>=0 but hop propagation gates incomplete."
        )
        next_hint = "收紧成功构型的 hop1/hop2 运动学；或细化边界力分配"
    else:
        verdict = "ALL_FORMS_FAIL"
        meaning = (
            "T1/T2 both fail to recover cross_0_1 net>=0 / hop path. "
            "Problem deeper than simple C2 redistribution/radial form "
            "(ATTACH boundary topology/force balance)."
        )
        next_hint = "深入 ATTACH 边界拓扑/力平衡（非参数扫描）"

    rows = [
        ("verdict", verdict),
        ("meaning", meaning),
        ("t0_reproduces_negative_net", "YES" if t0_repro else "NO"),
        ("next_hint", next_hint),
        ("implies_M2", "NO"),
        ("retuned_k_ch", "NO"),
        ("proxy_allowed", "NO"),
    ]
    for r in results:
        pfx = r["tag"]
        rows.extend([
            ("%s_form" % pfx, r["form"]),
            ("%s_c01_net" % pfx, r["c01_net"]),
            ("%s_c01_pos" % pfx, r["c01_pos"]),
            ("%s_c01_neg" % pfx, r["c01_neg"]),
            ("%s_G1" % pfx, r["G1_ATTACH_outward"]),
            ("%s_G2" % pfx, r["G2_cross01_net_ge0"]),
            ("%s_G3" % pfx, r["G3_hop1_no_first_cancel"]),
            ("%s_G4" % pfx, r["G4_to_hop2"]),
            ("%s_G5" % pfx, r["G5_proxy0"]),
            ("%s_all_pass" % pfx, "YES" if r["all_pass"] else "NO"),
            ("%s_a0_a1_a2" % pfx, "%.3e/%.3e/%.3e" % (r["a0"], r["a1"], r["a2"])),
        ])

    with open(os.path.join(OUT, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in rows:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase T: Projection→DEM Boundary Load Form\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**构型：** T0=当前C2 · T1=外向合力重分配 · T2=径向分解  \n")
        f.write("**冻结：** packing/BAND/y-center/kn/ks/gap_tol/load/CAP-N'/Proxy/k_ch  \n")
        f.write("**红线：** 不优化首裂/峰值 · 不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseT_T0|T1|T2/` + `PhaseT/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 硬门对照\n\n")
        f.write("| 构型 | c01_net | G1 ATTACH | G2 net>=0 | G3 hop1 | G4 hop2 | G5 proxy | ALL |\n")
        f.write("|------|--------:|-----------|-----------|---------|---------|----------|-----|\n")
        for r in results:
            f.write("| %s | %.3e | %s | %s | %s | %s | %s | %s |\n" % (
                r["tag"], r["c01_net"],
                r["G1_ATTACH_outward"], r["G2_cross01_net_ge0"],
                r["G3_hop1_no_first_cancel"], r["G4_to_hop2"],
                r["G5_proxy0"], "YES" if r["all_pass"] else "NO"))
        f.write("\n## 2. hop abs_ux @ first_break\n\n")
        f.write("| 构型 | hop0 | hop1 | hop2 |\n|------|-----:|-----:|-----:|\n")
        for r in results:
            f.write("| %s | %.3e | %.3e | %.3e |\n" % (r["tag"], r["a0"], r["a1"], r["a2"]))
        f.write("\n## 3. 解释链落点\n\n")
        if t0_repro:
            f.write("T0 复现负净力。")
        if verdict == "LOAD_FORM_RECOVERED":
            f.write("成功构型证明断点在 **ATTACH force distribution / C2 形态**，而非 DEM 拓扑不可传。\n")
        elif verdict == "ALL_FORMS_FAIL":
            f.write("T1/T2 均失败 → 问题深入 **ATTACH 边界拓扑/力平衡**，不是简单重分配可解。\n")
        else:
            f.write("部分改善，需继续收紧运动学门。\n")
        f.write("\n## 4. 下一步\n\n")
        f.write("%s\n\n" % next_hint)
        f.write("---\n\n*Phase T boundary load form only. No M2.*\n")

    print("[PhaseT] verdict=%s" % verdict)
    for r in results:
        print("[PhaseT] %s c01_net=%.3e G2=%s ALL=%s" % (
            r["tag"], r["c01_net"], r["G2_cross01_net_ge0"], r["all_pass"]))
    print("[PhaseT] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
