#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase G compare: G0 vs G1 y-centering — gaps, cd symmetry, first_break."""
from __future__ import print_function

import os
import csv

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseG_Result.md")


def read_kv(path):
    d = {}
    if not os.path.isfile(path):
        return d
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] not in ("metric", "gate"):
                d[row[0]] = row[1]
    return d


def analyze(label):
    base = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG_%s" % label)
    before = read_kv(os.path.join(base, "report", "plate_gap_before.csv"))
    after = read_kv(os.path.join(base, "report", "plate_gap_after.csv"))
    yc = read_kv(os.path.join(base, "report", "y_center.csv"))
    fb = read_kv(os.path.join(base, "report", "first_break.csv"))
    met = read_kv(os.path.join(base, "report", "metrics.csv"))
    with open(os.path.join(base, "curve", "force_displacement.csv"), encoding="utf-8") as f:
        fd = list(csv.DictReader(f))
    first_bot = first_top = None
    for r in fd:
        if first_bot is None and int(r["cd_bot"]) > 0:
            first_bot = r
        if first_top is None and int(r["cd_top"]) > 0:
            first_top = r
    elastic = [r for r in fd if int(r["broken"]) == 0]
    last_el = elastic[-1] if elastic else fd[0]
    rt = abs(float(last_el["R_top"]))
    rb = abs(float(last_el["R_bot"]))
    return {
        "label": label,
        "y_center": yc.get("y_center_enable", ""),
        "y_shift": yc.get("y_shift", ""),
        "gap_top_before": before.get("gap_top0", ""),
        "gap_bot_before": before.get("gap_bot0", ""),
        "gap_top_after": after.get("gap_top0", ""),
        "gap_bot_after": after.get("gap_bot0", ""),
        "gap_delta_after": after.get("gap_delta", ""),
        "top_reachable": after.get("top_reachable", ""),
        "bot_reachable": after.get("bot_reachable", ""),
        "y_min_after": after.get("y_min", ""),
        "y_max_after": after.get("y_max", ""),
        "first_bot_disp": first_bot["disp"] if first_bot else "",
        "first_bot_cd": "%s/%s" % (first_bot["cd_top"], first_bot["cd_bot"]) if first_bot else "",
        "first_top_disp": first_top["disp"] if first_top else "NEVER",
        "first_top_cd": "%s/%s" % (first_top["cd_top"], first_top["cd_bot"]) if first_top else "",
        "elastic_cd": "%s/%s" % (last_el["cd_top"], last_el["cd_bot"]),
        "elastic_R_top": rt,
        "elastic_R_bot": rb,
        "elastic_R_ratio": (rb / rt) if rt > 1e-9 else float("inf"),
        "fb_r_over_Rd": float(fb.get("r_over_Rd", "nan")),
        "fb_my": float(fb.get("my", "nan")),
        "fb_step": fb.get("step", ""),
        "M1": met.get("PhaseG_overall", ""),
        "iface": met.get("iface_corridor_breaks", ""),
        "dem_breaks": met.get("dem_breaks", ""),
    }


def main():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)
    g0, g1 = analyze("G0"), analyze("G1")
    with open(os.path.join(OUT, "report", "summary.csv"), "w", newline="", encoding="utf-8") as f:
        fields = list(g0.keys())
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerow(g0)
        w.writerow(g1)

    gap_eq = abs(float(g1["gap_delta_after"])) < 1e-6
    both_reach = g1["top_reachable"] == "1" and g1["bot_reachable"] == "1"
    top_contacts = g1["first_top_disp"] != "NEVER"
    r_sym = g1["elastic_R_ratio"] < 2.0
    r_migrate = g1["fb_r_over_Rd"] + 0.05 < g0["fb_r_over_Rd"]
    m1_ok = g0["M1"] == "PASS" and g1["M1"] == "PASS"

    if gap_eq and both_reach and top_contacts and r_sym and m1_ok:
        if r_migrate:
            verdict = "PASS_SYMMETRY_AND_MIGRATION"
            meaning = "Y-centering equalized gaps, restored dual-side contact/reaction, and first_break moved inward."
        else:
            verdict = "PASS_SYMMETRY_PARTIAL_MIGRATION"
            meaning = "Y-centering fixed contact/reaction asymmetry; first_break end-bias may remain (free-surface etc.)."
    elif gap_eq and (top_contacts or both_reach) and m1_ok:
        verdict = "PASS_GAP_FIX_CONTACT_IMPROVED"
        meaning = "Gaps equalized / top reachable; check residual R asymmetry and r/Rd."
    else:
        verdict = "INCOMPLETE_OR_FAIL"
        meaning = "Y-centering did not deliver expected symmetry gates."

    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in [
            ("verdict", verdict),
            ("meaning", meaning),
            ("gap_equalized_G1", gap_eq),
            ("both_plates_reachable_G1", both_reach),
            ("top_contacts_in_run_G1", top_contacts),
            ("reaction_near_symmetric_G1", r_sym),
            ("rRd_migrated_inward", r_migrate),
            ("M1_both", m1_ok),
            ("G0_rRd", g0["fb_r_over_Rd"]),
            ("G1_rRd", g1["fb_r_over_Rd"]),
            ("G0_R_ratio", g0["elastic_R_ratio"]),
            ("G1_R_ratio", g1["elastic_R_ratio"]),
        ]:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase G: Y-centering / Equalize Plate Gaps\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**仅改：** G1 在 SC+clip 后对球做 `dy=-(ymin+ymax)/2`  \n")
        f.write("**冻结：** BAND=0.0125 · Projection · NEVER · CAP-N′ · Builder · Bond-led · kn/ramp/gap/Ft  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseG_G0|G1/` + `Result/BR2_Projection_PhaseG/`  \n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 对比\n\n")
        f.write("| 指标 | G0 | G1 |\n|------|---:|---:|\n")
        f.write("| y_shift | %s | %s |\n" % (g0["y_shift"], g1["y_shift"]))
        f.write("| gap_top/bot after | %s / %s | %s / %s |\n" % (
            g0["gap_top_after"], g0["gap_bot_after"], g1["gap_top_after"], g1["gap_bot_after"]))
        f.write("| gap_delta | %s | %s |\n" % (g0["gap_delta_after"], g1["gap_delta_after"]))
        f.write("| top/bot reachable | %s/%s | %s/%s |\n" % (
            g0["top_reachable"], g0["bot_reachable"], g1["top_reachable"], g1["bot_reachable"]))
        f.write("| first bot cd | %s @%s | %s @%s |\n" % (
            g0["first_bot_cd"], g0["first_bot_disp"], g1["first_bot_cd"], g1["first_bot_disp"]))
        f.write("| first top | %s | %s |\n" % (g0["first_top_disp"], g1["first_top_disp"]))
        f.write("| elastic cd_top/bot | %s | %s |\n" % (g0["elastic_cd"], g1["elastic_cd"]))
        f.write("| R_bot/R_top | **%.2f** | **%.2f** |\n" % (g0["elastic_R_ratio"], g1["elastic_R_ratio"]))
        f.write("| first_break r/Rd | **%.3f** | **%.3f** |\n" % (g0["fb_r_over_Rd"], g1["fb_r_over_Rd"]))
        f.write("| M1 | %s | %s |\n\n" % (g0["M1"], g1["M1"]))
        f.write("## 2. 结论边界\n\n")
        f.write("- 本 Phase 验证 Phase F 根因：y 不对称 → 接触/反力不对称。\n")
        f.write("- 不宣称 M2 PASS；不调 kn；不加宽 strip。\n\n")
        f.write("---\n\n*Phase G only.*\n")

    print("[PhaseG] verdict=%s" % verdict)
    print("[PhaseG] G0 r/Rd=%.3f Rratio=%.2f cd=%s" % (
        g0["fb_r_over_Rd"], g0["elastic_R_ratio"], g0["elastic_cd"]))
    print("[PhaseG] G1 r/Rd=%.3f Rratio=%.2f cd=%s gap_d=%s" % (
        g1["fb_r_over_Rd"], g1["elastic_R_ratio"], g1["elastic_cd"], g1["gap_delta_after"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
