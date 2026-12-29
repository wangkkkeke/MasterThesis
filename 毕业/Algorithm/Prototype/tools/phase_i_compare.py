#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase I compare: I0 (G1) vs I1 (outer immortal r/Rd>=0.55)."""
from __future__ import print_function

import os
import csv

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseI_Result.md")
M2 = 0.40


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
    base = os.path.join(ROOT, "Result", "BR2_Projection_PhaseI_%s" % label)
    fb = read_kv(os.path.join(base, "report", "first_break.csv"))
    met = read_kv(os.path.join(base, "report", "metrics.csv"))
    yc = read_kv(os.path.join(base, "report", "y_center.csv"))
    with open(os.path.join(base, "curve", "force_displacement.csv"), encoding="utf-8") as f:
        fd = list(csv.DictReader(f))
    elastic = [r for r in fd if int(r["broken"]) == 0]
    last_el = elastic[-1] if elastic else fd[0]
    rt = abs(float(last_el["R_top"]))
    rb = abs(float(last_el["R_bot"]))
    rRd = float(fb.get("r_over_Rd", "nan"))
    return {
        "label": label,
        "outer_immortal": met.get("outer_immortal", yc.get("outer_immortal", "")),
        "y_shift": yc.get("y_shift", ""),
        "fb_r_over_Rd": rRd,
        "fb_mx": float(fb.get("mx", "nan")),
        "fb_my": float(fb.get("my", "nan")),
        "fb_step": fb.get("step", ""),
        "fb_bond": fb.get("bond_id", ""),
        "M1": met.get("PhaseI_overall", ""),
        "iface": met.get("iface_corridor_breaks", ""),
        "dem_breaks": met.get("dem_breaks", ""),
        "elastic_cd": "%s/%s" % (last_el["cd_top"], last_el["cd_bot"]),
        "elastic_R_ratio": (rb / rt) if rt > 1e-9 else float("inf"),
        "m2_band": rRd <= M2,
    }


def main():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)
    i0, i1 = analyze("I0"), analyze("I1")
    with open(os.path.join(OUT, "report", "summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(i0.keys()))
        w.writeheader()
        w.writerow(i0)
        w.writerow(i1)

    migrated = i1["fb_r_over_Rd"] + 0.05 < i0["fb_r_over_Rd"]
    centerish = i1["fb_r_over_Rd"] <= M2
    m1_ok = i0["M1"] == "PASS" and i1["M1"] == "PASS"

    if centerish and m1_ok:
        verdict = "PASS_MITIGATION_CENTERWARD"
        meaning = (
            "Outer-shell immortal moved first break into M2 center band; "
            "supports free-surface bonds as the preferential failure path."
        )
    elif migrated and m1_ok:
        verdict = "PASS_MITIGATION_PARTIAL"
        meaning = (
            "Outer immortal shifted first break inward vs I0 but not yet r/Rd<=0.40; "
            "free-surface path confirmed as major bias."
        )
    elif m1_ok and abs(i1["fb_r_over_Rd"] - i0["fb_r_over_Rd"]) < 0.05:
        verdict = "NO_MIGRATION"
        meaning = "Outer immortal did not move nucleation; free-surface Ft shell insufficient alone."
    else:
        verdict = "INCONCLUSIVE"
        meaning = "See metrics."

    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in [
            ("verdict", verdict),
            ("meaning", meaning),
            ("I0_rRd", i0["fb_r_over_Rd"]),
            ("I1_rRd", i1["fb_r_over_Rd"]),
            ("migrated_inward", migrated),
            ("I1_in_M2_band", centerish),
            ("M1_both", m1_ok),
            ("R_OUTER_IMM", 0.55),
        ]:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase I: Free-surface / Finite-domain Mitigation\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**基线：** Phase G G1（y 对心）  \n")
        f.write("**仅改：** I1 外缘键 `r/Rd≥0.55` → `Ft=FT_STRONG`（immortal shell）  \n")
        f.write("**冻结：** BAND · Projection · NEVER · CAP-N′ · kn/ramp/gap · y-center ON  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseI_I0|I1/` + `Result/BR2_Projection_PhaseI/`  \n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 对比\n\n")
        f.write("| 指标 | I0 (G1) | I1 (outer immortal) |\n|------|--------:|--------------------:|\n")
        f.write("| outer_immortal | %s | %s |\n" % (i0["outer_immortal"], i1["outer_immortal"]))
        f.write("| first_break r/Rd | **%.3f** | **%.3f** |\n" % (i0["fb_r_over_Rd"], i1["fb_r_over_Rd"]))
        f.write("| (mx,my) | (%.4f, %.4f) | (%.4f, %.4f) |\n" % (
            i0["fb_mx"], i0["fb_my"], i1["fb_mx"], i1["fb_my"]))
        f.write("| step | %s | %s |\n" % (i0["fb_step"], i1["fb_step"]))
        f.write("| M1 | %s | %s |\n" % (i0["M1"], i1["M1"]))
        f.write("| elastic R_bot/R_top | %.2f | %.2f |\n\n" % (i0["elastic_R_ratio"], i1["elastic_R_ratio"]))
        f.write("## 2. 判读\n\n")
        f.write("- 本 Phase **不是**改 kn/默认，而是检验：堵住自由面键后首裂是否内移。\n")
        f.write("- 若内移：强化 Phase H「外缘自由面优先路径」因果。\n")
        f.write("- 不宣称产品默认应 immortal 外缘；缓解策略产品化须另令。\n\n")
        f.write("---\n\n*Phase I mitigation trial only.*\n")

    print("[PhaseI] verdict=%s" % verdict)
    print("[PhaseI] I0 r/Rd=%.3f  I1 r/Rd=%.3f" % (i0["fb_r_over_Rd"], i1["fb_r_over_Rd"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
