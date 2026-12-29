#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase O acceptance: O0 vs O1 ATTACH→hop1 FLIP + center horiz kinematics."""
from __future__ import print_function
import os
import sys
import csv

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))

# reuse Phase N analyzer
from phase_n_internal_kinematic_architecture import analyze

OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseO")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseO_Result.md")
O0 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseO_O0")
O1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseO_O1")


def fb_vtk(case_dir):
    fb = {}
    with open(os.path.join(case_dir, "report", "first_break.csv"), encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2:
                fb[row[0]] = row[1]
    step = int(float(fb["step"]))
    return "%06d" % step, fb


def main():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)
    v0, fb0 = fb_vtk(O0)
    v1, fb1 = fb_vtk(O1)
    o0 = analyze("O0", O0, v0)
    o1 = analyze("O1", O1, v1)

    def cross(case):
        for r in case["edge_stats"]:
            if r["name"] == "ATTACH→hop1":
                return r
        return {}

    c0, c1 = cross(o0), cross(o1)
    center0 = [b for b in o0["bond_rows"] if b["r_over_Rd"] < 0.20]
    center1 = [b for b in o1["bond_rows"] if b["r_over_Rd"] < 0.20]

    def cstat(bonds):
        if not bonds:
            return 0, 0, 0.0, 0.0
        n_sep = sum(1 for b in bonds if b["kin_dem"] > 0)
        n_app = sum(1 for b in bonds if b["kin_dem"] < 0)
        du = sum(b["du_dem"] for b in bonds) / float(len(bonds))
        fn = sum(b["fn"] for b in bonds) / float(len(bonds))
        return n_sep, n_app, du, fn

    s0, a0, du0, fn0 = cstat(center0)
    s1, a1, du1, fn1 = cstat(center1)

    flip0 = int(c0.get("n_flip") or 0)
    flip1 = int(c1.get("n_flip") or 0)
    n0 = int(c0.get("n") or 0)
    n1 = int(c1.get("n") or 0)

    improved_flip = flip1 < flip0
    center_better = (s1 > s0) or (du1 > du0 and du1 > 0) or (fn1 > fn0 and fn1 > 0)

    # Proxy gate from metrics
    def met(path):
        d = {}
        with open(os.path.join(path, "report", "metrics.csv"), encoding="utf-8") as f:
            for row in csv.reader(f):
                if len(row) >= 2:
                    d[row[0]] = row[1]
        return d

    m0, m1 = met(O0), met(O1)
    proxy_ok = int(float(m1.get("force_channel_proxy_gate", "0"))) == 0
    ch_on = int(float(m1.get("force_channel_enable", "0"))) == 1

    if ch_on and proxy_ok and (improved_flip or center_better):
        verdict = "PASS_PARTIAL"
        meaning = (
            "C2 force channel ran without Proxy map; ATTACH→hop1 and/or center "
            "kinematics improved vs O0 — not yet full center tension restore."
        )
    elif ch_on and proxy_ok:
        verdict = "FAIL_NO_KINEMATIC_GAIN"
        meaning = (
            "C2 force channel active and Proxy-clean, but ATTACH→hop1 FLIP / center "
            "horiz kinematics not improved vs O0 — channel form/scale insufficient."
        )
    else:
        verdict = "FAIL_SETUP"
        meaning = "Channel not enabled or Proxy gate failed."

    rows = [
        ("O0_fb_rRd", fb0.get("r_over_Rd")),
        ("O1_fb_rRd", fb1.get("r_over_Rd")),
        ("O0_ATTACH_hop1_n", n0),
        ("O1_ATTACH_hop1_n", n1),
        ("O0_ATTACH_hop1_du_fem", c0.get("du_fem_mean", "")),
        ("O1_ATTACH_hop1_du_fem", c1.get("du_fem_mean", "")),
        ("O0_ATTACH_hop1_du_dem", c0.get("du_dem_mean", "")),
        ("O1_ATTACH_hop1_du_dem", c1.get("du_dem_mean", "")),
        ("O0_ATTACH_hop1_n_flip", flip0),
        ("O1_ATTACH_hop1_n_flip", flip1),
        ("O0_center_sep_app", "%d/%d" % (s0, a0)),
        ("O1_center_sep_app", "%d/%d" % (s1, a1)),
        ("O0_center_du_dem", du0),
        ("O1_center_du_dem", du1),
        ("O0_center_fn_mean", fn0),
        ("O1_center_fn_mean", fn1),
        ("force_channel_enable_O1", m1.get("force_channel_enable")),
        ("force_channel_k_O1", m1.get("force_channel_k")),
        ("proxy_gate_O1", m1.get("force_channel_proxy_gate")),
        ("improved_flip", "YES" if improved_flip else "NO"),
        ("center_better", "YES" if center_better else "NO"),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_M2", "NO"),
        ("implies_Proxy", "NO"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in rows:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase O: C2 Force Channel Minimal Prototype\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**对照：** O0=G1 基线 · O1=G1+C2 力通道  \n")
        f.write("**红线：** 不改 kn/packing/strip；不对 deep 施 u/v；不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseO_O0|O1/` + `Result/BR2_Projection_PhaseO/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 机制\n\n")
        f.write("```text\nF_channel = k_ch * u_B_x   (仅 attach 球；等反向 → FEM 面节点)\n球仍 FREE 积分；deep 无位移/速度映射\n```\n\n")
        f.write("## 2. ATTACH→hop1\n\n")
        f.write("| 项 | O0 | O1 |\n|----|---:|---:|\n")
        f.write("| n | %s | %s |\n" % (n0, n1))
        f.write("| du_fem | %s | %s |\n" % (c0.get("du_fem_mean"), c1.get("du_fem_mean")))
        f.write("| du_dem | %s | %s |\n" % (c0.get("du_dem_mean"), c1.get("du_dem_mean")))
        f.write("| n_flip | **%s** | **%s** |\n\n" % (flip0, flip1))
        f.write("## 3. 盘心水平键 r<0.20\n\n")
        f.write("| 项 | O0 | O1 |\n|----|---:|---:|\n")
        f.write("| 分离/靠近 | %d/%d | %d/%d |\n" % (s0, a0, s1, a1))
        f.write("| du_dem_mean | %.3e | %.3e |\n" % (du0, du1))
        f.write("| fn_mean | %.3e | %.3e |\n\n" % (fn0, fn1))
        f.write("## 4. Proxy 门禁\n\n")
        f.write("| force_channel_enable | %s |\n" % m1.get("force_channel_enable"))
        f.write("| proxy_gate | %s (0=OK) |\n\n" % m1.get("force_channel_proxy_gate"))
        f.write("## 5. 总判\n\n")
        for a, b in rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n---\n\n*Phase O C2 prototype. No M2 claim.*\n")

    print("[PhaseO] verdict=%s flip %d→%d center_sep %d→%d" % (
        verdict, flip0, flip1, s0, s1))
    print("[PhaseO] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
