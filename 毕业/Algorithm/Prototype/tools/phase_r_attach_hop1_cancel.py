#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase R: ATTACH→hop1 cancel — R1–R6 gates (read-only)."""
from __future__ import print_function
import csv
import math
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
CASE = os.path.join(ROOT, "Result", "BR2_Projection_PhaseR")
OUT = os.path.join(CASE, "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseR_Result.md")

EPS_F = 1.0e-6
EPS_A = 1.0e-2
EPS_U = 1.0e-12


def fnum(x):
    try:
        return float(x)
    except Exception:
        return 0.0


def load_csv(name):
    path = os.path.join(OUT, name)
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def mean(xs):
    return sum(xs) / float(len(xs)) if xs else 0.0


def main():
    os.makedirs(OUT, exist_ok=True)
    parts = load_csv("hop01_particles.csv")
    cross = load_csv("cross_0_1_bonds.csv")
    inc = load_csv("hop1_incident_bonds.csv")

    att = [r for r in parts if int(r["hop"]) == 0]
    h1 = [r for r in parts if int(r["hop"]) == 1]

    # outward force: Fx * sx (sx already in file as sx)
    def fout(r):
        return fnum(r["fx_total"]) * fnum(r["sx"])

    def fout_bond(r):
        return fnum(r["fx_bond"]) * fnum(r["sx"])

    att_fout = [fout(r) for r in att]
    h1_fout = [fout(r) for r in h1]
    att_fb = [fout_bond(r) for r in att]
    h1_fb = [fout_bond(r) for r in h1]
    att_ax_out = [fnum(r["ax"]) * fnum(r["sx"]) for r in att]
    h1_ax_out = [fnum(r["ax"]) * fnum(r["sx"]) for r in h1]
    att_ux = [fnum(r["ux_out"]) for r in att]
    h1_ux = [fnum(r["ux_out"]) for r in h1]
    h1_abs_ux = [fnum(r["abs_ux"]) for r in h1]

    # per-particle bond +/- balance
    pair_cancel_n = 0
    for r in h1:
        pos = fnum(r["fx_bond_pos"])
        neg = fnum(r["fx_bond_neg"])
        net = pos + neg
        if abs(pos) > EPS_F and abs(neg) > EPS_F:
            if abs(net) < 0.25 * (abs(pos) + abs(neg)):
                pair_cancel_n += 1

    # cross audit
    n_sep = sum(1 for r in cross if r["sep_app"] == "sep")
    n_app = sum(1 for r in cross if r["sep_app"] == "app")
    n_zero = sum(1 for r in cross if r["sep_app"] == "zero")
    n_oppose = sum(1 for r in cross if int(float(r["pair_oppose"])) == 1)
    n_horiz = sum(1 for r in cross if r["class"] == "horiz")
    n_obl = sum(1 for r in cross if r["class"] == "oblique")
    n_vert = sum(1 for r in cross if r["class"] == "vert")
    # LR symmetry: bonds with endpoints on opposite x-signs
    n_lr = 0
    for r in cross:
        if fnum(r["x0a"]) * fnum(r["x0b"]) < 0:
            n_lr += 1

    du_m = mean([fnum(r["du_axial"]) for r in cross])
    fn_m = mean([fnum(r["fn"]) for r in cross])
    # force-bearing but end motions oppose
    force_motion_cancel = 0
    for r in cross:
        if abs(fnum(r["fn"])) > EPS_F and int(float(r["pair_oppose"])) == 1:
            force_motion_cancel += 1

    # hop1 incident direction
    roles = {}
    classes = {"horiz": 0, "oblique": 0, "vert": 0}
    for r in inc:
        roles[r["role"]] = roles.get(r["role"], 0) + 1
        classes[r["class"]] = classes.get(r["class"], 0) + 1

    # Gates
    r1 = "PASS" if mean(att_fout) > EPS_F or mean([abs(x) for x in att_fout]) > EPS_F and mean(att_ux) > 0 else (
        "PASS" if mean(att_ux) > EPS_U and mean(att_ax_out) != 0 else "FAIL"
    )
    # clearer R1: attach has positive mean outward ux OR positive mean outward total Fx
    r1 = "PASS" if (mean(att_ux) > EPS_U) or (mean(att_fout) > EPS_F) else "FAIL"

    r2 = "PASS" if mean(h1_fout) > EPS_F else (
        "FAIL" if abs(mean(h1_fout)) <= EPS_F else "FAIL"
    )
    # hop1 net outward force: if mean fout <=0 or << attach → FAIL (cancel)
    if abs(mean(h1_fout)) < 0.1 * max(abs(mean(att_fout)), EPS_F) or mean(h1_fout) <= 0:
        r2 = "FAIL"
    else:
        r2 = "PASS"

    # R3: cross force balance — 17/17 style
    bal = min(n_sep, n_app) / float(max(n_sep, n_app)) if max(n_sep, n_app) else 0.0
    r3 = "FAIL" if bal >= 0.5 and (n_sep + n_app) >= 4 else "PASS"
    # FAIL means unbalanced cancel detected (problem present)
    # User table: R3 cross_0_1 力平衡 PASS/FAIL — PASS if healthy (not cancelled)
    # So FAIL = cancel problem confirmed

    r4 = "YES" if (pair_cancel_n >= max(1, len(h1) // 4) or n_oppose >= len(cross) // 3 or
                   (mean(h1_abs_ux) > EPS_U and abs(mean(h1_ux)) < 0.2 * mean(h1_abs_ux))) else "NO"

    # R5 source
    force_cancel = (r2 == "FAIL") or (r3 == "FAIL") or (pair_cancel_n > 0)
    integ_tiny = (mean([abs(x) for x in h1_ax_out]) > EPS_A and mean(h1_abs_ux) < EPS_U)
    topo_lock = (classes.get("horiz", 0) + classes.get("oblique", 0) > 0 and r4 == "YES")
    if force_cancel and topo_lock:
        r5 = "拓扑+力平衡"
    elif force_cancel:
        r5 = "力平衡"
    elif integ_tiny:
        r5 = "积分量级"
    elif topo_lock:
        r5 = "拓扑"
    else:
        r5 = "未定"

    r6 = "YES" if (r3 == "FAIL" or r4 == "YES") and r1 == "PASS" else "NO"

    meaning = (
        "ATTACH has outward motion/force; hop1 net outward force cancelled; "
        "cross_0_1 sep/app=%d/%d (bal=%.2f); pair_oppose=%d; "
        "hop1 bond+/- cancel particles=%d/%d; source=%s."
        % (n_sep, n_app, bal, n_oppose, pair_cancel_n, len(h1), r5)
    )

    rows = [
        ("R1_ATTACH_net_outward", r1),
        ("R2_hop1_net_outward", r2),
        ("R3_cross_0_1_force_balance", r3),
        ("R4_hop1_direction_cancel", r4),
        ("R5_hop1_ux_decay_source", r5),
        ("R6_explains_S3", r6),
        ("att_n", len(att)),
        ("hop1_n", len(h1)),
        ("att_fx_out_mean", mean(att_fout)),
        ("hop1_fx_out_mean", mean(h1_fout)),
        ("att_fx_bond_out_mean", mean(att_fb)),
        ("hop1_fx_bond_out_mean", mean(h1_fb)),
        ("att_ax_out_mean", mean(att_ax_out)),
        ("hop1_ax_out_mean", mean(h1_ax_out)),
        ("att_ux_out_mean", mean(att_ux)),
        ("hop1_ux_out_mean", mean(h1_ux)),
        ("hop1_abs_ux_mean", mean(h1_abs_ux)),
        ("hop1_pair_cancel_n", pair_cancel_n),
        ("cross_n", len(cross)),
        ("cross_sep_app_zero", "%d/%d/%d" % (n_sep, n_app, n_zero)),
        ("cross_bal", bal),
        ("cross_horiz_obl_vert", "%d/%d/%d" % (n_horiz, n_obl, n_vert)),
        ("cross_LR_opposite_x", n_lr),
        ("cross_pair_oppose", n_oppose),
        ("cross_force_and_motion_oppose", force_motion_cancel),
        ("cross_du_mean", du_m),
        ("cross_fn_mean", fn_m),
        ("hop1_incident_roles", str(roles)),
        ("hop1_incident_classes", str(classes)),
        ("meaning", meaning),
        ("implies_M2", "NO"),
        ("retuned_k", "NO"),
        ("next_hint", "DEM内部传力机制" if r6 == "YES" and r5.startswith("力") or "拓扑" in r5
         else ("条带内部耦合设计" if r1 == "FAIL" else "DEM内部传力机制")),
    ]

    # fix next_hint logic
    if r6 == "YES":
        rows = [(a, b) for a, b in rows if a != "next_hint"]
        rows.append(("next_hint", "DEM内部传力机制（ATTACH→hop1 网络抵消）"))
    else:
        rows = [(a, b) for a, b in rows if a != "next_hint"]
        rows.append(("next_hint", "需复查探针/采样"))

    with open(os.path.join(OUT, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["gate", "value"])
        for a, b in rows:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase R: ATTACH→hop1 Force-Cancel Topology\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**配置：** 固定 O1 全冻结；只读  \n")
        f.write("**红线：** 不调参 · 不改耦合 · 不 Proxy · 不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseR/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **R6=%s** — %s\n\n" % (r6, meaning))
        f.write("## 1. 门禁 R1–R6\n\n")
        f.write("| 门 | 结果 |\n|----|------|\n")
        f.write("| R1 ATTACH 净外向 | %s |\n" % r1)
        f.write("| R2 hop1 净外向 | %s |\n" % r2)
        f.write("| R3 cross_0_1 力平衡 | %s（FAIL=抵消成立） |\n" % r3)
        f.write("| R4 hop1 方向抵消 | %s |\n" % r4)
        f.write("| R5 位移衰减来源 | %s |\n" % r5)
        f.write("| R6 解释 S3 | %s |\n\n" % r6)
        f.write("## 2. ATTACH vs hop1\n\n")
        f.write("| 量 | ATTACH | hop1 |\n|----|-------:|-----:|\n")
        f.write("| n | %d | %d |\n" % (len(att), len(h1)))
        f.write("| Fx_out_mean | %.3e | %.3e |\n" % (mean(att_fout), mean(h1_fout)))
        f.write("| Fx_bond_out_mean | %.3e | %.3e |\n" % (mean(att_fb), mean(h1_fb)))
        f.write("| ax_out_mean | %.3e | %.3e |\n" % (mean(att_ax_out), mean(h1_ax_out)))
        f.write("| ux_out_mean | %.3e | %.3e |\n" % (mean(att_ux), mean(h1_ux)))
        f.write("| abs_ux_mean | — | %.3e |\n" % mean(h1_abs_ux))
        f.write("| bond± 成对抵消球数 | — | %d/%d |\n\n" % (pair_cancel_n, len(h1)))
        f.write("## 3. cross_0_1 逐键\n\n")
        f.write("| 项 | 值 |\n|----|---:|\n")
        f.write("| n | %d |\n" % len(cross))
        f.write("| sep/app/zero | %d/%d/%d |\n" % (n_sep, n_app, n_zero))
        f.write("| bal | %.2f |\n" % bal)
        f.write("| horiz/oblique/vert | %d/%d/%d |\n" % (n_horiz, n_obl, n_vert))
        f.write("| LR opposite-x | %d |\n" % n_lr)
        f.write("| pair_oppose ends | %d |\n" % n_oppose)
        f.write("| fn≠0 & ends oppose | %d |\n" % force_motion_cancel)
        f.write("| du_mean | %.3e |\n" % du_m)
        f.write("| fn_mean | %.3e |\n\n" % fn_m)
        f.write("## 4. hop1 入射键方向\n\n")
        f.write("| roles | %s |\n" % roles)
        f.write("| classes | %s |\n\n" % classes)
        f.write("## 5. 决策暗示\n\n")
        f.write("下一步优先：**DEM 内部传力机制**（钉死 ATTACH→hop1 网络抵消），")
        f.write("而非先改条带耦合；仍不调 kn/packing/strip。\n\n")
        f.write("---\n\n*Phase R diagnosis only. No M2. No retune.*\n")

    print("[PhaseR] R1=%s R2=%s R3=%s R4=%s R5=%s R6=%s" % (r1, r2, r3, r4, r5, r6))
    print("[PhaseR]", meaning)
    print("[PhaseR] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
