#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase S: DEM force-topology verdict (BR2 matrix + SMOKE)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
BR2 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseS_BR2", "report")
SMOKE = os.path.join(ROOT, "Result", "BR2_Projection_PhaseS_SMOKE", "report")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseS", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseS_Result.md")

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


def main():
    os.makedirs(OUT, exist_ok=True)
    fm = kv(os.path.join(BR2, "force_matrix_summary.csv"))
    pl = kv(os.path.join(BR2, "path_loop_summary.csv"))
    sm = kv(os.path.join(SMOKE, "smoke_summary.csv"))

    c01_pos = fnum(fm.get("cross_0_1_Fx_out_pos", 0))
    c01_neg = fnum(fm.get("cross_0_1_Fx_out_neg", 0))
    c01_net = fnum(fm.get("cross_0_1_Fx_out_net", 0))
    w1_pos = fnum(fm.get("within_1_Fx_out_pos", 0))
    w1_neg = fnum(fm.get("within_1_Fx_out_neg", 0))
    w1_net = fnum(fm.get("within_1_Fx_out_net", 0))
    hop1_net = fnum(fm.get("hop1_bond_Fx_out_net", 0))

    c01_mag = abs(c01_pos) + abs(c01_neg)
    cancel_ratio = abs(c01_net) / c01_mag if c01_mag > EPS_F else 0.0
    # near-zero net while large +/- => classic cancel
    matrix_cancel = c01_mag > EPS_F and cancel_ratio < 0.15
    # strong opposing lobes (even if net not ~0): inward-dominated on hop1
    matrix_inward_block = (
        c01_mag > EPS_F and c01_net < 0.0 and abs(c01_neg) >= 0.8 * abs(c01_pos)
    )

    w1_h = int(float(pl.get("within_1_horiz", 0)))
    w1_v = int(float(pl.get("within_1_vert", 0)))
    w1_o = int(float(pl.get("within_1_oblique", 0)))
    w1_lr = int(float(pl.get("within_1_lr_opp", 0)))
    tri = int(float(pl.get("attach_h1_h1_triangles", 0)))
    cross_lr = int(float(pl.get("cross_0_1_lr_opp", 0)))

    # smoke: hop0 should move; hop1/center response
    u0 = fnum(sm.get("hop0_ux_out_mean", 0))
    u1 = fnum(sm.get("hop1_ux_out_mean", 0))
    u2 = fnum(sm.get("hop2_ux_out_mean", 0))
    a0 = abs(fnum(sm.get("hop0_abs_ux_mean", 0)))
    a1 = abs(fnum(sm.get("hop1_abs_ux_mean", 0)))
    a2 = abs(fnum(sm.get("hop2_abs_ux_mean", 0)))
    # center-bearing hops
    ucen = 0.0
    for k, v in sm.items():
        if k.endswith("_n_center") and int(float(v)) > 0:
            hop = k.replace("hop", "").replace("_n_center", "")
            ucen = max(ucen, abs(fnum(sm.get("hop%s_abs_ux_mean" % hop, 0))))

    smoke_attach_live = a0 > EPS_U or abs(u0) > EPS_U
    smoke_h1_live = a1 > EPS_U or abs(u1) > EPS_U
    smoke_deep_live = a2 > EPS_U or abs(u2) > EPS_U or ucen > EPS_U
    # transmission success: hop1 abs_ux not tiny vs attach
    smoke_transmits = smoke_attach_live and a1 > 0.05 * max(a0, EPS_U)

    # four-way verdict (priority: smoke vs BR2 matrix)
    if smoke_transmits and (matrix_cancel or matrix_inward_block or c01_net < 0):
        verdict = "BOUNDARY_LOAD_FORM"
        meaning = (
            "SMOKE (ATTACH outward pulse) transmits hop0->hop1->hop2 with same-sign "
            "abs_ux (%.3e->%.3e->%.3e). BR2 O1 at first_break: cross_0_1 Fx_out "
            "+/-/net=%.3e/%.3e/%.3e (inward-dominated on hop1). "
            "DEM topology can carry outward load; BR2 Projection/C2 boundary "
            "load form produces ATTACH->hop1 cancel/reversal."
            % (a0, a1, a2, c01_pos, c01_neg, c01_net)
        )
    elif smoke_attach_live and not smoke_transmits and (matrix_cancel or matrix_inward_block):
        verdict = "DEM_INTERNAL_TOPOLOGY"
        meaning = (
            "Local SMOKE cannot deliver net outward to hop1; BR2 force matrix "
            "shows ATTACH->hop1 oppose (net/|sum|=%.3f, net=%.3e). DEM internal "
            "force path / bond topology issue." % (cancel_ratio, c01_net)
        )
    elif (matrix_cancel or matrix_inward_block) and (w1_h + tri) > 0 and not smoke_transmits:
        verdict = "BOND_NEIGHBOR_TOPOLOGY"
        meaning = (
            "Cancel tied to current bond adjacency (within_1 H/V/O=%d/%d/%d, "
            "attach-h1-h1 triangles=%d); SMOKE also blocked."
            % (w1_h, w1_v, w1_o, tri)
        )
    elif (not smoke_transmits) and (not matrix_cancel) and (not matrix_inward_block):
        verdict = "DEEPER_DEM_KINEMATICS"
        meaning = (
            "SMOKE fails to transmit but force matrix net not classic +/- cancel; "
            "consider deeper DEM kinematics/BC."
        )
    else:
        if matrix_cancel or matrix_inward_block:
            verdict = "DEM_INTERNAL_TOPOLOGY"
            meaning = (
                "BR2 ATTACH->hop1 force oppose (pos=%.3e neg=%.3e net=%.3e); "
                "SMOKE transmit=%s." % (c01_pos, c01_neg, c01_net, smoke_transmits)
            )
        else:
            verdict = "INCONCLUSIVE"
            meaning = "Insufficient separation of mechanisms."

    if verdict == "DEM_INTERNAL_TOPOLOGY" and (w1_h >= 10 or tri >= 5):
        meaning += " Lateral within_1/triangles suggest bond-neighbor topology contribution."

    rows = [
        ("verdict", verdict),
        ("meaning", meaning),
        ("c01_Fx_out_pos", c01_pos),
        ("c01_Fx_out_neg", c01_neg),
        ("c01_Fx_out_net", c01_net),
        ("c01_cancel_ratio_net_over_sumabs", cancel_ratio),
        ("within1_Fx_out_pos", w1_pos),
        ("within1_Fx_out_neg", w1_neg),
        ("within1_Fx_out_net", w1_net),
        ("hop1_bond_Fx_out_net", hop1_net),
        ("matrix_cancel", "YES" if matrix_cancel else "NO"),
        ("matrix_inward_block", "YES" if matrix_inward_block else "NO"),
        ("within_1_horiz_vert_obl", "%d/%d/%d" % (w1_h, w1_v, w1_o)),
        ("within_1_lr_opp", w1_lr),
        ("cross_0_1_lr_opp", cross_lr),
        ("attach_h1_h1_triangles", tri),
        ("smoke_hop0_ux", u0),
        ("smoke_hop0_abs_ux", a0),
        ("smoke_hop1_ux", u1),
        ("smoke_hop1_abs_ux", a1),
        ("smoke_hop2_ux", u2),
        ("smoke_hop2_abs_ux", a2),
        ("smoke_attach_live", "YES" if smoke_attach_live else "NO"),
        ("smoke_transmits_to_hop1", "YES" if smoke_transmits else "NO"),
        ("smoke_deep_live", "YES" if smoke_deep_live else "NO"),
        ("implies_M2", "NO"),
        ("retuned_k", "NO"),
        ("product_default_changed", "NO"),
        ("next_action", {
            "DEM_INTERNAL_TOPOLOGY": "改 DEM 内部传力路径 / Neighbor-Bond Builder（非 kn/packing）",
            "BOUNDARY_LOAD_FORM": "改 Projection→DEM 边界施力方式（保持 DEM 拓扑）",
            "BOND_NEIGHBOR_TOPOLOGY": "改 Bond 邻接/建键拓扑",
            "DEEPER_DEM_KINEMATICS": "查 DEM 运动学/边界条件基础问题",
            "INCONCLUSIVE": "补采样后复判",
        }.get(verdict, "")),
    ]

    with open(os.path.join(OUT, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in rows:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase S: DEM Internal Force-Topology Diagnosis\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**配置：** BR2=固定 O1；SMOKE=同拓扑 ATTACH 外向脉冲  \n")
        f.write("**红线：** 不改产品默认 · 不调 packing/strip/kn/ks/加载 · 不做 M3/M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseS_BR2|SMOKE/` + `PhaseS/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 力矩阵（BR2 first_break）\n\n")
        f.write("| 项 | 值 |\n|----|---:|\n")
        f.write("| cross_0_1 Fx_out +/−/net | %.3e / %.3e / **%.3e** |\n" % (c01_pos, c01_neg, c01_net))
        f.write("| |net|/(|+|+|−|) | %.3f |\n" % cancel_ratio)
        f.write("| within_1 Fx_out +/−/net | %.3e / %.3e / %.3e |\n" % (w1_pos, w1_neg, w1_net))
        f.write("| hop1 bond Fx_out net | %.3e |\n\n" % hop1_net)
        f.write("## 2. 网络路径/回路\n\n")
        f.write("| within_1 H/V/O | %d/%d/%d |\n" % (w1_h, w1_v, w1_o))
        f.write("| within_1 LR-opp | %d |\n" % w1_lr)
        f.write("| cross_0_1 LR-opp | %d |\n" % cross_lr)
        f.write("| attach–h1–h1 triangles | %d |\n\n" % tri)
        f.write("## 3. SMOKE（仅 ATTACH 外向脉冲）\n\n")
        f.write("| hop | ux_out | abs_ux |\n|----:|-------:|-------:|\n")
        f.write("| 0 | %.3e | %.3e |\n" % (u0, a0))
        f.write("| 1 | %.3e | %.3e |\n" % (u1, a1))
        f.write("| 2 | %.3e | %.3e |\n\n" % (u2, a2))
        f.write("| smoke transmits to hop1 | %s |\n\n" % ("YES" if smoke_transmits else "NO"))
        f.write("## 4. 判据映射\n\n")
        f.write("| 结果 | 本判 |\n|------|------|\n")
        f.write("| 局部网络本身无法传递净外向力 | %s |\n" % ("YES" if verdict in ("DEM_INTERNAL_TOPOLOGY", "BOND_NEIGHBOR_TOPOLOGY") else "NO"))
        f.write("| smoke 能传但 BR2 不能 | %s |\n" % ("YES" if verdict == "BOUNDARY_LOAD_FORM" else "NO"))
        f.write("| 当前 Bond 拓扑抵消 | %s |\n" % ("YES" if "TOPOLOGY" in verdict else "partial"))
        f.write("| 换拓扑仍全抵消 | NOT_TESTED（本阶段单拓扑） |\n\n")
        f.write("## 5. 下一步\n\n")
        f.write("%s\n\n" % dict(rows).get("next_action", ""))
        f.write("---\n\n*Phase S diagnosis only. No mitigation experiments. No M2/M3.*\n")

    print("[PhaseS] verdict=%s" % verdict)
    try:
        print("[PhaseS] %s" % meaning)
    except UnicodeEncodeError:
        print("[PhaseS] %s" % meaning.encode("ascii", "replace").decode("ascii"))
    print("[PhaseS] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
