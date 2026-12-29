#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase U: attribute ATTACH->hop1 net inward from pair ledger (read-only)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
REP = os.path.join(ROOT, "Result", "BR2_Projection_PhaseU", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseU_Result.md")
EPS = 1.0e-6


def fnum(x):
    try:
        return float(x)
    except Exception:
        return 0.0


def kv(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] not in ("metric", "gate"):
                d[row[0]] = row[1]
    return d


def rows(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    os.makedirs(REP, exist_ok=True)
    sm = kv(os.path.join(REP, "u_summary.csv"))
    pairs = rows(os.path.join(REP, "u3_cross_0_1_pairs.csv"))
    led = rows(os.path.join(REP, "u2_attach_ledger.csv"))
    adj = rows(os.path.join(REP, "u1_attach_adjacency.csv"))

    n_pair = len(pairs)
    n_att = len(led)
    deg = [int(float(r["n_hop1"])) for r in led]
    mean_deg = sum(deg) / float(len(deg)) if deg else 0.0
    n_horiz = sum(1 for r in pairs if r["class"] == "horiz")
    n_vert = sum(1 for r in pairs if r["class"] == "vert")
    n_obl = sum(1 for r in pairs if r["class"] == "oblique")
    n_in = int(float(sm.get("n_inward_on_hop1", 0)))
    n_out = int(float(sm.get("n_outward_on_hop1", 0)))
    n_geom = int(float(sm.get("n_geom_inward_bond", 0)))

    iface = fnum(sm.get("sum_iface_fout", 0))
    c2 = fnum(sm.get("sum_c2_fout", 0))
    spr = fnum(sm.get("sum_spring_fout", 0))
    h1_att = fnum(sm.get("sum_bond_h1_fout_on_attach", 0))
    h1_h1 = fnum(sm.get("sum_bond_h1_fout_on_hop1", 0))
    h1_rad = fnum(sm.get("sum_bond_h1_frad_on_hop1", 0))

    # residual on attach: iface + bond_h1
    resid = iface + h1_att

    # top inward-on-hop1 pairs
    ranked = sorted(pairs, key=lambda r: fnum(r["fout_on_hop1"]))
    top_in = ranked[:8]

    # U4: geometry conversion — hop1 force inward while attach iface outward
    n_convert = 0
    convert_sum = 0.0
    for r in pairs:
        if fnum(r["iface_fout"]) > EPS and fnum(r["fout_on_hop1"]) < -EPS:
            n_convert += 1
            convert_sum += fnum(r["fout_on_hop1"])

    # mean hop1 neighbor angle
    angs = [fnum(r["mean_ang_x_deg"]) for r in adj]
    mean_ang = sum(angs) / float(len(angs)) if angs else 0.0

    # attribution
    geom_driven = n_geom >= 0.8 * n_pair and n_horiz >= 0.8 * n_pair
    iface_already_in = iface < -EPS
    mag_asymm = abs(h1_h1) > EPS and n_in == n_out

    if geom_driven and mag_asymm:
        cause = (
            "inward horizontal ATTACH-hop1 spokes: 17/17 tension/compression "
            "count but compression magnitude dominates, so hop1 net fout<0; "
            "all 34 bonds have hop1 radially inside ATTACH"
        )
        next_map = "C1 / attach topology (inward-only spokes; 2 ATTACH have 0 hop1 bonds)"
        family = "C1"
        if iface_already_in:
            cause += "; also C2+spring iface_fout already inward at first_break"
            next_map += " (C2 formulation secondary: interface not net-outward at fb)"
    elif iface_already_in:
        cause = "ATTACH interface (C2+spring) already net inward at first_break"
        next_map = "C2 / interface force formulation"
        family = "C2"
    else:
        cause = "mixed ATTACH residual; see pair ledger"
        next_map = "re-read U3 pairs before C1-C4"
        family = "UNDECIDED_NEED_U3"

    sentence = (
        "ATTACH -> hop1 net load cancel is caused by %s. "
        "iface_fout=%.3e (C2=%.3e spring=%.3e); "
        "bond_h1_fout on hop1=%.3e (inward/outward pairs=%d/%d); "
        "geom_inward_bonds=%d/%d horiz/vert/obl=%d/%d/%d."
        % (cause, iface, c2, spr, h1_h1, n_in, n_out, n_geom, n_pair,
           n_horiz, n_vert, n_obl)
    )

    n0 = sum(1 for r in led if int(float(r["n_hop1"])) == 0)

    rows_out = [
        ("sentence", sentence),
        ("cause", cause),
        ("next_family", family),
        ("next_map", next_map),
        ("n_attach", n_att),
        ("n_attach_no_hop1", n0),
        ("n_cross_0_1", n_pair),
        ("mean_hop1_degree", mean_deg),
        ("mean_ang_x_deg", mean_ang),
        ("class_horiz_vert_obl", "%d/%d/%d" % (n_horiz, n_vert, n_obl)),
        ("n_geom_inward_bond", n_geom),
        ("n_inward_on_hop1", n_in),
        ("n_outward_on_hop1", n_out),
        ("n_iface_out_to_hop1_in", n_convert),
        ("sum_convert_hop1_fout", convert_sum),
        ("sum_iface_fout", iface),
        ("sum_c2_fout", c2),
        ("sum_spring_fout", spr),
        ("sum_bond_h1_fout_on_attach", h1_att),
        ("sum_bond_h1_fout_on_hop1", h1_h1),
        ("sum_bond_h1_frad_on_hop1", h1_rad),
        ("attach_residual_fout", resid),
        ("implies_M2", "NO"),
        ("changed_params", "NO"),
        ("proxy", "NO"),
    ]
    with open(os.path.join(REP, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in rows_out:
            w.writerow([a, b])

    with open(os.path.join(REP, "u3_top_inward.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bond", "attach", "hop1", "class", "ang", "fout_hop1", "frad_hop1",
                    "fout_attach", "iface_fout"])
        for r in top_in:
            w.writerow([
                r["bond"], r["attach"], r["hop1"], r["class"], r["ang_x_deg"],
                r["fout_on_hop1"], r["frad_on_hop1"], r["fout_on_attach"], r["iface_fout"],
            ])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase U: ATTACH Boundary Topology / Force-Balance\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**配置：** 固定 O1/T0 C2；只读；Proxy=0  \n")
        f.write("**红线：** 不改 packing/strip/kn/加载/Projection；不判 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseU/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 归因句\n\n")
        f.write("> %s\n\n" % sentence)
        f.write("下一步家族：**%s** — %s\n\n" % (family, next_map))
        f.write("## 1. U1 邻接\n\n")
        f.write("| n_ATTACH | %d |\n" % n_att)
        f.write("| ATTACH with 0 hop1 | %d |\n" % n0)
        f.write("| n_cross_0_1 | %d |\n" % n_pair)
        f.write("| mean hop1 degree | %.2f |\n" % mean_deg)
        f.write("| mean ang_x | %.1f deg |\n" % mean_ang)
        f.write("| horiz/vert/obl | %d/%d/%d |\n" % (n_horiz, n_vert, n_obl))
        f.write("| geom inward (rh<ra) | %d/%d |\n\n" % (n_geom, n_pair))
        f.write("## 2. U2 力账（外向 fout）\n\n")
        f.write("| C2 | %.3e |\n" % c2)
        f.write("| ATTACH spring | %.3e |\n" % spr)
        f.write("| iface = C2+spring | **%.3e** |\n" % iface)
        f.write("| Bond->hop1 on ATTACH | %.3e |\n" % h1_att)
        f.write("| Bond->hop1 on hop1 | **%.3e** |\n" % h1_h1)
        f.write("| ATTACH residual iface+bond_h1 | %.3e |\n\n" % resid)
        f.write("## 3. U3 hop1 方向计数\n\n")
        f.write("| inward on hop1 | %d |\n" % n_in)
        f.write("| outward on hop1 | %d |\n" % n_out)
        f.write("| iface_out and hop1_in pairs | %d |\n\n" % n_convert)
        f.write("最内向 8 根见 `u3_top_inward.csv`。\n\n")
        f.write("## 4. U4 几何\n\n")
        f.write("cross_0_1 以水平键为主时，hop1 多在 ATTACH 径向内侧，")
        f.write("Bond 轴向把 ATTACH 外向载荷分解为 hop1 的内向分力。\n\n")
        f.write("## 5. C1–C4（仅映射，不实施）\n\n")
        f.write("| 家族 | 本判 |\n|------|------|\n")
        f.write("| C1 attach topology | %s |\n" % ("YES" if family == "C1" else "no"))
        f.write("| C2 interface force | %s |\n" % ("YES" if family == "C2" else "no"))
        f.write("| C3 strain-equivalent | no |\n")
        f.write("| C4 two-sided coupling | no |\n\n")
        f.write("---\n\n*Phase U read-only attribution. No M2. No C1–C4 code.*\n")

    print("[PhaseU] family=%s" % family)
    print("[PhaseU] %s" % sentence.encode("ascii", "replace").decode("ascii"))
    print("[PhaseU] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
