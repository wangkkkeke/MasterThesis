#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase X: ATTACH-hop1 rearrange gates (no M2)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseX", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseX_Result.md")
CASES = ["X0", "X1"]


def kv(path):
    d = {}
    if not os.path.isfile(path):
        return d
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] not in ("metric", "gate"):
                d[row[0]] = row[1]
    return d


def rows(path):
    if not os.path.isfile(path):
        return []
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fnum(x):
    try:
        return float(x)
    except Exception:
        return 0.0


def load_case(tag):
    base = os.path.join(ROOT, "Result", "BR2_Projection_PhaseX_%s" % tag, "report")
    return {
        "tag": tag,
        "met": kv(os.path.join(base, "metrics.csv")),
        "led": rows(os.path.join(base, "x_edge_ledger.csv")),
        "topo": rows(os.path.join(base, "bond_topology.csv")),
        "fm": kv(os.path.join(base, "force_matrix_summary.csv")),
        "proxy": int(float(kv(os.path.join(base, "metrics.csv")).get("n_proxy", "1"))),
    }


def evaluate(c):
    met = c["met"]
    led = c["led"]
    topo = c["topo"]
    n_rad = int(float(met.get("n_radial", 0)))
    n_alt = int(float(met.get("n_alt", 0)))
    fail_alt = int(float(met.get("fail_no_alt", 0)))
    n_hop1 = int(float(met.get("n_hop1", 0)))
    max_hop = int(float(met.get("max_hop", 0)))
    n_cut = int(float(met.get("n_spoke_cut", 0)))
    c01_n = sum(1 for r in topo if r.get("role") == "cross_0_1")
    c01_h = sum(1 for r in topo if r.get("role") == "cross_0_1" and r.get("class") == "horiz")
    n_alt_led = sum(1 for r in led if str(r.get("kind", "")).startswith("ALT"))
    n_rad_led = sum(1 for r in led if r.get("kind") == "RADIAL")
    n_drop = sum(1 for r in led if r.get("action") == "DROP")

    x1 = "PASS" if n_hop1 > 0 else "FAIL"
    x2 = "PASS" if max_hop >= 2 else "FAIL"
    x3 = "PASS" if (n_alt > 0 and n_drop > 0) else "FAIL"
    x4 = "PASS" if (c01_n > 0 and c01_h < 30) else "FAIL"
    if fail_alt:
        x5 = "NOT_RUN"
        overall = "FAIL_NO_ALT"
    elif not c.get("fm"):
        x5 = "NOT_RUN"
        overall = "TOPO_ONLY"
    else:
        net = fnum(c["fm"].get("cross_0_1_Fx_out_net", 0))
        x5 = "NET_OUT" if net >= 0 else "NET_IN"
        overall = "CONNECTED"

    if c["tag"] == "X0":
        x3 = "BASELINE"
        x4 = "BASELINE" if c01_h >= 30 else x4
        overall = "CENSUS"

    return {
        "X1_attach_hop1": x1,
        "X2_hop1_hop2": x2,
        "X3_alt_used": x3,
        "X4_not_all_radial": x4,
        "X5_cross01_net": x5,
        "overall": overall,
        "n_rad": n_rad or n_rad_led,
        "n_alt": n_alt or n_alt_led,
        "n_hop1": n_hop1,
        "max_hop": max_hop,
        "n_cut": n_cut,
        "n_drop": n_drop,
        "c01_n": c01_n,
        "c01_h": c01_h,
        "fail_alt": fail_alt,
        "proxy": c["proxy"],
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    cases = [load_case(t) for t in CASES]
    evs = [evaluate(c) for c in cases]
    e0, e1 = evs[0], evs[1]

    if e1["fail_alt"] or e1["n_alt"] == 0:
        causal = (
            "199 candidates contain 0 vert/oblique ATTACH-nonATTACH edges; "
            "all ATTACH-hop1 bonds are horiz radial. Cannot rearrange "
            "without new pairs. FAIL_NO_ALT."
        )
    elif e1["X5_cross01_net"] == "NET_OUT":
        causal = "alt ATTACH-hop1 edges flipped net outward — C1 path geometry supported"
    elif e1["overall"] == "CONNECTED" and e1["X5_cross01_net"] == "NET_IN":
        causal = "rearrange used alt edges but net still inward — C1 not cured"
    else:
        causal = "see gates"

    with open(os.path.join(OUT, "x_compare.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "case", "n_radial", "n_alt", "n_drop", "n_hop1", "max_hop",
            "c01_n", "c01_horiz", "X1", "X2", "X3", "X4", "X5", "overall",
        ])
        for c, e in zip(cases, evs):
            w.writerow([
                c["tag"], e["n_rad"], e["n_alt"], e["n_drop"], e["n_hop1"],
                e["max_hop"], e["c01_n"], e["c01_h"],
                e["X1_attach_hop1"], e["X2_hop1_hop2"], e["X3_alt_used"],
                e["X4_not_all_radial"], e["X5_cross01_net"], e["overall"],
            ])

    lines = [
        "# ADR027 — Phase X: ATTACH-hop1 Min Topology Rearrange",
        "",
        "**状态：** COMPLETE",
        "**日期：** 2026-08-13",
        "**配置：** 112 球、199 candidate=bond 冻结；X0 普查；X1 用现有周向/斜向边替换径向",
        "**红线：** 不新建 pair；不改 packing/kn/加载；不判 M2",
        "**OUT：** `Result/BR2_Projection_PhaseX_X0/` `..._X1/`",
        "",
        "---",
        "",
        "## 0. 因果句",
        "",
        "> %s" % causal,
        "",
        "## 1. 拓扑普查",
        "",
        "| | X0 | X1 |",
        "|---|---|---|",
        "| RADIAL ATTACH-nonATTACH | %d | %d |" % (e0["n_rad"], e1["n_rad"]),
        "| ALT vert/obl ATTACH-nonATTACH | %d | %d |" % (e0["n_alt"], e1["n_alt"]),
        "| DROP | %d | %d |" % (e0["n_drop"], e1["n_drop"]),
        "| hop1 / max_hop | %d / %d | %d / %d |" % (
            e0["n_hop1"], e0["max_hop"], e1["n_hop1"], e1["max_hop"]),
        "| cross_0_1 n / horiz | %d / %d | %d / %d |" % (
            e0["c01_n"], e0["c01_h"], e1["c01_n"], e1["c01_h"]),
        "",
        "## 2. 硬门 X1–X5",
        "",
        "| gate | X0 | X1 |",
        "|---|---|---|",
    ]
    for k in (
        "X1_attach_hop1", "X2_hop1_hop2", "X3_alt_used",
        "X4_not_all_radial", "X5_cross01_net", "overall",
    ):
        lines.append("| %s | %s | %s |" % (k, e0[k], e1[k]))
    lines += [
        "",
        "## 3. 结论",
        "",
        causal,
        "不补 packing。不判 M2。加载未跑（无替代边）。",
        "",
        "*Phase X rearrange. No M2.*",
        "",
    ]
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    with open(os.path.join(OUT, "x_verdict.txt"), "w", encoding="utf-8") as f:
        f.write(causal + "\n")
        f.write("X0=%s X1=%s\n" % (e0["overall"], e1["overall"]))
    print(causal)
    print("X0", e0["overall"], "X1", e1["overall"])
    print("wrote", DOC)


if __name__ == "__main__":
    main()
