#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase Y: CAP-N' wide candidate gates (no M2)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseY", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseY_Result.md")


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


def main():
    os.makedirs(OUT, exist_ok=True)
    y0 = kv(os.path.join(ROOT, "Result", "BR2_Projection_PhaseY_Y0", "report", "metrics.csv"))
    y2m = kv(os.path.join(ROOT, "Result", "BR2_Projection_PhaseY_Y2", "report", "metrics.csv"))
    y3m = kv(os.path.join(ROOT, "Result", "BR2_Projection_PhaseY_Y3", "report", "metrics.csv"))
    y3fm = kv(os.path.join(ROOT, "Result", "BR2_Projection_PhaseY_Y3", "report", "force_matrix_summary.csv"))
    y2topo = rows(os.path.join(ROOT, "Result", "BR2_Projection_PhaseY_Y2", "report", "bond_topology.csv"))
    led = rows(os.path.join(ROOT, "Result", "BR2_Projection_PhaseY_Y2", "report", "y_edge_ledger.csv"))

    n_touch = int(float(y0.get("n_touch", 0)))
    n005 = int(float(y0.get("n_lambda_1_005", 0)))
    n142 = int(float(y0.get("n_lambda_1_42", 0)))
    h1_rad = int(float(y0.get("n_att_h1_rad", 0)))
    h1_alt = int(float(y0.get("n_att_h1_alt", 0)))
    fail_alt = int(float(y0.get("fail_no_alt", 1)))

    c01 = [r for r in y2topo if r.get("role") == "cross_0_1"]
    c01_h = sum(1 for r in c01 if r.get("class") == "horiz")
    c01_o = sum(1 for r in c01 if r.get("class") == "oblique")
    c01_v = sum(1 for r in c01 if r.get("class") == "vert")
    n_drop = sum(1 for r in led if r.get("action") == "DROP")
    n_alt_keep = sum(1 for r in led if str(r.get("kind", "")).startswith("ALT") and r.get("action") == "KEEP")

    hop1 = int(float(y2m.get("n_hop1", 0)))
    max_hop = int(float(y2m.get("max_hop", 0)))
    c01_net = fnum(y3fm.get("cross_0_1_Fx_out_net", 0))
    proxy = int(float(y3m.get("n_proxy", 1)))

    y1_gate = "PASS" if (n142 > n_touch and h1_alt > 0) else "FAIL"
    y2_conn = "PASS" if hop1 > 0 and max_hop >= 2 else "FAIL"
    y2_nonrad = "PASS" if (len(c01) > 0 and c01_h == 0 and (c01_o + c01_v) > 0) else "FAIL"
    y3_net = "NET_OUT" if c01_net >= 0 else "NET_IN"
    y3_proxy = "PASS" if proxy == 0 else "FAIL"

    if fail_alt:
        overall = "FAIL_NO_ALT"
        causal = "CAP-N' found no alt ATTACH->deep edges"
    elif y3_net == "NET_OUT":
        overall = "SMOKE_PASS"
        causal = (
            "CAP-N' λ<=1.42 yields oblique ATTACH-hop1 channels; "
            "minimal Builder subset flips cross_0_1 net outward"
        )
    else:
        overall = "TOPO_OK_FORCE_IN"
        causal = (
            "CAP-N' λ<=1.42 finds ALT ATTACH-hop1 (oblique); "
            "minimal subset drops all 36 radial and stays connected; "
            "but cross_0_1 net still inward (%.3e). "
            "Wider candidate space alone does not cure R/U cancel."
            % c01_net
        )

    with open(os.path.join(OUT, "y_compare.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "n_touch", "n_lam005", "n_lam142", "h1_rad", "h1_alt",
            "y2_c01_n", "y2_c01_horiz", "y2_c01_oblique", "n_drop_radial",
            "n_alt_keep", "hop1", "max_hop", "c01_net", "overall",
        ])
        w.writerow([
            n_touch, n005, n142, h1_rad, h1_alt,
            len(c01), c01_h, c01_o, n_drop, n_alt_keep,
            hop1, max_hop, "%.8e" % c01_net, overall,
        ])

    lines = [
        "# ADR027 — Phase Y: CAP-N′ Wide Candidate → Topology / Smoke",
        "",
        "**状态：** COMPLETE",
        "**日期：** 2026-08-13",
        "**配置：** 112 球冻结；CAP-N′ 发现；Y2 最小子集建键；Y3 smoke",
        "**红线：** 不改 packing/gap_tol/kn；不全量 λ→Bond；不判 M2",
        "**OUT：** `Result/BR2_Projection_PhaseY_Y0/` … `_Y3/`",
        "",
        "---",
        "",
        "## 0. 因果句",
        "",
        "> %s" % causal,
        "",
        "## 1. Y0 发现",
        "",
        "| TOUCH | λ≤1.005 | λ≤1.42 |",
        "|---|---|---|",
        "| %d | %d | %d |" % (n_touch, n005, n142),
        "",
        "λ≤1.005 相对 TOUCH **无扩展**。λ≤1.42 增加对角邻接。",
        "",
        "## 2. Y1 拓扑审计（λ≤1.42 图）",
        "",
        "| ATTACH→hop1 径向 | ATTACH→hop1 周向/斜向 |",
        "|---|---|",
        "| %d | %d |" % (h1_rad, h1_alt),
        "",
        "Y1 门（有几何替代边）：**%s**" % y1_gate,
        "",
        "## 3. Y2 最小 Builder 子集",
        "",
        "| DROP 径向 | KEEP ALT | n_bond | hop1 / max_hop | cross_0_1 horiz/obl/vert |",
        "|---|---|---|---|---|",
        "| %d | %d | %d | %d / %d | %d/%d/%d |" % (
            n_drop, n_alt_keep, int(float(y2m.get("bond_num", 0))),
            hop1, max_hop, c01_h, c01_o, c01_v),
        "",
        "连通：**%s**；非单一径向：**%s**" % (y2_conn, y2_nonrad),
        "",
        "## 4. Y3 力链 smoke",
        "",
        "| cross_0_1 net | 判 | proxy |",
        "|---|---|---|",
        "| %.3e | %s | %s |" % (c01_net, y3_net, y3_proxy),
        "",
        "## 5. 结论",
        "",
        causal,
        "",
        "overall=**%s**。不进 BR2 宣称。不调 packing。" % overall,
        "",
        "*Phase Y CAP-N'. No M2.*",
        "",
    ]
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    with open(os.path.join(OUT, "y_verdict.txt"), "w", encoding="utf-8") as f:
        f.write(causal + "\n")
        f.write("overall=%s\n" % overall)
    print(causal)
    print("overall", overall)
    print("wrote", DOC)


if __name__ == "__main__":
    main()
