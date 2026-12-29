#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase W: V0 vs W1 topology replacement gates (no M2)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseW", "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseW_Result.md")
CASES = ["V0", "W1"]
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


def rows(path):
    if not os.path.isfile(path):
        return []
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_case(tag):
    base = os.path.join(ROOT, "Result", "BR2_Projection_PhaseW_%s" % tag, "report")
    fm = kv(os.path.join(base, "force_matrix_summary.csv"))
    met = kv(os.path.join(base, "metrics.csv"))
    cen = kv(os.path.join(base, "v_center_summary.csv"))
    led = rows(os.path.join(base, "w_edge_ledger.csv"))
    topo = rows(os.path.join(base, "bond_topology.csv"))
    fb_step = int(float(met.get("first_break_step", "-1")))
    hop = {}
    path = os.path.join(base, "hop_layer.csv")
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as f:
            hrows = list(csv.DictReader(f))
        best = None
        best_d = 10 ** 9
        by = {}
        for r in hrows:
            s = int(float(r["step"]))
            by.setdefault(s, []).append(r)
            d = abs(s - fb_step) if fb_step >= 0 else s
            if d < best_d:
                best_d = d
                best = s
        for r in by.get(best, []):
            hop[int(float(r["hop"]))] = r
    # last pre-break cross_0_1 with n>0 (fn not yet cleared)
    pre = None
    hc_path = os.path.join(base, "hop_cross_bond.csv")
    if os.path.isfile(hc_path):
        with open(hc_path, encoding="utf-8") as f:
            hc = list(csv.DictReader(f))
        for r in hc:
            if r.get("edge") != "cross_0_1":
                continue
            s = int(float(r["step"]))
            n = int(float(r["n"]))
            if n <= 0:
                continue
            if fb_step >= 0 and s > fb_step:
                continue
            if fb_step >= 0 and s == fb_step:
                continue  # fb may already have broken spokes
            if pre is None or s > int(float(pre["step"])):
                pre = r
    return {
        "tag": tag,
        "base": base,
        "fm": fm,
        "met": met,
        "cen": cen,
        "led": led,
        "topo": topo,
        "hop": hop,
        "pre_c01": pre,
        "fb_step": fb_step,
        "proxy": int(float(met.get("n_proxy", "1"))),
    }


def evaluate(c):
    fm = c["fm"]
    hop = c["hop"]
    met = c["met"]
    cen = c["cen"]
    led = c["led"]
    topo = c["topo"]

    c01_net = fnum(fm.get("cross_0_1_Fx_out_net", 0))
    c01_n = int(float(fm.get("cross_0_1_n", 0)))
    # if fb cleared fn, use topo c01 count + pre-break hop_cross
    c01_topo = sum(1 for r in topo if r.get("role") == "cross_0_1")
    if c01_n <= 0 and c01_topo > 0:
        c01_n = c01_topo
    pre = c.get("pre_c01")
    pre_fn = fnum(pre["fn_mean"]) if pre else 0.0
    pre_n = int(float(pre["n"])) if pre else 0
    pre_app = int(float(pre["n_app"])) if pre else 0
    pre_sep = int(float(pre["n_sep"])) if pre else 0
    # if force net ~0 at fb, infer from pre-break: app+neg fn => NET_IN for these spokes
    if abs(c01_net) < 1.0e-9 and pre_n > 0:
        if pre_app > pre_sep or pre_fn < 0.0:
            c01_net = pre_fn * float(pre_n)  # proxy magnitude (signed compression)
            w5_note = "from_prebreak_hop_cross"
        elif pre_sep > pre_app or pre_fn > 0.0:
            c01_net = pre_fn * float(pre_n)
            w5_note = "from_prebreak_hop_cross"
        else:
            w5_note = "zero"
    else:
        w5_note = "force_matrix"
    n_hop1 = int(float(met.get("n_hop1", 0)))
    n_unreach = int(float(met.get("n_hop_unreach", 0)))
    max_hop = int(float(met.get("max_hop", 0)))
    n_cut = int(float(met.get("n_spoke_cut", 0)))
    n_keep = int(float(met.get("n_spoke_keep", 0)))
    ledger_ok = int(float(met.get("ledger_ok", "0")))

    def hu(h, key):
        r = hop.get(h)
        return fnum(r[key]) if r else 0.0

    u0 = hu(0, "ux_out_mean")
    a0 = hu(0, "abs_ux_mean")
    u1 = hu(1, "ux_out_mean")
    a1 = hu(1, "abs_ux_mean")
    u2 = hu(2, "ux_out_mean")
    a2 = hu(2, "abs_ux_mean")

    # topology from ledger / bond_topology
    n_S_drop = sum(1 for r in led if r.get("class") == "S" and r.get("action") == "DROP")
    n_S_keep = sum(1 for r in led if r.get("class") == "S" and r.get("action") == "KEEP")
    n_L = sum(1 for r in led if r.get("class") == "L")
    c01_horiz = sum(1 for r in topo if r.get("role") == "cross_0_1" and r.get("class") == "horiz")
    c01_other = sum(1 for r in topo if r.get("role") == "cross_0_1" and r.get("class") != "horiz")

    # W1 ATTACH->hop1 reachable
    w1 = "PASS" if n_hop1 > 0 else "FAIL"
    # W2 hop1->hop2
    w2 = "PASS" if max_hop >= 2 else "FAIL"
    # W3 cross_0_1 defined
    w3 = "PASS" if c01_n > 0 else "FAIL"
    # W4 not 34/36 single radial spoke structure
    # V0: ~36 horiz cross_0_1; W1 should have much fewer active S
    if c.get("tag") == "V0":
        w4 = "BASELINE" if c01_horiz >= 30 else "PASS"
    else:
        w4 = "PASS" if (n_S_keep <= 4 and c01_n > 0 and c01_n < 30) else "FAIL"
    # W5 net outward report (not auto pass/fail cure)
    if c01_n <= 0:
        w5 = "NO_CROSS"
    elif c01_net >= 0.0:
        w5 = "NET_OUT"
    else:
        w5 = "NET_IN"
    # W6 center
    du = fnum(cen.get("du_axial_mean", 0))
    n_sep = int(float(cen.get("n_sep", 0)))
    n_app = int(float(cen.get("n_app", 0)))
    n_ch = int(float(cen.get("n_center_horiz", 0)))
    if n_ch <= 0:
        w6 = "NO_CENTER"
    elif du > EPS_DU and n_sep > n_app:
        w6 = "SEP"
    elif du < -EPS_DU and n_app > n_sep:
        w6 = "APP"
    else:
        w6 = "MIXED"

    no_path = (n_hop1 <= 0) or (c01_n <= 0)
    if not ledger_ok and c.get("tag") == "W1":
        overall = "FAIL_LEDGER"
    elif no_path:
        overall = "FAIL_NO_PATH"
    else:
        overall = "CONNECTED"

    return {
        "W1_attach_hop1": w1,
        "W2_hop1_hop2": w2,
        "W3_cross01_defined": w3,
        "W4_not_single_spoke": w4,
        "W5_cross01_net": w5,
        "W6_center_sep_app": w6,
        "overall": overall,
        "c01_net": c01_net,
        "c01_n": c01_n,
        "w5_note": w5_note,
        "pre_fn": pre_fn,
        "pre_n": pre_n,
        "pre_app": pre_app,
        "pre_sep": pre_sep,
        "c01_horiz": c01_horiz,
        "c01_other": c01_other,
        "n_hop1": n_hop1,
        "n_unreach": n_unreach,
        "max_hop": max_hop,
        "n_cut": n_cut,
        "n_keep": n_keep,
        "n_S_drop": n_S_drop,
        "n_S_keep": n_S_keep,
        "n_L": n_L,
        "u0": u0, "a0": a0, "u1": u1, "a1": a1, "u2": u2, "a2": a2,
        "du": du, "n_sep": n_sep, "n_app": n_app, "n_ch": n_ch,
        "proxy": c["proxy"],
        "ledger_ok": ledger_ok,
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    cases = [load_case(t) for t in CASES]
    evs = [evaluate(c) for c in cases]
    e0, e1 = evs[0], evs[1]

    improved = (
        e1["overall"] == "CONNECTED"
        and e1["W1_attach_hop1"] == "PASS"
        and e1["W2_hop1_hop2"] == "PASS"
        and e1["W3_cross01_defined"] == "PASS"
        and e1["W4_not_single_spoke"] == "PASS"
        and e0["W5_cross01_net"] == "NET_IN"
        and e1["W5_cross01_net"] == "NET_OUT"
    )
    if e1["overall"] == "FAIL_NO_PATH":
        causal = (
            "W1 minimal keep failed connectivity; rule needs revision "
            "(not a force-result)"
        )
    elif e1["overall"] == "FAIL_LEDGER":
        causal = "W1 ledger invalid (keep_L/R missing)"
    elif improved:
        causal = (
            "reducing spoke multiplicity while keeping connectivity "
            "flipped cross_0_1 to net outward — C1 multiplicity supported"
        )
    elif (
        e1["overall"] == "CONNECTED"
        and e1["W4_not_single_spoke"] == "PASS"
        and e1["W5_cross01_net"] == "NET_IN"
    ):
        causal = (
            "W1 connected with 2 spokes (not 36) but remaining spokes still "
            "net inward/compression; C1 multiplicity alone does not cure"
        )
    else:
        causal = "see gates; no clean C1 cure claim"

    with open(os.path.join(OUT, "w_compare.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "case", "n_S_keep", "n_S_drop", "n_L", "n_hop1", "max_hop",
            "c01_n", "c01_net", "W1", "W2", "W3", "W4", "W5", "W6", "overall",
        ])
        for c, e in zip(cases, evs):
            w.writerow([
                c["tag"], e["n_S_keep"], e["n_S_drop"], e["n_L"],
                e["n_hop1"], e["max_hop"], e["c01_n"], "%.8e" % e["c01_net"],
                e["W1_attach_hop1"], e["W2_hop1_hop2"], e["W3_cross01_defined"],
                e["W4_not_single_spoke"], e["W5_cross01_net"],
                e["W6_center_sep_app"], e["overall"],
            ])

    lines = []
    lines.append("# ADR027 — Phase W: ATTACH Topology Replacement")
    lines.append("")
    lines.append("**状态：** COMPLETE")
    lines.append("**日期：** 2026-08-13")
    lines.append("**配置：** 固定 O1/T0；V0=全辐条；W1=每侧只留 1 根 min-r S 辐条")
    lines.append("**红线：** 不新建 199 candidate 外 pair；不改 packing/kn/加载；不判 M2")
    lines.append("**OUT：** `Result/BR2_Projection_PhaseW_V0/` `..._W1/`")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 0. 因果句")
    lines.append("")
    lines.append("> %s" % causal)
    lines.append("")
    lines.append("## 1. 拓扑差（ledger）")
    lines.append("")
    lines.append("| | V0 | W1 |")
    lines.append("|---|---|---|")
    lines.append("| S KEEP | %d | %d |" % (e0["n_S_keep"], e1["n_S_keep"]))
    lines.append("| S DROP | %d | %d |" % (e0["n_S_drop"], e1["n_S_drop"]))
    lines.append("| L KEEP | %d | %d |" % (e0["n_L"], e1["n_L"]))
    lines.append("| hop1 / max_hop | %d / %d | %d / %d |" % (
        e0["n_hop1"], e0["max_hop"], e1["n_hop1"], e1["max_hop"]))
    lines.append("| cross_0_1_n | %d | %d |" % (e0["c01_n"], e1["c01_n"]))
    lines.append("")
    lines.append("## 2. 硬门 W1–W6")
    lines.append("")
    lines.append("| gate | V0 | W1 |")
    lines.append("|---|---|---|")
    for k in (
        "W1_attach_hop1", "W2_hop1_hop2", "W3_cross01_defined",
        "W4_not_single_spoke", "W5_cross01_net", "W6_center_sep_app", "overall",
    ):
        lines.append("| %s | %s | %s |" % (k, e0[k], e1[k]))
    lines.append("")
    lines.append("## 3. 数值")
    lines.append("")
    lines.append("| | V0 | W1 |")
    lines.append("|---|---|---|")
    lines.append("| c01_net | %.3e (%s) | %.3e (%s) |" % (
        e0["c01_net"], e0.get("w5_note", ""),
        e1["c01_net"], e1.get("w5_note", "")))
    lines.append("| prebreak c01 n/fn/sep/app | %d / %.3e / %d/%d | %d / %.3e / %d/%d |" % (
        e0.get("pre_n", 0), e0.get("pre_fn", 0), e0.get("pre_sep", 0), e0.get("pre_app", 0),
        e1.get("pre_n", 0), e1.get("pre_fn", 0), e1.get("pre_sep", 0), e1.get("pre_app", 0)))
    lines.append("| hop0/1/2 ux | %.3e / %.3e / %.3e | %.3e / %.3e / %.3e |" % (
        e0["u0"], e0["u1"], e0["u2"], e1["u0"], e1["u1"], e1["u2"]))
    lines.append("| center du / sep/app | %.3e / %d/%d | %.3e / %d/%d |" % (
        e0["du"], e0["n_sep"], e0["n_app"], e1["du"], e1["n_sep"], e1["n_app"]))
    lines.append("| proxy | %d | %d |" % (e0["proxy"], e1["proxy"]))
    lines.append("")
    lines.append("## 4. 结论")
    lines.append("")
    lines.append(causal + "。")
    lines.append("不补 packing。不判 M2。")
    lines.append("")
    lines.append("*Phase W topology replacement. No M2.*")
    lines.append("")
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    with open(os.path.join(OUT, "w_verdict.txt"), "w", encoding="utf-8") as f:
        f.write(causal + "\n")
        f.write("V0=%s W1=%s\n" % (e0["overall"], e1["overall"]))
    print(causal)
    print("V0", e0["overall"], "W1", e1["overall"])
    print("wrote", DOC)


if __name__ == "__main__":
    main()
