#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase Q: Attach→Center hop propagation — first attenuate/flip/cancel."""
from __future__ import print_function
import csv
import os
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
CASE = os.path.join(ROOT, "Result", "BR2_Projection_PhaseQ")
LAYER = os.path.join(CASE, "report", "hop_layer.csv")
CROSS = os.path.join(CASE, "report", "hop_cross_bond.csv")
FB = os.path.join(CASE, "report", "first_break.csv")
OUT = os.path.join(CASE, "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseQ_Result.md")

CANCEL_BAL = 0.50   # min(sep,app)/max(sep,app): balanced oppose = cancel
EPS_U = 1.0e-12
ATTEN_RATIO = 0.10  # |ux_h|/|ux_prev| below this = attenuation
SIGN_CANCEL_RATIO = 5.0  # abs_ux / max(|ux|,eps) large => signed cancel in layer


def fnum(x):
    try:
        return float(x)
    except Exception:
        return 0.0


def load_fb():
    d = {}
    with open(FB, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2:
                d[row[0]] = row[1]
    return int(float(d.get("step", "-1")))


def load_rows(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def layers_at(rows, step):
    by = defaultdict(list)
    for r in rows:
        by[int(float(r["step"]))].append(r)
    if step in by:
        return by[step]
    # nearest
    keys = sorted(by.keys())
    if not keys:
        return []
    best = min(keys, key=lambda s: abs(s - step))
    return by[best]


def crosses_at(rows, step):
    by = defaultdict(list)
    for r in rows:
        by[int(float(r["step"]))].append(r)
    if step in by:
        return by[step]
    keys = sorted(by.keys())
    if not keys:
        return []
    best = min(keys, key=lambda s: abs(s - step))
    return by[best]


def classify_first_event(layers, crosses):
    """Return (hop, kind, detail) for first anomaly walking outward from attach."""
    hops = sorted(int(float(r["hop"])) for r in layers)
    ux = {}
    ax = {}
    abs_ux = {}
    n_cen = {}
    for r in layers:
        h = int(float(r["hop"]))
        ux[h] = fnum(r["ux_out_mean"])
        ax[h] = fnum(r["ax_mean"])
        abs_ux[h] = fnum(r["abs_ux_mean"])
        n_cen[h] = int(float(r["n_center"]))

    # reference attach
    if 0 not in ux:
        return -1, "NO_ATTACH_LAYER", "hop0 missing"

    u0 = abs_ux.get(0, abs(ux.get(0, 0.0)))
    events = []

    for h in hops:
        if h == 0:
            continue
        up = abs_ux.get(h - 1, abs(ux.get(h - 1, 0.0)))
        uh = abs_ux.get(h, abs(ux.get(h, 0.0)))
        su_p = 1 if ux.get(h - 1, 0.0) > EPS_U else (-1 if ux.get(h - 1, 0.0) < -EPS_U else 0)
        su_h = 1 if ux.get(h, 0.0) > EPS_U else (-1 if ux.get(h, 0.0) < -EPS_U else 0)

        # FLIP: both significant, opposite sign
        if su_p != 0 and su_h != 0 and su_p != su_h:
            events.append((h, "FLIP", "ux sign flip hop%d→hop%d (%.3e→%.3e)" % (
                h - 1, h, ux[h - 1], ux[h])))

        # SIGNED CANCEL inside layer: abs_ux >> |ux| (left/right oppose)
        uh_signed = abs(ux.get(h, 0.0))
        if abs_ux.get(h, 0.0) > EPS_U and uh_signed > 0:
            if abs_ux[h] / max(uh_signed, 1e-30) >= SIGN_CANCEL_RATIO and n_cen.get(h, 0) > 0:
                events.append((h, "CANCEL",
                               "hop%d signed ux cancel abs/|ux|=%.1f (center-bearing)" % (
                                   h, abs_ux[h] / max(uh_signed, 1e-30))))

        # ATTENUATION: prev live, this dies or ratio collapse
        if up > EPS_U:
            ratio = uh / up if up > 0 else 0.0
            if uh <= EPS_U:
                events.append((h, "ATTENUATION", "ux dies hop%d→hop%d (|u|=%.3e→%.3e)" % (
                    h - 1, h, up, uh)))
            elif ratio < ATTEN_RATIO:
                events.append((h, "ATTENUATION", "ux ratio=%.4f < %.2f at hop%d" % (
                    ratio, ATTEN_RATIO, h)))

        # center-bearing hop with dead ux while attach alive
        if n_cen.get(h, 0) > 0 and u0 > EPS_U and uh <= EPS_U:
            events.append((h, "ATTENUATION", "center-bearing hop%d ux noise while attach live" % h))

    # CANCEL on cross edges
    for r in crosses:
        edge = r["edge"]
        if not edge.startswith("cross_"):
            continue
        parts = edge.split("_")
        if len(parts) < 3:
            continue
        h0 = int(parts[1])
        n = int(float(r["n"]))
        if n <= 0:
            continue
        sep = int(float(r["n_sep"]))
        app = int(float(r["n_app"]))
        du = abs(fnum(r["du_axial_mean"]))
        mx = max(sep, app)
        mn = min(sep, app)
        bal = (mn / float(mx)) if mx > 0 else 0.0
        # CANCEL on cross: balanced sep≈app (network oppose), even if |du| not tiny
        if bal >= CANCEL_BAL and (sep + app) >= 4:
            events.append((h0 + 1, "CANCEL",
                           "cross_%d_%d sep/app=%d/%d bal=%.2f du=%.3e" % (
                               h0, h0 + 1, sep, app, bal, fnum(r["du_axial_mean"]))))
        elif bal >= CANCEL_BAL and du <= EPS_U and (sep + app) >= 2:
            events.append((h0 + 1, "CANCEL",
                           "cross_%d_%d sep/app=%d/%d bal=%.2f |du|=%.3e" % (
                               h0, h0 + 1, sep, app, bal, du)))

    if not events:
        # if attach live but deepest center hops dead — report last hop with n_center
        cen_hops = [h for h in hops if n_cen.get(h, 0) > 0]
        if u0 > EPS_U and cen_hops:
            h = min(cen_hops)  # innermost by hop? actually center often high hop
            # prefer max hop among center-bearing
            h = max(cen_hops)
            if abs_ux.get(h, 0.0) <= EPS_U:
                return h, "ATTENUATION", "center hop%d ux still noise; no sharper prior event" % h
        return -1, "NONE", "no attenuate/flip/cancel detected at focus"

    # first by hop; at same hop prefer CANCEL > FLIP > ATTENUATION
    # within CANCEL, prefer cross_* bond evidence over signed-layer cancel
    rank = {"CANCEL": 0, "FLIP": 1, "ATTENUATION": 2}

    def sort_key(e):
        cross_first = 0 if e[2].startswith("cross_") else 1
        return (e[0], rank.get(e[1], 9), cross_first)

    events.sort(key=sort_key)
    return events[0][0], events[0][1], events[0][2]


def main():
    os.makedirs(OUT, exist_ok=True)
    layers = load_rows(LAYER)
    crosses = load_rows(CROSS)
    fb = load_fb()
    L = layers_at(layers, fb)
    C = crosses_at(crosses, fb)
    focus_step = int(float(L[0]["step"])) if L else fb

    hop, kind, detail = classify_first_event(L, C)

    # table for doc
    Lsorted = sorted(L, key=lambda r: int(float(r["hop"])))
    rows_v = [
        ("focus", "first_break"),
        ("focus_step", focus_step),
        ("first_event_hop", hop),
        ("first_event_kind", kind),
        ("first_event_detail", detail),
        ("implies_M2", "NO"),
        ("retuned_k", "NO"),
        ("proxy", "NO"),
        ("coupling_changed", "NO"),
    ]
    for r in Lsorted:
        h = int(float(r["hop"]))
        rows_v.append(("hop%d_n" % h, r["n"]))
        rows_v.append(("hop%d_n_center" % h, r["n_center"]))
        rows_v.append(("hop%d_ux_out" % h, r["ux_out_mean"]))
        rows_v.append(("hop%d_abs_ux" % h, r["abs_ux_mean"]))
        rows_v.append(("hop%d_ax" % h, r["ax_mean"]))
        rows_v.append(("hop%d_fx" % h, r["fx_mean"]))
        rows_v.append(("hop%d_r_mean" % h, r["r_mean"]))

    for r in sorted(C, key=lambda x: x["edge"]):
        e = r["edge"]
        rows_v.append(("%s_n" % e, r["n"]))
        rows_v.append(("%s_du" % e, r["du_axial_mean"]))
        rows_v.append(("%s_fn" % e, r["fn_mean"]))
        rows_v.append(("%s_sep_app" % e, "%s/%s" % (r["n_sep"], r["n_app"])))

    verdict = "FIRST_%s_AT_HOP%d" % (kind, hop) if hop >= 0 else "NO_EVENT"
    meaning = detail

    with open(os.path.join(OUT, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        w.writerow(["verdict", verdict])
        w.writerow(["meaning", meaning])
        for a, b in rows_v:
            w.writerow([a, b])

    # snapshot csv
    with open(os.path.join(OUT, "focus_hop_layer.csv"), "w", newline="", encoding="utf-8") as f:
        if Lsorted:
            w = csv.DictWriter(f, fieldnames=list(Lsorted[0].keys()))
            w.writeheader()
            w.writerows(Lsorted)

    with open(os.path.join(OUT, "focus_hop_cross.csv"), "w", newline="", encoding="utf-8") as f:
        if C:
            w = csv.DictWriter(f, fieldnames=list(C[0].keys()))
            w.writeheader()
            w.writerows(sorted(C, key=lambda x: x["edge"]))

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase Q: Attach→Center DEM Hop Propagation\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**配置：** 固定 O1；不改耦合；不调 k_ch/kn/ks  \n")
        f.write("**红线：** 不 Proxy · 不峰值拟合 · 不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseQ/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. first_break 逐层粒子\n\n")
        f.write("| hop | n | n_center | ux_out | abs_ux | ax | r_mean |\n")
        f.write("|----:|--:|---------:|-------:|-------:|---:|-------:|\n")
        for r in Lsorted:
            f.write("| %s | %s | %s | %.3e | %.3e | %.3e | %.4f |\n" % (
                r["hop"], r["n"], r["n_center"],
                fnum(r["ux_out_mean"]), fnum(r["abs_ux_mean"]),
                fnum(r["ax_mean"]), fnum(r["r_mean"])))
        f.write("\n## 2. 层内/跨层水平键\n\n")
        f.write("| edge | n | du | fn | sep/app |\n|------|--:|---:|---:|--------:|\n")
        for r in sorted(C, key=lambda x: x["edge"]):
            f.write("| %s | %s | %.3e | %.3e | %s/%s |\n" % (
                r["edge"], r["n"], fnum(r["du_axial_mean"]), fnum(r["fn_mean"]),
                r["n_sep"], r["n_app"]))
        f.write("\n## 3. 首次事件\n\n")
        f.write("- hop = **%s**\n" % hop)
        f.write("- kind = **%s**\n" % kind)
        f.write("- detail: %s\n\n" % detail)
        f.write("对应 Phase P 的 S3_CENTER_DISP：盘心 ux 噪声来自 DEM 内网在上述 hop 的传播异常。\n\n")
        f.write("## 4. 总判\n\n")
        f.write("| verdict | %s |\n" % verdict)
        f.write("| meaning | %s |\n" % meaning)
        f.write("| implies_M2 | NO |\n")
        f.write("| retuned_k | NO |\n\n")
        f.write("---\n\n*Phase Q hop diagnosis only. No M2. No coupling change.*\n")

    print("[PhaseQ] verdict=%s hop=%s kind=%s" % (verdict, hop, kind))
    print("[PhaseQ] %s" % detail)
    print("[PhaseQ] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
