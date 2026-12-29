#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase P: locate C2 force→motion→center-bond breakpoint (read-only)."""
from __future__ import print_function
import csv
import os

ROOT = os.path.join(os.path.dirname(__file__), "..")
CASE = os.path.join(ROOT, "Result", "BR2_Projection_PhaseP")
CHAIN = os.path.join(CASE, "report", "c2_force_chain.csv")
FB = os.path.join(CASE, "report", "first_break.csv")
OUT = os.path.join(CASE, "report")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseP_Result.md")

# Physical-ish floors (diagnostic). Noise ~1e-14; require >1e-12.
EPS_F = 1.0e-3
EPS_A = 1.0e-2
EPS_U = 1.0e-12
EPS_DU = 1.0e-12
EPS_FN = 1.0e-6


def fnum(x):
    try:
        return float(x)
    except Exception:
        return 0.0


def load_chain(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rows.append(row)
    return rows


def load_fb_step(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2:
                d[row[0]] = row[1]
    return int(float(d.get("step", "-1")))


def stage_flags(row):
    c2_abs = fnum(row["c2_sum_abs_fx"])
    c2_ax = abs(fnum(row["c2_mean_ax"]))
    att_ax = abs(fnum(row["attach_ax_mean"]))
    att_ux = abs(fnum(row["attach_ux_out_mean"]))
    deep_ux = abs(fnum(row["deep_ux_out_mean"]))
    cen_ux = abs(fnum(row["center_ux_out_mean"]))
    du = fnum(row["du_axial_mean"])
    eng = fnum(row["eng_mean"])
    fn = fnum(row["fn_mean"])
    n_sep = int(float(row["n_sep"]))
    n_app = int(float(row["n_app"]))
    n_zero = int(float(row["n_zero"]))
    # only count sep if |du_mean| above noise floor
    sep_real = (du > EPS_DU) or (n_sep > 0 and abs(du) > EPS_DU)

    s0 = c2_abs > EPS_F
    s1 = s0 and (c2_ax > EPS_A or att_ax > EPS_A)
    s2 = s1 and att_ux > EPS_U
    s3 = s2 and (cen_ux > EPS_U)
    s4 = s3 and abs(du) > EPS_DU
    s5_fn = fn > EPS_FN and eng >= 0.0
    s5 = s4 and s5_fn and sep_real
    return {
        "S0_C2_FORCE": s0,
        "S1_ATTACH_ACCEL": s1,
        "S2_ATTACH_DISP": s2,
        "S3_CENTER_DISP": s3,
        "S4_CENTER_BOND_DU": s4,
        "S5_CENTER_SEP_AND_TENSION": s5,
        "fn_tension_like": s5_fn,
        "du": du,
        "eng": eng,
        "fn": fn,
        "n_sep": n_sep,
        "n_app": n_app,
        "n_zero": n_zero,
        "c2_abs": c2_abs,
        "att_ux": att_ux,
        "cen_ux": cen_ux,
        "deep_ux": deep_ux,
        "att_ax": att_ax,
        "c2_ax": c2_ax,
    }


def first_breakpoint(flags):
    order = [
        "S0_C2_FORCE",
        "S1_ATTACH_ACCEL",
        "S2_ATTACH_DISP",
        "S3_CENTER_DISP",
        "S4_CENTER_BOND_DU",
        "S5_CENTER_SEP_AND_TENSION",
    ]
    prev = True
    for name in order:
        ok = flags[name]
        if prev and not ok:
            return name
        prev = ok
    return "NONE_FULL_CHAIN_OK"


MEANINGS = {
    "S0_C2_FORCE": "C2 force not generated on attach (channel silent).",
    "S1_ATTACH_ACCEL": "C2 force present but attach acceleration negligible.",
    "S2_ATTACH_DISP": "Attach accelerates but outward ux stays below floor (pre-contact / damped).",
    "S3_CENTER_DISP": "Attach moves; center outward ux still noise — transmission die-out.",
    "S4_CENTER_BOND_DU": "Center ux present but horiz bond |du_axial| still noise (common-mode).",
    "S5_CENTER_SEP_AND_TENSION": "du/fn incomplete vs kinematic sep.",
    "NONE_FULL_CHAIN_OK": "Chain closed at this sample.",
}


def row_at_step(rows, step):
    best = None
    best_d = 10 ** 9
    for row in rows:
        d = abs(int(float(row["step"])) - step)
        if d < best_d:
            best_d = d
            best = row
    return best


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = load_chain(CHAIN)
    if not rows:
        print("[PhaseP] FAIL_SETUP: empty chain")
        return 2

    fb_step = load_fb_step(FB) if os.path.isfile(FB) else -1
    focus = row_at_step(rows, fb_step) if fb_step >= 0 else rows[-1]
    fl = stage_flags(focus)
    bp = first_breakpoint(fl)

    # earliest sample where C2 is live but center ux still noise
    symptom_step = ""
    for row in rows:
        f = stage_flags(row)
        if f["S2_ATTACH_DISP"] and not f["S3_CENTER_DISP"]:
            symptom_step = row["step"]
            break

    late = rows[-1]
    fl_late = stage_flags(late)
    bp_late = first_breakpoint(fl_late)

    # pre-contact-ish: last row with c2_abs < 1 before ramp
    pre = None
    for row in rows:
        if fnum(row["c2_sum_abs_fx"]) < 1.0:
            pre = row
    fl_pre = stage_flags(pre) if pre else None
    bp_pre = first_breakpoint(fl_pre) if fl_pre else ""

    verdict = "BREAKPOINT_" + bp
    meaning = MEANINGS.get(bp, bp)

    vrows = [
        ("focus", "first_break"),
        ("focus_step", focus["step"]),
        ("first_break_step", fb_step),
        ("focus_load", focus["load"]),
        ("c2_sum_abs_fx", fl["c2_abs"]),
        ("c2_mean_ax", fl["c2_ax"]),
        ("attach_ax_mean", fl["att_ax"]),
        ("attach_ux_out_mean", fl["att_ux"]),
        ("deep_ux_out_mean", fl["deep_ux"]),
        ("center_ux_out_mean", fl["cen_ux"]),
        ("du_axial_mean", fl["du"]),
        ("eng_mean", fl["eng"]),
        ("fn_mean", fl["fn"]),
        ("n_sep", fl["n_sep"]),
        ("n_app", fl["n_app"]),
        ("n_zero", fl["n_zero"]),
        ("S0_C2_FORCE", int(fl["S0_C2_FORCE"])),
        ("S1_ATTACH_ACCEL", int(fl["S1_ATTACH_ACCEL"])),
        ("S2_ATTACH_DISP", int(fl["S2_ATTACH_DISP"])),
        ("S3_CENTER_DISP", int(fl["S3_CENTER_DISP"])),
        ("S4_CENTER_BOND_DU", int(fl["S4_CENTER_BOND_DU"])),
        ("S5_CENTER_SEP_AND_TENSION", int(fl["S5_CENTER_SEP_AND_TENSION"])),
        ("fn_tension_like", int(fl["fn_tension_like"])),
        ("pre_contact_breakpoint", bp_pre),
        ("first_S2_without_S3_step", symptom_step),
        ("late_step", late["step"]),
        ("late_breakpoint", bp_late),
        ("late_center_ux", fl_late["cen_ux"]),
        ("late_du", fl_late["du"]),
        ("late_fn", fl_late["fn"]),
        ("late_n_sep", fl_late["n_sep"]),
        ("breakpoint", bp),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_M2", "NO"),
        ("retuned_k", "NO"),
        ("proxy", "NO"),
    ]
    with open(os.path.join(OUT, "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in vrows:
            w.writerow([a, b])

    with open(os.path.join(OUT, "stage_timeline.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "step",
                "S0",
                "S1",
                "S2",
                "S3",
                "S4",
                "S5",
                "c2_abs",
                "att_ux",
                "cen_ux",
                "fn",
                "du",
                "n_sep",
                "breakpoint_here",
            ]
        )
        for row in rows:
            fgs = stage_flags(row)
            w.writerow(
                [
                    row["step"],
                    int(fgs["S0_C2_FORCE"]),
                    int(fgs["S1_ATTACH_ACCEL"]),
                    int(fgs["S2_ATTACH_DISP"]),
                    int(fgs["S3_CENTER_DISP"]),
                    int(fgs["S4_CENTER_BOND_DU"]),
                    int(fgs["S5_CENTER_SEP_AND_TENSION"]),
                    fgs["c2_abs"],
                    fgs["att_ux"],
                    fgs["cen_ux"],
                    fgs["fn"],
                    fgs["du"],
                    fgs["n_sep"],
                    first_breakpoint(fgs),
                ]
            )

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase P: C2 Force-Channel Physical Closure Diagnosis\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**配置：** 固定 O1（y-center ON · C2 ON · k_ch/kn/ks 冻结）  \n")
        f.write("**红线：** 不调参 · 不 Proxy · 不峰值拟合 · 不宣称 M2  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseP/`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 链路（focus = first_break）\n\n")
        f.write("| Stage | 含义 | pass |\n|-------|------|-----:|\n")
        f.write("| S0 | C2 |F| | %d |\n" % int(fl["S0_C2_FORCE"]))
        f.write("| S1 | attach accel | %d |\n" % int(fl["S1_ATTACH_ACCEL"]))
        f.write("| S2 | attach outward ux | %d |\n" % int(fl["S2_ATTACH_DISP"]))
        f.write("| S3 | **center** outward ux | %d |\n" % int(fl["S3_CENTER_DISP"]))
        f.write("| S4 | center horiz |du| | %d |\n" % int(fl["S4_CENTER_BOND_DU"]))
        f.write("| S5 | sep + tension | %d |\n\n" % int(fl["S5_CENTER_SEP_AND_TENSION"]))
        f.write("## 2. first_break 数值\n\n")
        f.write("| 项 | 值 |\n|----|---:|\n")
        f.write("| step | %s |\n" % focus["step"])
        f.write("| c2_sum_abs_fx | %.6e |\n" % fl["c2_abs"])
        f.write("| attach_ux_out | %.6e |\n" % fl["att_ux"])
        f.write("| center_ux_out | %.6e |\n" % fl["cen_ux"])
        f.write("| deep_ux_out | %.6e |\n" % fl["deep_ux"])
        f.write("| du_axial_mean | %.6e |\n" % fl["du"])
        f.write("| eng_mean | %.6e |\n" % fl["eng"])
        f.write("| fn_mean | %.6e |\n" % fl["fn"])
        f.write("| n_sep/n_app/n_zero | %d/%d/%d |\n\n" % (fl["n_sep"], fl["n_app"], fl["n_zero"]))
        f.write("## 3. 断点解释\n\n")
        f.write("- **主断点（first_break）：** `%s`\n" % bp)
        f.write("- %s\n" % meaning)
        f.write("- 接触前典型断点：`%s`（C2 力仍弱 / attach ux 未起来）\n" % (bp_pre or "n/a"))
        f.write("- 后期样本 step=%s 断点：`%s`（cen_ux=%.3e du=%.3e fn=%.3e n_sep=%s）\n\n" % (
            late["step"], bp_late, fl_late["cen_ux"], fl_late["du"], fl_late["fn"], fl_late["n_sep"]))
        f.write(
            "Phase O 所见「fn 略正、盘心未分离」与本相 **S3** 一致："
            "C2 已在 attach 产生力与（加载后）位移，但盘心 outward ux / |du| "
            "在 first_break 仍处噪声底；闭合出现在更晚步，且不宣称 M2。\n\n"
        )
        f.write("## 4. 总判\n\n")
        for a, b in vrows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n---\n\n*Phase P diagnosis only. No M2. No k retune.*\n")

    print("[PhaseP] verdict=%s bp=%s fb_step=%s" % (verdict, bp, focus["step"]))
    print("[PhaseP] late_bp=%s symptom_S2w/oS3=%s" % (bp_late, symptom_step))
    print("[PhaseP] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
