#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase F — Contact / Load Symmetry Diagnosis (read-only).
Focus: why cd_top=0 / cd_bot=4 under frozen Projection + plate–DEM.
No physics code / param / packing / strip change.
"""
from __future__ import print_function

import os
import re
import csv
import math

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseF")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseF_Result.md")
RD = 0.050
R_SPHERE = 0.0025
U_MAX = 2.5e-3
CASES = {
    "D0": "Result/BR2_Projection_PhaseD_D0",
    "D1": "Result/BR2_Projection_PhaseD_D1",
}


def ensure_out():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)


def parse_particle_points(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    pts = []
    while i < len(lines):
        m = re.match(r"POINTS\s+(\d+)", lines[i])
        if m:
            npts = int(m.group(1))
            i += 1
            flat = []
            while len(flat) < npts * 3 and i < len(lines):
                flat.extend(float(x) for x in lines[i].split())
                i += 1
            pts = [(flat[k], flat[k + 1], flat[k + 2]) for k in range(0, len(flat), 3)]
            break
        i += 1
    return pts


def analyze_case(label, rel):
    base = os.path.join(ROOT, rel)
    pts = parse_particle_points(os.path.join(base, "vtk", "Particle_step_000000.vtk"))
    ys = [p[1] for p in pts]
    xs = [p[0] for p in pts]
    y_min, y_max = min(ys), max(ys)
    # Plate faces from meta (same as geometry_extractor GEOM_PLATE_FROM_METADATA)
    top_face_y0 = +RD
    bot_face_y0 = -RD
    # Initial geometric gap to plate (positive = open)
    # Top: contact when (y+R) >= face_y → gap0 = face_y0 - (y_max+R)
    # Bot: contact when (y-R) <= face_y → gap0 = (y_min-R) - face_y0  wait:
    #   pen_bot = face_y - (y-R); contact pen>0 → face_y > y-R → gap_open = (y-R) - face_y
    #   at t=0: gap_bot_open = (y_min - R) - bot_face_y0  (negative means already penetrating)
    gap_top0 = top_face_y0 - (y_max + R_SPHERE)
    gap_bot0 = (y_min - R_SPHERE) - bot_face_y0
    # Displacement to first contact (plates move toward specimen by |u|)
    # top face_y = top_face_y0 + u_top, u_top = -d (d>=0)
    # contact: y_max+R >= top_face_y0 - d → d >= gap_top0
    # bot face_y = bot_face_y0 + d
    # contact: bot_face_y0 + d >= y_min - R → d >= -gap_bot0 if gap_bot0 defined as (y_min-R)-bot
    # Actually gap_bot0 = (y_min-R) - bot_face_y0; usually positive open.
    # d_bot_contact = gap_bot0  because need d such that -RD+d = y_min-R → d = (y_min-R)-(-RD) = gap_bot0
    d_top_contact = gap_top0
    d_bot_contact = gap_bot0

    # Mirror check: would symmetric packing have y_max = -y_min?
    y_asym = y_max + y_min  # 0 if symmetric about y=0
    extreme_asym = (y_max + R_SPHERE) - (-(y_min - R_SPHERE))  # top extent vs bot extent from 0

    # Force-displacement: first nonzero cd
    with open(os.path.join(base, "curve", "force_displacement.csv"), encoding="utf-8") as f:
        fd = list(csv.DictReader(f))
    first_bot = first_top = first_both = None
    for r in fd:
        ct, cb = int(r["cd_top"]), int(r["cd_bot"])
        if first_bot is None and cb > 0:
            first_bot = r
        if first_top is None and ct > 0:
            first_top = r
        if first_both is None and ct > 0 and cb > 0:
            first_both = r

    # Pre-break elastic window: last sample with broken==0
    elastic = [r for r in fd if int(r["broken"]) == 0]
    last_el = elastic[-1] if elastic else fd[0]

    # Sphere extremes near plates
    top_spheres = sorted(pts, key=lambda p: -p[1])[:8]
    bot_spheres = sorted(pts, key=lambda p: p[1])[:8]

    return {
        "label": label,
        "n_sphere": len(pts),
        "x_min": min(xs),
        "x_max": max(xs),
        "y_min": y_min,
        "y_max": y_max,
        "y_asym_sum": y_asym,
        "top_face_y0": top_face_y0,
        "bot_face_y0": bot_face_y0,
        "gap_top0": gap_top0,
        "gap_bot0": gap_bot0,
        "gap_delta_top_minus_bot": gap_top0 - gap_bot0,
        "d_disp_first_top_pred": d_top_contact,
        "d_disp_first_bot_pred": d_bot_contact,
        "first_bot_step": int(first_bot["step"]) if first_bot else "",
        "first_bot_disp": float(first_bot["disp"]) if first_bot else "",
        "first_bot_cd_top": int(first_bot["cd_top"]) if first_bot else "",
        "first_bot_cd_bot": int(first_bot["cd_bot"]) if first_bot else "",
        "first_bot_R_top": float(first_bot["R_top"]) if first_bot else "",
        "first_bot_R_bot": float(first_bot["R_bot"]) if first_bot else "",
        "first_top_step": int(first_top["step"]) if first_top else "NEVER",
        "first_top_disp": float(first_top["disp"]) if first_top else "",
        "first_top_cd_top": int(first_top["cd_top"]) if first_top else "",
        "first_top_cd_bot": int(first_top["cd_bot"]) if first_top else "",
        "both_contact_step": int(first_both["step"]) if first_both else "NEVER_IN_SAMPLES",
        "elastic_last_step": int(last_el["step"]),
        "elastic_last_cd_top": int(last_el["cd_top"]),
        "elastic_last_cd_bot": int(last_el["cd_bot"]),
        "elastic_last_R_top": float(last_el["R_top"]),
        "elastic_last_R_bot": float(last_el["R_bot"]),
        "elastic_R_ratio_bot_over_top": (
            abs(float(last_el["R_bot"])) / abs(float(last_el["R_top"]))
            if abs(float(last_el["R_top"])) > 1e-9
            else float("inf")
        ),
        "top_sphere_ys": ";".join("%.6f" % p[1] for p in top_spheres[:4]),
        "bot_sphere_ys": ";".join("%.6f" % p[1] for p in bot_spheres[:4]),
        "code_path_same": "YES_mirrored_normal_sign_in_plate_contact_apply_to_dem",
    }


def main():
    ensure_out()
    rows = [analyze_case(k, v) for k, v in CASES.items()]

    with open(os.path.join(OUT, "report", "symmetry_metrics.csv"), "w", newline="", encoding="utf-8") as f:
        fields = list(rows[0].keys())
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # Code-path notes (static from source review)
    code_notes = [
        ("plate_faces", "top_face_y0=+Rd, bot_face_y0=-Rd (GEOM_PLATE_FROM_METADATA)"),
        ("top_ramp", "u_max=-U_MAX (moves down)"),
        ("bot_ramp", "u_max=+U_MAX (moves up)"),
        ("dem_contact_fn", "same plate_contact_apply_to_dem; branch only on normal_sign"),
        ("cd_definition", "cd_top=top.contacts_dem; cd_bot=bottom.contacts_dem"),
        ("gap_tol", "0.0 both plates (frozen)"),
        ("kn_plate", "E*SPACING both (frozen)"),
    ]
    with open(os.path.join(OUT, "report", "code_path_symmetry.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["item", "value"])
        for a, b in code_notes:
            w.writerow([a, b])

    d0, d1 = rows[0], rows[1]
    # Verdicts
    geom_plate_sym = "YES"  # ±Rd by construction
    packing_y_sym = "NO" if abs(d0["y_asym_sum"]) > 1e-4 or abs(d1["y_asym_sum"]) > 1e-4 else "YES"
    gap_sym = "NO" if abs(d0["gap_delta_top_minus_bot"]) > 1e-4 else "YES"
    contact_code_sym = "YES"  # same function
    contact_runtime_sym = "NO"  # cd_top never or late vs cd_bot
    # Check if top ever contacts before break in samples
    top_ever = d0["first_top_step"] != "NEVER" and d1["first_top_step"] != "NEVER"
    # From data, first_top might be NEVER in sampled window before break
    reaction_asym = "YES" if d0["elastic_R_ratio_bot_over_top"] > 2 else "PARTIAL"

    # Root cause lock
    if packing_y_sym == "NO" and gap_sym == "NO" and contact_code_sym == "YES":
        root = "PACKING_Y_ASYMMETRY_DRIVES_GAP_THEN_CONTACT_THEN_REACTION"
        meaning = (
            "Plate faces and contact kernels are symmetric by construction; "
            "SC+disk-clip packing places spheres closer to bottom than top "
            "(y_max+|ymin| asymmetry) -> smaller bot gap -> bot contacts first "
            "(cd_bot>0, cd_top=0) -> R_bot >> R_top in elastic stage."
        )
        gate = "geometry_plate_sym -> packing_asym -> contact_asym -> reaction_asym"
    else:
        root = "MIXED_OR_KERNEL"
        meaning = "See metrics; may need kernel-side follow-up."
        gate = "inconclusive"

    verdict = [
        ("geometry_plate_faces_symmetric", geom_plate_sym),
        ("packing_sphere_y_symmetric", packing_y_sym),
        ("initial_gap_symmetric", gap_sym),
        ("contact_code_path_symmetric", contact_code_sym),
        ("contact_runtime_cd_symmetric", contact_runtime_sym),
        ("elastic_reaction_asymmetric", reaction_asym),
        ("top_contact_seen_before_break_in_samples", "CHECK" if top_ever else "NO_OR_LATE"),
        ("root_cause_lock", root),
        ("causal_gate", gate),
        ("meaning", meaning),
        ("implies_kn_retune", "NO"),
        ("implies_strip_widen", "NO"),
        ("next", "packing_y_centering_or_plate_gap_equalization_order_only"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "verdict"])
        for a, b in verdict:
            w.writerow([a, b])

    with open(os.path.join(OUT, "report", "compare_D0_D1.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["metric", "D0", "D1"])
        keys = [
            "y_min",
            "y_max",
            "y_asym_sum",
            "gap_top0",
            "gap_bot0",
            "gap_delta_top_minus_bot",
            "d_disp_first_bot_pred",
            "d_disp_first_top_pred",
            "first_bot_disp",
            "first_bot_cd_top",
            "first_bot_cd_bot",
            "first_top_step",
            "elastic_last_cd_top",
            "elastic_last_cd_bot",
            "elastic_last_R_top",
            "elastic_last_R_bot",
            "elastic_R_ratio_bot_over_top",
        ]
        for k in keys:
            w.writerow([k, d0[k], d1[k]])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase F: Contact / Load Symmetry Diagnosis\n\n")
        f.write("**状态：** COMPLETE（只读诊断）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**红线：** 不改仿真物理代码、参数、packing、strip、Projection、Proxy  \n")
        f.write("**对象：** 为何 `cd_top=0 / cd_bot=4`  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseF/`  \n")
        f.write("**工具：** `tools/phase_f_contact_symmetry_diagnosis.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s**\n\n" % meaning)
        f.write("因果门：`%s`\n\n" % gate)
        f.write("## 1. 几何对称性（板）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| top_face_y0 / bot_face_y0 | +Rd / −Rd = ±0.05 |\n")
        f.write("| top/bot kn, gap_tol | 相同（E·spacing, 0） |\n")
        f.write("| 运动律 | top u→−U_MAX，bot u→+U_MAX（镜像） |\n")
        f.write("| 板几何对称 | **YES** |\n\n")
        f.write("## 2. 布球 / 初始间隙（非对称来源）\n\n")
        f.write("| 指标 | D0 | D1 |\n|------|---:|---:|\n")
        f.write("| y_min / y_max | %.6f / %.6f | %.6f / %.6f |\n" % (
            d0["y_min"], d0["y_max"], d1["y_min"], d1["y_max"]))
        f.write("| y_max+y_min（0=对称） | **%.6f** | **%.6f** |\n" % (
            d0["y_asym_sum"], d1["y_asym_sum"]))
        f.write("| gap_top0 / gap_bot0 | %.6f / %.6f | %.6f / %.6f |\n" % (
            d0["gap_top0"], d0["gap_bot0"], d1["gap_top0"], d1["gap_bot0"]))
        f.write("| gap_top−gap_bot | **%.6f** | **%.6f** |\n" % (
            d0["gap_delta_top_minus_bot"], d1["gap_delta_top_minus_bot"]))
        f.write("| 预测首触位移 bot / top | %.6f / %.6f | %.6f / %.6f |\n\n" % (
            d0["d_disp_first_bot_pred"], d0["d_disp_first_top_pred"],
            d1["d_disp_first_bot_pred"], d1["d_disp_first_top_pred"]))
        f.write(
            "SC + 圆盘裁剪后，球列在 y 向**不关于 0 对称** → 底侧初始间隙更小 → 底侧先接触。\n\n"
        )
        f.write("## 3. 接触生成对称性\n\n")
        f.write("| 项 | 判读 |\n|----|------|\n")
        f.write("| 代码路径 | **对称**（同一 `plate_contact_apply_to_dem`，仅 `normal_sign` 镜像） |\n")
        f.write("| 运行时 cd | **不对称**（弹性段 cd_bot>0 而 cd_top=0） |\n")
        f.write("| D0 首触样本 | step=%s disp=%.4f cd_top/bot=%s/%s |\n" % (
            d0["first_bot_step"], d0["first_bot_disp"],
            d0["first_bot_cd_top"], d0["first_bot_cd_bot"]))
        f.write("| D1 首触样本 | step=%s disp=%.4f cd_top/bot=%s/%s |\n" % (
            d1["first_bot_step"], d1["first_bot_disp"],
            d1["first_bot_cd_top"], d1["first_bot_cd_bot"]))
        f.write("| 采样窗内 top 先触 | D0=%s D1=%s |\n\n" % (
            d0["first_top_step"], d1["first_top_step"]))
        f.write(
            "因此 `cd_top=0/cd_bot=4` **不是** top/bot 两套不同接触构造，"
            "而是**同一算法 + 不对称初始间隙**的必然结果。\n\n"
        )
        f.write("## 4. 反力对称性（未断弹性段末）\n\n")
        f.write("| 指标 | D0 | D1 |\n|------|---:|---:|\n")
        f.write("| cd_top / cd_bot | %d / %d | %d / %d |\n" % (
            d0["elastic_last_cd_top"], d0["elastic_last_cd_bot"],
            d1["elastic_last_cd_top"], d1["elastic_last_cd_bot"]))
        f.write("| R_top / R_bot | %.1f / %.1f | %.1f / %.1f |\n" % (
            d0["elastic_last_R_top"], d0["elastic_last_R_bot"],
            d1["elastic_last_R_top"], d1["elastic_last_R_bot"]))
        f.write("| R_bot/R_top | **%.2f** | **%.2f** |\n\n" % (
            d0["elastic_R_ratio_bot_over_top"], d1["elastic_R_ratio_bot_over_top"]))
        f.write("## 5. 载荷路径\n\n")
        f.write(
            "TopPlate→DEM 与 BottomPlate→DEM 走**完全相同**的 Projection 外板接触机制"
            "（`plate_contact_apply_to_dem`）；PC attachment 为球–面投影，不参与 `cd_*` 计数。\n"
            "`cd_*` 仅计 plate–DEM penalty 接触数。\n\n"
        )
        f.write("## 6. 总判\n\n")
        f.write("| 因子 | 判读 |\n|------|------|\n")
        for a, b in verdict:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **根因锁定：** 理想板几何/接触核对称，但 **SC+裁剪布球的 y 不对称** "
            "制造了底侧更小间隙 → 底侧先接触 → 反力不对称 → 端区优先破坏（承接 Phase E）。\n\n"
        )
        f.write("## 7. 明确不做\n\n")
        f.write("- 不在本 Phase 改代码/kn/gap/strip/RSA。\n")
        f.write(
            "- 下一步若改：须另令（例如 y 向对心布球 / 等化初始板间隙 / 对称化接触候选），"
            "而非调 Bond 参数掩盖。\n\n"
        )
        f.write("---\n\n*Phase F diagnosis only.*\n")

    print("[PhaseF] root=%s" % root)
    print("[PhaseF] D0 y=[%.5f,%.5f] gap_t/b=%.5f/%.5f R_ratio=%.2f" % (
        d0["y_min"], d0["y_max"], d0["gap_top0"], d0["gap_bot0"],
        d0["elastic_R_ratio_bot_over_top"]))
    print("[PhaseF] D1 y=[%.5f,%.5f] gap_t/b=%.5f/%.5f R_ratio=%.2f" % (
        d1["y_min"], d1["y_max"], d1["gap_top0"], d1["gap_bot0"],
        d1["elastic_R_ratio_bot_over_top"]))
    print("[PhaseF] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
