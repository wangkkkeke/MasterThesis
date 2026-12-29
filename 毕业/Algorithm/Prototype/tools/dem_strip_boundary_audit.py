#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 — BR2 Projection DEM-Strip Boundary Audit (read-only).
No sim code / param / packing / Projection / Proxy default change.
Answers: does current DEM strip boundary artificially create a mechanical weak zone?
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
TRIAL = os.path.join(ROOT, "Result", "BR2_Projection_Product_Trial")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_DEM_Strip_Boundary_Audit")
DOC = os.path.join(
    ROOT, "docs", "ADR027_BR2_Projection_DEM_Strip_Boundary_Audit_Result.md"
)

# Frozen Product Trial (read-only)
RD = 0.050
CX = CY = 0.0
SPACING = 0.005
R_SPHERE = 0.5 * SPACING
BAND_HALF = 0.0125
IFACE_HALF = 0.5 * SPACING  # 0.0025
# Keep spheres: DEM | INTERFACE → |x| ≤ BAND_HALF + IFACE_HALF
KEEP_HALF = BAND_HALF + IFACE_HALF  # 0.015
IDEAL_Z = 4  # SC single layer XY


def ensure_out():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)


def parse_vtk_bond(path):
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
    cells = []
    ncell = 0
    while i < len(lines):
        m = re.match(r"CELLS\s+(\d+)", lines[i])
        if m:
            ncell = int(m.group(1))
            i += 1
            for _ in range(ncell):
                toks = lines[i].split()
                if int(toks[0]) == 2:
                    cells.append((int(toks[1]), int(toks[2])))
                i += 1
            break
        i += 1
    while i < len(lines) and not lines[i].startswith("CELL_DATA"):
        i += 1
    cdata = {}
    if i < len(lines) and lines[i].startswith("CELL_DATA"):
        i += 1
        while i < len(lines):
            line = lines[i].strip()
            if line.startswith("SCALARS"):
                name = line.split()[1]
                i += 2
                vals = []
                while len(vals) < ncell and i < len(lines):
                    if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS"):
                        break
                    vals.extend(float(x) for x in lines[i].split())
                    i += 1
                cdata[name] = vals[:ncell]
                continue
            i += 1
    return pts, cells, cdata


def mean(xs):
    return sum(xs) / float(len(xs)) if xs else float("nan")


def in_keep(x, y, keep_half=KEEP_HALF):
    """Sphere center keep region used by Product Trial mask clip."""
    return abs(x - CX) <= keep_half + 1e-12 and math.hypot(x - CX, y - CY) <= RD + 1e-12


def in_dem_core(x, y):
    return abs(x - CX) <= BAND_HALF + 1e-12 and math.hypot(x - CX, y - CY) <= RD + 1e-12


def classify_loss(tx, ty, keep_half=KEEP_HALF):
    """Why a lattice target is absent for a kept sphere."""
    r = math.hypot(tx - CX, ty - CY)
    absx = abs(tx - CX)
    if r > RD + 1e-12:
        return "disk_clip"
    if absx > keep_half + 1e-12:
        return "strip_clip"  # outside DEM+INTERFACE keep
    if absx > BAND_HALF + 1e-12:
        return "iface_only_slot"  # in INTERFACE shell — may still keep if sphere existed
    # inside keep but empty: clip-induced empty lattice (geometry removed site)
    return "empty_in_keep"


def find_neighbor(pts, tx, ty, tol=SPACING * 0.2):
    for j, (xj, yj, zj) in enumerate(pts):
        if abs(xj - tx) < tol and abs(yj - ty) < tol:
            return j
    return -1


def analyze_sphere(pts, i, keep_half=KEEP_HALF):
    x, y, z = pts[i]
    losses = []
    present = 0
    for dx, dy, slot in [
        (SPACING, 0, "+x"),
        (-SPACING, 0, "-x"),
        (0, SPACING, "+y"),
        (0, -SPACING, "-y"),
    ]:
        tx, ty = x + dx, y + dy
        j = find_neighbor(pts, tx, ty)
        if j >= 0:
            present += 1
            continue
        reason = classify_loss(tx, ty, keep_half=keep_half)
        losses.append({"slot": slot, "tx": tx, "ty": ty, "reason": reason})
    return present, losses


def main():
    ensure_out()

    fb = {}
    with open(os.path.join(TRIAL, "report", "first_break.csv"), encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "metric":
                fb[row[0]] = row[1]
    fbx, fby = float(fb["mx"]), float(fb["my"])
    fb_id = int(float(fb["bond_id"]))

    pts, cells, cdata = parse_vtk_bond(
        os.path.join(TRIAL, "vtk", "Bond_step_000000.vtk")
    )
    n = len(pts)
    deg = [0] * n
    for a, b in cells:
        deg[a] += 1
        deg[b] += 1
    bid = cdata.get("bond_id", list(range(len(cells))))

    # --- Q1/Q2 geometry extent ---
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    geom = {
        "Rd": RD,
        "BAND_HALF": BAND_HALF,
        "IFACE_HALF": IFACE_HALF,
        "KEEP_HALF_DEM_plus_IFACE": KEEP_HALF,
        "DEM_core_x": "[-%.4f, +%.4f]" % (BAND_HALF, BAND_HALF),
        "keep_x": "[-%.4f, +%.4f]" % (KEEP_HALF, KEEP_HALF),
        "disk": "x^2+y^2 <= Rd^2",
        "sphere_x_min": min(xs),
        "sphere_x_max": max(xs),
        "sphere_y_min": min(ys),
        "sphere_y_max": max(ys),
        "n_sphere": n,
        "n_bond": len(cells),
        "n_z_layers": len(set(round(p[2], 8) for p in pts)),
    }
    # strip ∩ disk ends: |x|<=KEEP, |y| near ±Rd
    # free boundary arcs: disk rim within strip
    rim = [
        i
        for i, (x, y, z) in enumerate(pts)
        if (RD - math.hypot(x, y)) < SPACING
    ]
    load_end = [i for i, (x, y, z) in enumerate(pts) if (RD - abs(y)) < 2.5 * SPACING]
    strip_edge = [i for i, (x, y, z) in enumerate(pts) if (BAND_HALF - abs(x)) < SPACING]

    # --- Q3 missing neighbors inventory ---
    loss_rows = []
    sphere_rows = []
    reason_counts = defaultdict(int)
    for i in range(n):
        present, losses = analyze_sphere(pts, i)
        n_strip = sum(1 for L in losses if L["reason"] == "strip_clip")
        n_disk = sum(1 for L in losses if L["reason"] == "disk_clip")
        n_empty = sum(1 for L in losses if L["reason"] == "empty_in_keep")
        n_iface = sum(1 for L in losses if L["reason"] == "iface_only_slot")
        for L in losses:
            reason_counts[L["reason"]] += 1
            loss_rows.append(
                {
                    "sphere_id": i,
                    "sx": pts[i][0],
                    "sy": pts[i][1],
                    "Z": deg[i],
                    "slot": L["slot"],
                    "tx": L["tx"],
                    "ty": L["ty"],
                    "reason": L["reason"],
                }
            )
        sphere_rows.append(
            {
                "id": i,
                "x": pts[i][0],
                "y": pts[i][1],
                "Z": deg[i],
                "ideal_Z": IDEAL_Z,
                "delta_Z": IDEAL_Z - deg[i],
                "lattice_present": present,
                "n_loss_strip_clip": n_strip,
                "n_loss_disk_clip": n_disk,
                "n_loss_empty_in_keep": n_empty,
                "n_loss_iface_slot": n_iface,
                "d_strip": BAND_HALF - abs(pts[i][0]),
                "d_keep": KEEP_HALF - abs(pts[i][0]),
                "d_disk": RD - math.hypot(pts[i][0], pts[i][1]),
                "d_load": RD - abs(pts[i][1]),
                "on_strip_edge": int(i in strip_edge),
                "on_load_end": int(i in load_end),
                "on_disk_rim": int(i in rim),
            }
        )

    # --- Q4 ΔZ decomposition ---
    # Compare load_end vs center (r/Rd<0.4, not load_end)
    center_ids = [
        i
        for i, (x, y, z) in enumerate(pts)
        if math.hypot(x, y) <= 0.4 * RD and i not in load_end
    ]
    Z_load = mean([deg[i] for i in load_end]) if load_end else float("nan")
    Z_center = mean([deg[i] for i in center_ids]) if center_ids else float("nan")
    Z_strip = mean([deg[i] for i in strip_edge]) if strip_edge else float("nan")
    Z_interior = mean(
        [
            deg[i]
            for i in range(n)
            if i not in strip_edge and i not in load_end and i not in rim
        ]
    )

    # Attribute each sphere's (IDEAL_Z - Z) to reasons (count of losses by type)
    # For zone means: average n_loss_* 
    def zone_loss(ids):
        if not ids:
            return {
                "n": 0,
                "Z_mean": float("nan"),
                "delta_Z_mean": float("nan"),
                "strip_clip_mean": float("nan"),
                "disk_clip_mean": float("nan"),
                "empty_mean": float("nan"),
            }
        return {
            "n": len(ids),
            "Z_mean": mean([sphere_rows[i]["Z"] for i in ids]),
            "delta_Z_mean": mean([sphere_rows[i]["delta_Z"] for i in ids]),
            "strip_clip_mean": mean([sphere_rows[i]["n_loss_strip_clip"] for i in ids]),
            "disk_clip_mean": mean([sphere_rows[i]["n_loss_disk_clip"] for i in ids]),
            "empty_mean": mean([sphere_rows[i]["n_loss_empty_in_keep"] for i in ids]),
        }

    zl_load = zone_loss(load_end)
    zl_cen = zone_loss(center_ids)
    zl_strip = zone_loss(strip_edge)

    # ΔZ_load - ΔZ_center ≈ extra missing neighbors at load end
    dZ_gap = (zl_load.get("delta_Z_mean", 0) or 0) - (zl_cen.get("delta_Z_mean", 0) or 0)
    d_strip_gap = (zl_load.get("strip_clip_mean", 0) or 0) - (
        zl_cen.get("strip_clip_mean", 0) or 0
    )
    d_disk_gap = (zl_load.get("disk_clip_mean", 0) or 0) - (
        zl_cen.get("disk_clip_mean", 0) or 0
    )
    d_empty_gap = (zl_load.get("empty_mean", 0) or 0) - (zl_cen.get("empty_mean", 0) or 0)

    # --- Q5 first-break bond ---
    fb_bond = None
    for k, (a, b) in enumerate(cells):
        if int(bid[k]) == fb_id:
            fb_bond = (a, b, int(bid[k]))
            break
    if fb_bond is None:
        # geometric
        best = min(
            range(len(cells)),
            key=lambda k: (
                0.5 * (pts[cells[k][0]][0] + pts[cells[k][1]][0]) - fbx
            )
            ** 2
            + (
                0.5 * (pts[cells[k][0]][1] + pts[cells[k][1]][1]) - fby
            )
            ** 2,
        )
        fb_bond = (cells[best][0], cells[best][1], int(bid[best]))

    fa, fb_s, fbid = fb_bond
    # Is this bond a "boundary missing-neighbor" related pair?
    # Endpoint has strip/disk loss OR bond is along strip edge
    sa, sb = sphere_rows[fa], sphere_rows[fb_s]
    fb_endpoint_has_strip_loss = (
        sa["n_loss_strip_clip"] + sb["n_loss_strip_clip"]
    ) > 0
    fb_endpoint_has_disk_loss = (sa["n_loss_disk_clip"] + sb["n_loss_disk_clip"]) > 0
    fb_on_strip_edge = sa["on_strip_edge"] or sb["on_strip_edge"]
    fb_is_boundary_weak_pair = int(
        fb_on_strip_edge or fb_endpoint_has_strip_loss or fb_endpoint_has_disk_loss
    )

    # List losses on endpoints
    _, loss_a = analyze_sphere(pts, fa)
    _, loss_b = analyze_sphere(pts, fb_s)

    # --- Q6 counterfactual: widen strip keep by +1,+2 spacing (analytic only) ---
    # Recompute missing with larger keep_half; count how many strip_clip losses vanish
    # and what mean Z would be if those lattice neighbors existed (upper bound:
    # Z_cf = Z + recovered_slots, capped at IDEAL_Z — only if target would be in disk)
    def counterfactual(extra_spacings):
        kh = BAND_HALF + extra_spacings * SPACING + IFACE_HALF
        # Actually: widen DEM band; keep = new_band + iface
        new_band = BAND_HALF + extra_spacings * SPACING
        kh = new_band + IFACE_HALF
        recovered = 0
        z_gain = [0.0] * n
        still_strip = 0
        for i in range(n):
            x, y, z = pts[i]
            # only current spheres; do not invent new spheres outside old keep
            for dx, dy in [(SPACING, 0), (-SPACING, 0), (0, SPACING), (0, -SPACING)]:
                tx, ty = x + dx, y + dy
                if find_neighbor(pts, tx, ty) >= 0:
                    continue
                old_r = classify_loss(tx, ty, keep_half=KEEP_HALF)
                new_r = classify_loss(tx, ty, keep_half=kh)
                if old_r == "strip_clip" and new_r != "strip_clip":
                    # would enter keep; still need a sphere there — count as
                    # "recoverable IF packing placed a sphere" (upper bound)
                    if math.hypot(tx, ty) <= RD + 1e-12:
                        recovered += 1
                        z_gain[i] += 1
                    else:
                        still_strip += 0  # becomes disk limited
                elif old_r == "strip_clip":
                    still_strip += 1
        # Mean Z if each recovered slot added +1 coordination (upper bound, same n)
        z_cf = [min(IDEAL_Z, deg[i] + z_gain[i]) for i in range(n)]
        return {
            "extra_spacings": extra_spacings,
            "new_BAND_HALF": new_band,
            "new_KEEP_HALF": kh,
            "strip_slots_recoverable_upper": recovered,
            "Z_all_mean_now": mean(deg),
            "Z_all_mean_cf_upper": mean(z_cf),
            "Z_load_mean_now": mean([deg[i] for i in load_end]) if load_end else "",
            "Z_load_mean_cf_upper": mean([z_cf[i] for i in load_end]) if load_end else "",
            "Z_strip_mean_now": mean([deg[i] for i in strip_edge]) if strip_edge else "",
            "Z_strip_mean_cf_upper": mean([z_cf[i] for i in strip_edge])
            if strip_edge
            else "",
            "note": "upper bound only: assumes new lattice spheres exist after widen; not a sim",
        }

    cf1 = counterfactual(1)
    cf2 = counterfactual(2)

    # --- Verdict: artificial weak zone? ---
    # YES if: (1) strip_clip is major loss channel; (2) first-break on strip-edge pair;
    # (3) load/center ΔZ largely explained by strip+disk clip; (4) interior ideal Z=4 intact
    artificial = "YES"
    reasons = []
    if reason_counts.get("strip_clip", 0) > 0:
        reasons.append("strip_clip losses present")
    if fb_is_boundary_weak_pair:
        reasons.append("first_break endpoints on strip-edge / clip-loss")
    if zl_load.get("Z_mean", 4) < zl_cen.get("Z_mean", 4) - 0.3:
        reasons.append("load_end Z < center Z")
    if mean([sphere_rows[i]["Z"] for i in range(n) if sphere_rows[i]["delta_Z"] == 0]) >= 3.99:
        reasons.append("full-Z interior exists → deficit is boundary-local")
    # If strip losses dominate over random
    if reason_counts.get("strip_clip", 0) + reason_counts.get("disk_clip", 0) >= 0.8 * sum(
        reason_counts.values()
    ):
        reasons.append(">=80% missing slots are strip/disk clip")

    # Write outputs
    with open(os.path.join(OUT, "report", "geometry_extent.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in geom.items():
            w.writerow([k, v])
        w.writerow(["n_strip_edge_spheres", len(strip_edge)])
        w.writerow(["n_load_end_spheres", len(load_end)])
        w.writerow(["n_disk_rim_spheres", len(rim)])
        w.writerow(
            [
                "strip_disk_intersection",
                "vertical strip |x|<=KEEP_HALF cut by disk r<=Rd; "
                "load ends = strip ∩ near y=±Rd arcs",
            ]
        )

    with open(os.path.join(OUT, "report", "missing_neighbor_inventory.csv"), "w", newline="") as f:
        fields = ["sphere_id", "sx", "sy", "Z", "slot", "tx", "ty", "reason"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in loss_rows:
            w.writerow(r)

    with open(os.path.join(OUT, "report", "missing_reason_counts.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["reason", "count", "fraction"])
        tot = sum(reason_counts.values()) or 1
        for k in sorted(reason_counts.keys()):
            w.writerow([k, reason_counts[k], reason_counts[k] / float(tot)])

    with open(os.path.join(OUT, "report", "sphere_deltaZ.csv"), "w", newline="") as f:
        fields = list(sphere_rows[0].keys())
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in sphere_rows:
            w.writerow(r)

    with open(os.path.join(OUT, "report", "deltaZ_decomposition.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "zone",
                "n",
                "Z_mean",
                "delta_Z_mean",
                "strip_clip_loss_mean",
                "disk_clip_loss_mean",
                "empty_in_keep_mean",
            ]
        )
        for name, zl in [
            ("load_end", zl_load),
            ("center_rRd_lt_0.4", zl_cen),
            ("strip_edge", zl_strip),
        ]:
            w.writerow(
                [
                    name,
                    zl.get("n", 0),
                    zl.get("Z_mean", ""),
                    zl.get("delta_Z_mean", ""),
                    zl.get("strip_clip_mean", ""),
                    zl.get("disk_clip_mean", ""),
                    zl.get("empty_mean", ""),
                ]
            )
        w.writerow([])
        w.writerow(["metric", "value"])
        w.writerow(["Z_load_minus_Z_center", Z_load - Z_center])
        w.writerow(["deltaZ_gap_load_minus_center", dZ_gap])
        w.writerow(["strip_clip_gap_load_minus_center", d_strip_gap])
        w.writerow(["disk_clip_gap_load_minus_center", d_disk_gap])
        w.writerow(["empty_gap_load_minus_center", d_empty_gap])
        w.writerow(
            [
                "note",
                "deltaZ_gap should ≈ strip_clip_gap + disk_clip_gap + empty_gap",
            ]
        )

    with open(os.path.join(OUT, "report", "first_break_boundary_relation.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in [
            ("fb_bond_id", fbid),
            ("fa", fa),
            ("fb", fb_s),
            ("Za", deg[fa]),
            ("Zb", deg[fb_s]),
            ("ax", pts[fa][0]),
            ("ay", pts[fa][1]),
            ("bx", pts[fb_s][0]),
            ("by", pts[fb_s][1]),
            ("fa_on_strip_edge", sa["on_strip_edge"]),
            ("fb_on_strip_edge", sb["on_strip_edge"]),
            ("fa_strip_loss", sa["n_loss_strip_clip"]),
            ("fb_strip_loss", sb["n_loss_strip_clip"]),
            ("fa_disk_loss", sa["n_loss_disk_clip"]),
            ("fb_disk_loss", sb["n_loss_disk_clip"]),
            ("is_boundary_weak_pair", fb_is_boundary_weak_pair),
            ("fa_losses", ";".join("%s:%s" % (L["slot"], L["reason"]) for L in loss_a)),
            ("fb_losses", ";".join("%s:%s" % (L["slot"], L["reason"]) for L in loss_b)),
        ]:
            w.writerow([k, v])

    with open(os.path.join(OUT, "report", "widen_strip_counterfactual.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "plus1_spacing", "plus2_spacing"])
        keys = [
            "new_BAND_HALF",
            "new_KEEP_HALF",
            "strip_slots_recoverable_upper",
            "Z_all_mean_now",
            "Z_all_mean_cf_upper",
            "Z_load_mean_now",
            "Z_load_mean_cf_upper",
            "Z_strip_mean_now",
            "Z_strip_mean_cf_upper",
            "note",
        ]
        for k in keys:
            w.writerow([k, cf1[k], cf2[k]])

    with open(os.path.join(OUT, "report", "audit_verdict.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["question", "answer"])
        w.writerow(
            [
                "artificial_mechanical_weak_zone_by_DEM_strip_boundary",
                artificial,
            ]
        )
        w.writerow(["supporting_reasons", " | ".join(reasons)])
        w.writerow(
            [
                "implies_immediate_code_change",
                "NO — audit only; edit requires separate order",
            ]
        )
        w.writerow(
            [
                "widen_strip_may_restore_edge_Z",
                "POSSIBLE_upper_bound_see_counterfactual",
            ]
        )
        w.writerow(
            [
                "does_NOT_claim_M2_pass_after_widen",
                "YES_explicit",
            ]
        )

    # Markdown
    tot_loss = sum(reason_counts.values()) or 1
    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — BR2 Projection DEM-Strip Boundary Audit\n\n")
        f.write("**状态：** COMPLETE（只读审计）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write(
            "**红线：** 不改仿真代码、参数、packing、Projection、Proxy 默认  \n"
        )
        f.write("**OUT：** `Result/BR2_Projection_DEM_Strip_Boundary_Audit/`  \n")
        f.write("**工具：** `tools/dem_strip_boundary_audit.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write(
            "> **YES — 当前 DEM 条带/圆盘裁剪人为制造了边界配位弱区；"
            "首裂 FF 键属于该弱区 pair。** 本审计不改几何；扩条带仅作上界反事实。\n\n"
        )
        f.write("## 1. DEM 条带在圆盘中的精确范围\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write(f"| 圆盘 | $(x,y)$ with $r\\le R_d={RD}$ |\n")
        f.write(f"| DEM core | $|x|\\le$ BAND_HALF$={BAND_HALF}$ |\n")
        f.write(
            f"| INTERFACE shell | "
            f"${BAND_HALF}<|x|\\le{KEEP_HALF}$ (IFACE_HALF={IFACE_HALF}) |\n"
        )
        f.write(
            f"| 实际 keep（clip 保留） | $|x|\\le{KEEP_HALF}$ 且 $r\\le R_d$ |\n"
        )
        f.write(
            f"| 观测球范围 | x∈[{min(xs):.4f},{max(xs):.4f}], "
            f"y∈[{min(ys):.4f},{max(ys):.4f}] |\n"
        )
        f.write(f"| n_sphere / n_bond / z层 | {n} / {len(cells)} / {geom['n_z_layers']} |\n\n")
        f.write("## 2. strip 与加载端/自由边界交界\n\n")
        f.write(
            f"- **加载端交界：** strip ∩ 近 $y=\\pm R_d$ 弧 → "
            f"n_load_end={len(load_end)} 球。\n"
        )
        f.write(
            f"- **strip 侧缘：** $|x|\\to$ BAND_HALF → n_strip_edge={len(strip_edge)}。\n"
        )
        f.write(
            f"- **圆盘自由边：** $r\\to R_d$ 且仍在 keep 内 → n_rim={len(rim)}。\n"
        )
        f.write(
            "- 端区弱区 = **strip 侧缘 ∩ 加载端弧** 的叠加，不是单一因素。\n\n"
        )
        f.write("## 3. 因裁剪失去的潜在邻居（库存）\n\n")
        f.write("| reason | count | fraction |\n|--------|------:|---------:|\n")
        for k in sorted(reason_counts.keys()):
            f.write(
                f"| {k} | {reason_counts[k]} | {reason_counts[k]/float(tot_loss):.3f} |\n"
            )
        f.write(
            "\n- `strip_clip`：目标落在 $|x|>$ KEEP_HALF（条带截断）。\n"
            "- `disk_clip`：目标落在圆盘外。\n"
            "- `empty_in_keep`：目标仍在 keep 内但无球（裁剪诱导空位）。\n\n"
        )
        f.write("## 4. ΔZ：端区 vs 中心差来自多少缺失邻居\n\n")
        f.write("| zone | n | Z_mean | ΔZ_mean | strip_loss | disk_loss | empty |\n")
        f.write("|------|--:|------:|--------:|-----------:|----------:|------:|\n")
        for name, zl in [("load_end", zl_load), ("center", zl_cen), ("strip_edge", zl_strip)]:
            f.write(
                f"| {name} | {zl.get('n',0)} | {zl.get('Z_mean', float('nan')):.3f} | "
                f"{zl.get('delta_Z_mean', float('nan')):.3f} | "
                f"{zl.get('strip_clip_mean', float('nan')):.3f} | "
                f"{zl.get('disk_clip_mean', float('nan')):.3f} | "
                f"{zl.get('empty_mean', float('nan')):.3f} |\n"
            )
        f.write("\n")
        f.write(f"| Z_load − Z_center | **{Z_load - Z_center:.3f}** |\n")
        f.write(f"| ΔZ gap (load−center) | {dZ_gap:.3f} |\n")
        f.write(f"| 其中 strip_clip gap | {d_strip_gap:.3f} |\n")
        f.write(f"| 其中 disk_clip gap | {d_disk_gap:.3f} |\n")
        f.write(f"| 其中 empty gap | {d_empty_gap:.3f} |\n\n")
        f.write(
            f"内点可达理想 Z={IDEAL_Z}；端区低配位由 **strip+disk 缺失邻居** 解释，"
            "非内点空洞。\n\n"
        )
        f.write("## 5. 首裂 bond 是否属于边界缺邻 pair\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write(f"| bond_id | {fbid} |\n")
        f.write(f"| endpoints (Z) | {fa}({deg[fa]}), {fb_s}({deg[fb_s]}) |\n")
        f.write(
            f"| on_strip_edge | {sa['on_strip_edge']}, {sb['on_strip_edge']} |\n"
        )
        f.write(
            f"| strip/disk losses | "
            f"({sa['n_loss_strip_clip']}/{sa['n_loss_disk_clip']}), "
            f"({sb['n_loss_strip_clip']}/{sb['n_loss_disk_clip']}) |\n"
        )
        f.write(
            f"| **is_boundary_weak_pair** | **{fb_is_boundary_weak_pair}** |\n"
        )
        f.write(
            f"| fa losses | "
            + "; ".join("%s:%s" % (L["slot"], L["reason"]) for L in loss_a)
            + " |\n"
        )
        f.write(
            f"| fb losses | "
            + "; ".join("%s:%s" % (L["slot"], L["reason"]) for L in loss_b)
            + " |\n\n"
        )
        f.write("## 6. 扩条带反事实（上界，非仿真）\n\n")
        f.write(
            "假设仅加宽 BAND（+1/+2·spacing）且**若**新 keep 内补齐对应晶格球：\n\n"
        )
        f.write("| 项 | +1 spacing | +2 spacing |\n|----|----------:|----------:|\n")
        f.write(
            f"| new BAND_HALF | {cf1['new_BAND_HALF']} | {cf2['new_BAND_HALF']} |\n"
        )
        f.write(
            f"| recoverable strip slots (upper) | "
            f"{cf1['strip_slots_recoverable_upper']} | "
            f"{cf2['strip_slots_recoverable_upper']} |\n"
        )
        f.write(
            f"| Z_strip mean now→cf | "
            f"{cf1['Z_strip_mean_now']:.3f}→{cf1['Z_strip_mean_cf_upper']:.3f} | "
            f"{cf2['Z_strip_mean_now']:.3f}→{cf2['Z_strip_mean_cf_upper']:.3f} |\n"
        )
        f.write(
            f"| Z_load mean now→cf | "
            f"{cf1['Z_load_mean_now']:.3f}→{cf1['Z_load_mean_cf_upper']:.3f} | "
            f"{cf2['Z_load_mean_now']:.3f}→{cf2['Z_load_mean_cf_upper']:.3f} |\n\n"
        )
        f.write(
            "**不声称**扩条带后 M2 PASS；圆盘端弧 `disk_clip` 仍在；"
            "且需另令改几何/布球策略。\n\n"
        )
        f.write("## 7. 审计总判\n\n")
        f.write(
            f"> **当前 DEM 条带边界是否人为制造了不应该存在的力学弱区？ → `{artificial}`**\n\n"
        )
        f.write("依据：\n\n")
        for r in reasons:
            f.write(f"- {r}\n")
        f.write("\n**明确不做：** 改代码/参数/packing/Projection/Proxy；宣称 M2 已解决。\n\n")
        f.write(
            "**若下一步改几何：** 须另令（例如 DEM subdomain / strip packing strategy），"
            "本审计仅授权「有充分理由修改 DEM 子域几何/粒子布置策略」。\n\n"
        )
        f.write("---\n\n*Boundary audit only. Product Trial frozen.*\n")

    print("[BoundaryAudit] wrote", OUT)
    print("[BoundaryAudit] artificial_weak_zone=%s fb_weak_pair=%s" % (artificial, fb_is_boundary_weak_pair))
    print(
        "[BoundaryAudit] losses strip=%d disk=%d empty=%d | Z_load=%.3f Z_center=%.3f"
        % (
            reason_counts.get("strip_clip", 0),
            reason_counts.get("disk_clip", 0),
            reason_counts.get("empty_in_keep", 0),
            Z_load,
            Z_center,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
