#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase D compare: D0 vs D1 — edge Z, boundary_weak_pair, first_break r/Rd."""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT_ROOT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseD")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseD_Result.md")
RD = 0.050
SPACING = 0.005
IFACE_HALF = 0.5 * SPACING
IDEAL_Z = 4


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


def read_kv_csv(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "metric":
                d[row[0]] = row[1]
    return d


def mean(xs):
    return sum(xs) / float(len(xs)) if xs else float("nan")


def find_neighbor(pts, tx, ty, tol=SPACING * 0.2):
    for j, (xj, yj, zj) in enumerate(pts):
        if abs(xj - tx) < tol and abs(yj - ty) < tol:
            return j
    return -1


def analyze_case(label):
    case_dir = os.path.join(ROOT, "Result", "BR2_Projection_PhaseD_%s" % label)
    cfg = read_kv_csv(os.path.join(case_dir, "report", "phase_d_config.csv"))
    fb = read_kv_csv(os.path.join(case_dir, "report", "first_break.csv"))
    met = read_kv_csv(os.path.join(case_dir, "report", "metrics.csv"))
    band = float(cfg["band_half"])
    keep = band + IFACE_HALF
    pts, cells, cdata = parse_vtk_bond(
        os.path.join(case_dir, "vtk", "Bond_step_000000.vtk")
    )
    n = len(pts)
    deg = [0] * n
    for a, b in cells:
        deg[a] += 1
        deg[b] += 1
    bid = cdata.get("bond_id", list(range(len(cells))))

    strip_edge = []
    load_end = []
    strip_clip_slots = 0
    for i, (x, y, z) in enumerate(pts):
        if (band - abs(x)) < SPACING:
            strip_edge.append(i)
        if (RD - abs(y)) < 2.5 * SPACING:
            load_end.append(i)
        for dx, dy in [(SPACING, 0), (-SPACING, 0)]:
            tx, ty = x + dx, y + dy
            if find_neighbor(pts, tx, ty) >= 0:
                continue
            if abs(tx) > keep + 1e-12 and math.hypot(tx, ty) <= RD + 1e-12:
                strip_clip_slots += 1

    Z_edge = mean([deg[i] for i in strip_edge]) if strip_edge else float("nan")
    Z_load = mean([deg[i] for i in load_end]) if load_end else float("nan")
    Z_all = mean(deg)
    Z_interior = mean(
        [
            deg[i]
            for i in range(n)
            if i not in strip_edge and (RD - abs(pts[i][1])) >= 2.5 * SPACING
        ]
    )

    fb_id = int(float(fb.get("bond_id", -1)))
    fbx, fby = float(fb["mx"]), float(fb["my"])
    fa = fb_s = -1
    for k, (a, b) in enumerate(cells):
        if int(bid[k]) == fb_id:
            fa, fb_s = a, b
            break
    if fa < 0:
        best = min(
            range(len(cells)),
            key=lambda k: (0.5 * (pts[cells[k][0]][0] + pts[cells[k][1]][0]) - fbx) ** 2
            + (0.5 * (pts[cells[k][0]][1] + pts[cells[k][1]][1]) - fby) ** 2,
        )
        fa, fb_s = cells[best]
        fb_id = int(bid[best])

    on_edge = int(fa in strip_edge or fb_s in strip_edge)
    # endpoint strip_clip?
    def has_strip_clip(i):
        x, y, z = pts[i]
        for dx, dy in [(SPACING, 0), (-SPACING, 0)]:
            tx, ty = x + dx, y + dy
            if find_neighbor(pts, tx, ty) >= 0:
                continue
            if abs(tx) > keep + 1e-12 and math.hypot(tx, ty) <= RD + 1e-12:
                return 1
        return 0

    weak_pair = int(on_edge or has_strip_clip(fa) or has_strip_clip(fb_s))
    rRd = float(fb["r_over_Rd"])
    iface = int(float(met.get("iface_corridor_breaks", met.get("iface_breaks", 0))))
    dem = int(float(met.get("dem_breaks", 0)))
    m1 = "PASS" if iface == 0 and dem > 0 and int(float(fb.get("region", 0))) == 0 else "FAIL"
    if met.get("PhaseD_overall"):
        m1 = met["PhaseD_overall"]

    return {
        "label": label,
        "band_half": band,
        "n_sphere": n,
        "n_bond": len(cells),
        "Z_edge": Z_edge,
        "Z_load": Z_load,
        "Z_interior": Z_interior,
        "Z_all": Z_all,
        "n_strip_edge": len(strip_edge),
        "strip_clip_slots": strip_clip_slots,
        "fb_bond_id": fb_id,
        "fb_r_over_Rd": rRd,
        "fb_mx": fbx,
        "fb_my": fby,
        "Za": deg[fa],
        "Zb": deg[fb_s],
        "fb_on_strip_edge": on_edge,
        "boundary_weak_pair": weak_pair,
        "iface_breaks": iface,
        "dem_breaks": dem,
        "M1": m1,
        "first_step": fb.get("step", ""),
    }


def main():
    os.makedirs(os.path.join(OUT_ROOT, "report"), exist_ok=True)
    rows = [analyze_case("D0"), analyze_case("D1")]
    d0, d1 = rows[0], rows[1]

    with open(os.path.join(OUT_ROOT, "report", "summary.csv"), "w", newline="") as f:
        fields = list(d0.keys())
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # Verdict
    z_improve = d1["Z_edge"] > d0["Z_edge"] + 0.15
    weak_gone = d1["boundary_weak_pair"] == 0 and d0["boundary_weak_pair"] == 1
    weak_down = d1["boundary_weak_pair"] < d0["boundary_weak_pair"] or (
        d1["fb_on_strip_edge"] < d0["fb_on_strip_edge"]
    )
    r_migrate = d1["fb_r_over_Rd"] + 0.05 < d0["fb_r_over_Rd"]
    r_centerish = d1["fb_r_over_Rd"] <= 0.40
    m1_ok = d1["M1"] == "PASS" and d0["M1"] == "PASS"

    if z_improve and (weak_gone or weak_down) and r_migrate and m1_ok:
        if r_centerish:
            verdict = "ROOT_CAUSE_CLOSED_strong"
            meaning = (
                "Z restored + weak_pair gone/down + first_break moved centerward; "
                "strip-clip weak zone was primary cause of outer nucleation."
            )
        else:
            verdict = "ROOT_CAUSE_SUPPORTED_partial"
            meaning = (
                "Z/weak improved and r/Rd moved inward but not yet M2-center; "
                "strip clip was a major cause, not fully sufficient alone."
            )
    elif z_improve and not r_migrate:
        verdict = "NECESSARY_NOT_SUFFICIENT"
        meaning = (
            "Edge Z improved but first_break still ~outer; "
            "boundary weak zone necessary but not sufficient."
        )
    else:
        verdict = "INCONCLUSIVE_OR_NO_IMPROVE"
        meaning = "Widen strip did not deliver expected Z/r migration pattern."

    with open(os.path.join(OUT_ROOT, "report", "verdict.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        w.writerow(["verdict", verdict])
        w.writerow(["meaning", meaning])
        w.writerow(["Z_edge_D0", d0["Z_edge"]])
        w.writerow(["Z_edge_D1", d1["Z_edge"]])
        w.writerow(["weak_pair_D0", d0["boundary_weak_pair"]])
        w.writerow(["weak_pair_D1", d1["boundary_weak_pair"]])
        w.writerow(["rRd_D0", d0["fb_r_over_Rd"]])
        w.writerow(["rRd_D1", d1["fb_r_over_Rd"]])
        w.writerow(["fb_on_strip_edge_D0", d0["fb_on_strip_edge"]])
        w.writerow(["fb_on_strip_edge_D1", d1["fb_on_strip_edge"]])
        w.writerow(["M1_D0", d0["M1"]])
        w.writerow(["M1_D1", d1["M1"]])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — BR2 Projection Phase D (DEM Strip Widen)\n\n")
        f.write("**状态：** COMPLETE  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**仅改：** DEM 条带 `BAND_HALF`（D0=0.0125 → D1=0.0225）  \n")
        f.write(
            "**冻结：** Projection · PC NEVER · CAP-N′ · Builder · Bond-led · "
            "材料 · kn/ks · ramp · gap_tol · Ft · Proxy 默认  \n"
        )
        f.write("**OUT：** `Result/BR2_Projection_PhaseD_D0|D1/` + `Result/BR2_Projection_PhaseD/`  \n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 对比表\n\n")
        f.write(
            "| 指标 | D0 (baseline strip) | D1 (widen +2·spacing) |\n"
            "|------|--------------------:|----------------------:|\n"
        )
        f.write("| BAND_HALF | %.4f | %.4f |\n" % (d0["band_half"], d1["band_half"]))
        f.write("| n_sphere / n_bond | %d / %d | %d / %d |\n" % (
            d0["n_sphere"], d0["n_bond"], d1["n_sphere"], d1["n_bond"]))
        f.write("| edge Z | %.3f | %.3f |\n" % (d0["Z_edge"], d1["Z_edge"]))
        f.write("| load-end Z | %.3f | %.3f |\n" % (d0["Z_load"], d1["Z_load"]))
        f.write("| strip_clip slots | %d | %d |\n" % (
            d0["strip_clip_slots"], d1["strip_clip_slots"]))
        f.write("| boundary_weak_pair | %d | %d |\n" % (
            d0["boundary_weak_pair"], d1["boundary_weak_pair"]))
        f.write("| fb on strip_edge | %d | %d |\n" % (
            d0["fb_on_strip_edge"], d1["fb_on_strip_edge"]))
        f.write("| first_break r/Rd | **%.3f** | **%.3f** |\n" % (
            d0["fb_r_over_Rd"], d1["fb_r_over_Rd"]))
        f.write("| first_break (x,y) | (%.4f, %.4f) | (%.4f, %.4f) |\n" % (
            d0["fb_mx"], d0["fb_my"], d1["fb_mx"], d1["fb_my"]))
        f.write("| M1 | %s | %s |\n\n" % (d0["M1"], d1["M1"]))
        f.write("## 2. 关键判据\n\n")
        f.write("| 检查 | 结果 |\n|------|------|\n")
        f.write("| edge Z 恢复 | %s |\n" % ("YES" if z_improve else "NO"))
        f.write("| boundary_weak_pair 下降/消失 | %s |\n" % ("YES" if (weak_gone or weak_down) else "NO"))
        f.write("| r/Rd 向中心迁移 | %s |\n" % ("YES" if r_migrate else "NO"))
        f.write("| 达 M2 盘心带 (r/Rd≤0.40) | %s |\n" % ("YES" if r_centerish else "NO"))
        f.write("| M1 保持 | %s |\n\n" % ("YES" if m1_ok else "NO"))
        f.write("## 3. 结论边界\n\n")
        f.write("- 不宣称峰值对齐 Proxy。\n")
        f.write("- 不改 kn / gap_tol / RSA；本轮仅 strip 几何。\n")
        f.write("- M2/M3 正式验收仍另令。\n\n")
        f.write("---\n\n*Phase D only. Frozen stack otherwise.*\n")

    print("[PhaseD] verdict=%s" % verdict)
    print("[PhaseD] D0 r/Rd=%.3f weak=%d Zedge=%.3f" % (
        d0["fb_r_over_Rd"], d0["boundary_weak_pair"], d0["Z_edge"]))
    print("[PhaseD] D1 r/Rd=%.3f weak=%d Zedge=%.3f" % (
        d1["fb_r_over_Rd"], d1["boundary_weak_pair"], d1["Z_edge"]))
    print("[PhaseD] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
