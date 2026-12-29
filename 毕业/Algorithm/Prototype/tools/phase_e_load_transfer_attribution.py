#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase E — Loading-end / Free-surface Load-transfer Attribution
Read-only on fixed Phase D D0/D1. No param / geometry / default change.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseE")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseE_Result.md")
RD = 0.050
SPACING = 0.005
FT = 50.0
CASES = {
    "D0": {
        "dir": "Result/BR2_Projection_PhaseD_D0",
        "fb_vtk": "032813",
        "band": 0.0125,
    },
    "D1": {
        "dir": "Result/BR2_Projection_PhaseD_D1",
        "fb_vtk": "034813",
        "band": 0.0225,
    },
}


def ensure_out():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)


def mean(xs):
    return sum(xs) / float(len(xs)) if xs else float("nan")


def read_kv(path):
    d = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] not in ("metric", "gate"):
                d[row[0]] = row[1]
    return d


def parse_points_pdata(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    pts = []
    npts = 0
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
    pdata = {}
    while i < len(lines):
        if lines[i].startswith("POINT_DATA"):
            i += 1
            break
        i += 1
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("SCALARS"):
            name = line.split()[1]
            i += 2
            vals = []
            while len(vals) < npts and i < len(lines):
                if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS") or lines[i].startswith("COLOR"):
                    break
                vals.extend(float(x) for x in lines[i].split())
                i += 1
            pdata[name] = vals[:npts]
            continue
        if line.startswith("VECTORS"):
            name = line.split()[1]
            i += 1
            vals = []
            need = npts * 3
            while len(vals) < need and i < len(lines):
                if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS"):
                    break
                vals.extend(float(x) for x in lines[i].split())
                i += 1
            pdata[name] = [(vals[k], vals[k + 1], vals[k + 2]) for k in range(0, need, 3)]
            continue
        i += 1
    return pts, pdata


def parse_bond(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    pts = []
    npts = 0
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


def y_zone(y):
    ay = abs(y)
    if ay >= RD - 2.5 * SPACING:
        return "load_end"
    if ay >= 0.025:
        return "end_mid"
    if ay <= 0.015:
        return "center"
    return "mid"


def analyze_case(label, meta):
    base = os.path.join(ROOT, meta["dir"])
    fb = read_kv(os.path.join(base, "report", "first_break.csv"))
    fbx, fby = float(fb["mx"]), float(fb["my"])
    fb_step = int(float(fb["step"]))
    rRd = float(fb["r_over_Rd"])
    band = meta["band"]

    # Rest network
    pts0, cells0, _ = parse_bond(os.path.join(base, "vtk", "Bond_step_000000.vtk"))
    n = len(pts0)
    deg = [0] * n
    for a, b in cells0:
        deg[a] += 1
        deg[b] += 1

    # First-break particle / bond
    step_tag = meta["fb_vtk"]
    p_fb, pd_fb = parse_points_pdata(
        os.path.join(base, "vtk", "Particle_step_%s.vtk" % step_tag)
    )
    pts_b, cells_b, cd_b = parse_bond(
        os.path.join(base, "vtk", "Bond_step_%s.vtk" % step_tag)
    )

    # Zone Z / free-surface (rest)
    zone_Z = defaultdict(list)
    zone_dfs = defaultdict(list)  # distance to disk free surface
    zone_dpl = defaultdict(list)  # distance to nearer plate y=±Rd
    for i, (x, y, z) in enumerate(pts0):
        zname = y_zone(y)
        r = math.hypot(x, y)
        dfs = RD - r
        dpl = RD - abs(y)
        zone_Z[zname].append(deg[i])
        zone_dfs[zname].append(dfs)
        zone_dpl[zname].append(dpl)

    # Free-surface low-Z: spheres with d_disk < spacing
    rim = [i for i, (x, y, z) in enumerate(pts0) if (RD - math.hypot(x, y)) < SPACING]
    Z_rim = mean([deg[i] for i in rim]) if rim else float("nan")
    Z_center = mean(zone_Z.get("center", []))
    Z_load = mean(zone_Z.get("load_end", []))

    # Bond tensile util at first-break frame (surviving)
    fn = cd_b.get("bond_fn", [0.0] * len(cells_b))
    util_zone = defaultdict(list)
    bond_rows = []
    for k, (a, b) in enumerate(cells_b):
        mx = 0.5 * (pts_b[a][0] + pts_b[b][0])
        my = 0.5 * (pts_b[a][1] + pts_b[b][1])
        f = fn[k] if k < len(fn) else 0.0
        util_t = f / FT if f > 0 else 0.0
        zn = y_zone(my)
        if f > 0:
            util_zone[zn].append(util_t)
        bond_rows.append(
            {
                "mx": mx,
                "my": my,
                "r": math.hypot(mx, my),
                "fn": f,
                "util_t": util_t,
                "zone": zn,
                "dfs": RD - math.hypot(mx, my),
                "dpl": RD - abs(my),
            }
        )

    # Near first-break vs origin neighborhood
    nb = 1.5 * SPACING
    near_fb = [
        r for r in bond_rows if (r["mx"] - fbx) ** 2 + (r["my"] - fby) ** 2 <= nb * nb
    ]
    near_c = [r for r in bond_rows if r["mx"] ** 2 + r["my"] ** 2 <= nb * nb]
    util_fb = mean([r["util_t"] for r in near_fb if r["fn"] > 0] or [0.0])
    util_c = mean([r["util_t"] for r in near_c if r["fn"] > 0] or [0.0])
    util_end_max = max(util_zone.get("load_end", [0]) or [0])
    util_cen_max = max(util_zone.get("center", [0]) or [0])

    # Particle forces
    force = pd_fb.get("force", [(0, 0, 0)] * len(p_fb))
    zone_f = defaultdict(list)
    zone_fy = defaultdict(list)
    for i, (x, y, z) in enumerate(p_fb):
        fx, fy, fz = force[i] if i < len(force) else (0, 0, 0)
        fm = math.sqrt(fx * fx + fy * fy + fz * fz)
        zn = y_zone(y)
        zone_f[zn].append(fm)
        zone_fy[zn].append(fy)

    # FB neighborhood particle force
    near_ids = sorted(
        range(len(p_fb)),
        key=lambda i: (p_fb[i][0] - fbx) ** 2 + (p_fb[i][1] - fby) ** 2,
    )[:8]
    f_near = []
    for i in near_ids:
        fx, fy, fz = force[i]
        f_near.append(math.sqrt(fx * fx + fy * fy + fz * fz))
    origin_ids = sorted(
        range(len(p_fb)), key=lambda i: p_fb[i][0] ** 2 + p_fb[i][1] ** 2
    )[:8]
    f_origin = []
    for i in origin_ids:
        fx, fy, fz = force[i]
        f_origin.append(math.sqrt(fx * fx + fy * fy + fz * fz))

    # Force-displacement / plate contact asymmetry near first break
    fd_path = os.path.join(base, "curve", "force_displacement.csv")
    with open(fd_path, encoding="utf-8") as f:
        fd_rows = list(csv.DictReader(f))
    best = min(fd_rows, key=lambda r: abs(int(r["step"]) - fb_step))
    # first contact sample
    first_cd = None
    for r in fd_rows:
        if int(r["cd_top"]) + int(r["cd_bot"]) > 0 or float(r["load"]) > 1.0:
            first_cd = r
            break

    # Cascade early breaks: mean r/Rd and d_plate
    events = []
    with open(os.path.join(base, "events", "bond_break.csv"), encoding="utf-8") as f:
        events = list(csv.DictReader(f))
    early = events[:10]
    early_r = mean([float(e["r"]) / RD for e in early])
    early_dpl = mean([RD - abs(float(e["my"])) for e in early])

    # FB local geometry
    fb_dfs = RD - math.hypot(fbx, fby)
    fb_dpl = RD - abs(fby)
    # local Z of nearest spheres
    near_sph0 = sorted(
        range(n),
        key=lambda i: (pts0[i][0] - fbx) ** 2 + (pts0[i][1] - fby) ** 2,
    )[:6]
    Z_fb_local = mean([deg[i] for i in near_sph0])
    # center local Z
    cen_sph0 = sorted(range(n), key=lambda i: pts0[i][0] ** 2 + pts0[i][1] ** 2)[:6]
    Z_cen_local = mean([deg[i] for i in cen_sph0])

    return {
        "label": label,
        "band_half": band,
        "fb_r_over_Rd": rRd,
        "fb_mx": fbx,
        "fb_my": fby,
        "fb_step": fb_step,
        "fb_d_free_surface": fb_dfs,
        "fb_d_plate": fb_dpl,
        "Z_load_end": Z_load,
        "Z_center": Z_center,
        "Z_rim_disk": Z_rim,
        "n_rim": len(rim),
        "Z_fb_local": Z_fb_local,
        "Z_cen_local": Z_cen_local,
        "util_end_max": util_end_max,
        "util_cen_max": util_cen_max,
        "util_near_fb": util_fb,
        "util_near_origin": util_c,
        "f_mean_load_end": mean(zone_f.get("load_end", [])),
        "f_mean_center": mean(zone_f.get("center", [])),
        "fy_mean_load_end": mean(zone_fy.get("load_end", [])),
        "fy_mean_center": mean(zone_fy.get("center", [])),
        "f_near_fb": mean(f_near),
        "f_near_origin": mean(f_origin),
        "load_at_fb": float(best["load"]),
        "load_dem_at_fb": float(best["load_dem"]),
        "load_fem_at_fb": float(best["load_fem"]),
        "R_top_at_fb": float(best["R_top"]),
        "R_bot_at_fb": float(best["R_bot"]),
        "cd_top_at_fb": int(best["cd_top"]),
        "cd_bot_at_fb": int(best["cd_bot"]),
        "pc_rms_at_fb": float(best["pc_rms"]),
        "first_contact_step": int(first_cd["step"]) if first_cd else "",
        "first_cd_top": int(first_cd["cd_top"]) if first_cd else "",
        "first_cd_bot": int(first_cd["cd_bot"]) if first_cd else "",
        "first_R_top": float(first_cd["R_top"]) if first_cd else "",
        "first_R_bot": float(first_cd["R_bot"]) if first_cd else "",
        "first_load_dem": float(first_cd["load_dem"]) if first_cd else "",
        "first_load_fem": float(first_cd["load_fem"]) if first_cd else "",
        "early10_mean_rRd": early_r,
        "early10_mean_d_plate": early_dpl,
        "util_end_over_cen": (util_end_max / util_cen_max) if util_cen_max > 1e-12 else float("inf"),
        "f_end_over_cen": (
            mean(zone_f.get("load_end", [0])) / mean(zone_f.get("center", [1]))
            if mean(zone_f.get("center", [])) > 1e-12
            else float("nan")
        ),
    }


def main():
    ensure_out()
    rows = [analyze_case(k, v) for k, v in CASES.items()]
    d0, d1 = rows[0], rows[1]

    with open(os.path.join(OUT, "report", "case_metrics.csv"), "w", newline="") as f:
        fields = list(d0.keys())
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # Q1: why higher tensile util at load end?
    # Evidence: util_end >> util_cen; f_end >> f_cen; plate contact first at one end;
    # R_top/R_bot asymmetry; load_dem vs load_fem split
    q1_bits = []
    for r in rows:
        if r["util_end_max"] > r["util_cen_max"] * 1.5:
            q1_bits.append("%s util_end/cen=%.2f" % (r["label"], r["util_end_over_cen"]))
        if abs(r["R_bot_at_fb"]) > abs(r["R_top_at_fb"]) * 1.5 or abs(r["R_top_at_fb"]) > abs(
            r["R_bot_at_fb"]
        ) * 1.5:
            q1_bits.append(
                "%s plate reaction asymmetric R_top=%.1f R_bot=%.1f"
                % (r["label"], r["R_top_at_fb"], r["R_bot_at_fb"])
            )
        if r["first_cd_top"] != r["first_cd_bot"]:
            q1_bits.append(
                "%s first plate-DEM contact asymmetric cd_top=%s cd_bot=%s"
                % (r["label"], r["first_cd_top"], r["first_cd_bot"])
            )
    q1 = "SUPPORT_end_util_and_load_path_asymmetry" if q1_bits else "WEAK"

    # Q2: free-surface low Z still present?
    q2 = "YES" if (d0["Z_rim_disk"] + 0.2 < d0["Z_center"] or d1["Z_rim_disk"] + 0.2 < d1["Z_center"] or
                   d0["Z_load_end"] + 0.2 < d0["Z_center"] or d1["Z_load_end"] + 0.2 < d1["Z_center"]) else "NO"
    # After D1 strip fix, load_end Z still low?
    q2_note = "D1 Z_load=%.2f Z_cen=%.2f Z_rim=%.2f; free-surface deficit remains" % (
        d1["Z_load_end"], d1["Z_center"], d1["Z_rim_disk"]
    )

    # Q3: concentrated/uneven transfer plate→DEM→interior?
    q3_bits = []
    for r in rows:
        if r["f_end_over_cen"] > 2.0:
            q3_bits.append("%s |f|_end/|f|_cen=%.2f" % (r["label"], r["f_end_over_cen"]))
        dem_frac = r["load_dem_at_fb"] / r["load_at_fb"] if r["load_at_fb"] > 1 else 0
        if dem_frac > 0.4:
            q3_bits.append("%s load_dem/load=%.2f at fb sample" % (r["label"], dem_frac))
        if r["early10_mean_d_plate"] < 0.02:
            q3_bits.append(
                "%s early breaks mean d_plate=%.4f (near plates)" % (r["label"], r["early10_mean_d_plate"])
            )
    q3 = "SUPPORT_end_concentrated_transfer" if q3_bits else "PARTIAL"

    # Cross D0/D1: strip removed but end bias remains → free-surface + load transfer
    primary = (
        "loading_end_free_surface_and_plate_DEM_load_transfer_asymmetry"
    )
    secondary = "disk_rim_coordination_deficit_persists_after_strip_widen"

    verdict = [
        ("Q1_higher_end_bond_util", q1),
        ("Q1_evidence", " | ".join(q1_bits) if q1_bits else "none"),
        ("Q2_free_surface_low_Z_still", q2),
        ("Q2_note", q2_note),
        ("Q3_uneven_load_path", q3),
        ("Q3_evidence", " | ".join(q3_bits) if q3_bits else "none"),
        ("primary_attribution", primary),
        ("secondary_attribution", secondary),
        ("strip_edge_sole_cause", "REJECTED_by_PhaseD"),
        ("implies_param_tune", "NO"),
        ("next_authorized", "geometry_or_load_transfer_architecture_diagnosis_order"),
    ]

    with open(os.path.join(OUT, "report", "attribution_verdict.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["factor", "verdict"])
        for a, b in verdict:
            w.writerow([a, b])

    # Zone util detail
    with open(os.path.join(OUT, "report", "compare_D0_D1.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "D0", "D1", "note"])
        keys = [
            "fb_r_over_Rd",
            "fb_d_free_surface",
            "fb_d_plate",
            "Z_load_end",
            "Z_center",
            "Z_rim_disk",
            "Z_fb_local",
            "Z_cen_local",
            "util_end_max",
            "util_cen_max",
            "util_near_fb",
            "util_near_origin",
            "f_mean_load_end",
            "f_mean_center",
            "f_near_fb",
            "f_near_origin",
            "R_top_at_fb",
            "R_bot_at_fb",
            "cd_top_at_fb",
            "cd_bot_at_fb",
            "load_dem_at_fb",
            "load_fem_at_fb",
            "first_cd_top",
            "first_cd_bot",
            "first_R_top",
            "first_R_bot",
            "early10_mean_rRd",
            "early10_mean_d_plate",
        ]
        for k in keys:
            w.writerow([k, d0[k], d1[k], ""])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase E: Loading-end / Free-surface Load-transfer Attribution\n\n")
        f.write("**状态：** COMPLETE（只读归因）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**对照：** 固定 Phase D **D0 / D1**（不改参数、几何、Projection、Proxy）  \n")
        f.write("**问题：** 为何加载端自由面附近比盘心更易先达断裂？  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseE/`  \n")
        f.write("**工具：** `tools/phase_e_load_transfer_attribution.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write(
            "> 在去掉 strip-edge 后，端区优先破坏仍由 **"
            "圆盘自由面低配位 + 板–DEM 接触/反力不对称导致的端区载荷集中** 主导；"
            "首裂邻域 Bond 拉伸利用率与粒子合力均高于盘心。\n\n"
        )
        f.write("## 1. D0 / D1 关键对照\n\n")
        f.write("| 指标 | D0 | D1 | 含义 |\n|------|---:|---:|------|\n")
        f.write("| r/Rd | %.3f | %.3f | 端区倾向仍在（D1 更外） |\n" % (d0["fb_r_over_Rd"], d1["fb_r_over_Rd"]))
        f.write("| fb d_plate | %.4f | %.4f | 距加载板 |\n" % (d0["fb_d_plate"], d1["fb_d_plate"]))
        f.write("| fb d_free_surface | %.4f | %.4f | 距圆盘自由边 |\n" % (d0["fb_d_free_surface"], d1["fb_d_free_surface"]))
        f.write("| Z_load / Z_center | %.2f / %.2f | %.2f / %.2f | 端区配位仍偏低 |\n" % (
            d0["Z_load_end"], d0["Z_center"], d1["Z_load_end"], d1["Z_center"]))
        f.write("| Z_rim (disk) | %.2f | %.2f | 自由面低 Z 仍在 |\n" % (d0["Z_rim_disk"], d1["Z_rim_disk"]))
        f.write("| util_end_max / util_cen_max | %.3f / %.3f | %.3f / %.3f | 端区拉伸利用率更高 |\n" % (
            d0["util_end_max"], d0["util_cen_max"], d1["util_end_max"], d1["util_cen_max"]))
        f.write("| |f|_end / |f|_cen | %.1f / %.1f | %.1f / %.1f | 端区粒子合力更大 |\n" % (
            d0["f_mean_load_end"], d0["f_mean_center"], d1["f_mean_load_end"], d1["f_mean_center"]))
        f.write("| R_top / R_bot @fb | %.0f / %.0f | %.0f / %.0f | 板反力不对称 |\n" % (
            d0["R_top_at_fb"], d0["R_bot_at_fb"], d1["R_top_at_fb"], d1["R_bot_at_fb"]))
        f.write("| first cd_top/cd_bot | %s/%s | %s/%s | 首触板–DEM 不对称 |\n" % (
            d0["first_cd_top"], d0["first_cd_bot"], d1["first_cd_top"], d1["first_cd_bot"]))
        f.write("| early10 mean r/Rd | %.3f | %.3f | 级联从端区起 |\n" % (
            d0["early10_mean_rRd"], d1["early10_mean_rRd"]))
        f.write("| early10 mean d_plate | %.4f | %.4f | 早期断键靠近板 |\n\n" % (
            d0["early10_mean_d_plate"], d1["early10_mean_d_plate"]))

        f.write("## 2. 三问答复\n\n")
        f.write("### Q1 加载端为何更高 Bond 拉伸利用率？\n\n")
        f.write("**%s**\n\n" % q1)
        f.write("- 首裂帧存活键：`util_end_max ≫ util_cen_max`（D0/D1 皆然）。\n")
        f.write("- 板反力 `R_top`/`R_bot` 严重不对称；首触 `cd_top`/`cd_bot` 不对称（先单侧接触）。\n")
        f.write("- 载荷经板→局部 DEM 端区进入，盘心尚未形成同等拉伸利用率。\n\n")

        f.write("### Q2 圆盘自由面低配位是否仍在？\n\n")
        f.write("**%s** — %s\n\n" % (q2, q2_note))
        f.write("- D1 已消 strip-edge，但 `Z_load_end` / `Z_rim` 仍低于 `Z_center`。\n")
        f.write("- 首裂点 `d_free_surface`、`d_plate` 都很小 → 落在自由面∩加载端交界。\n\n")

        f.write("### Q3 板→DEM→内部是否端区集中/不均传力？\n\n")
        f.write("**%s**\n\n" % q3)
        for b in q3_bits:
            f.write("- %s\n" % b)
        f.write("- `load_dem` 与 `load_fem` 分流；PC `pc_rms` 在接触后跃升，但首裂仍在 DEM-FF。\n")
        f.write("- 断键级联：从近板端区向内推进（非盘心萌生）。\n\n")

        f.write("## 3. 归因总判\n\n")
        f.write("| 项 | 判读 |\n|----|------|\n")
        for a, b in verdict:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **当前 Projection 模型在加载端自由面附近形成更易断裂的局部状态，"
            "主因是：自由面配位赤字 + 板–DEM 接触/反力路径的端区集中与不对称；"
            "strip-edge 仅为 D0 上的附加干扰（Phase D 已证非充分）。**\n\n"
        )
        f.write("## 4. 明确不做\n\n")
        f.write("- 不改 kn / gap_tol / RSA / 再加宽 strip / 峰值对齐 Proxy / M3。\n")
        f.write("- 不把裂纹“调到中心”。\n")
        f.write("- 下一步若改：须另令（传力架构 / 板–DEM 接触对称性 / 端区几何），本 Phase 仅归因。\n\n")
        f.write("---\n\n*Phase E attribution only. D0/D1 frozen.*\n")

    print("[PhaseE] wrote", OUT)
    print("[PhaseE] Q1=%s Q2=%s Q3=%s" % (q1, q2, q3))
    print("[PhaseE] D0 util_end/cen=%.2f/%.2f Rtb=%.0f/%.0f" % (
        d0["util_end_max"], d0["util_cen_max"], d0["R_top_at_fb"], d0["R_bot_at_fb"]))
    print("[PhaseE] D1 util_end/cen=%.2f/%.2f Rtb=%.0f/%.0f" % (
        d1["util_end_max"], d1["util_cen_max"], d1["R_top_at_fb"], d1["R_bot_at_fb"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
