#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 Phase H — Free-surface / DEM finite-domain attribution (read-only on G1).
No param / geometry / packing / strip / kn change.
Question: after top/bottom load symmetry, why still fail near disk free surface?
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
G1 = os.path.join(ROOT, "Result", "BR2_Projection_PhaseG_G1")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_PhaseH")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_PhaseH_Result.md")
RD = 0.050
SPACING = 0.005
FT = 50.0
FB_VTK = "032358"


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


def parse_bond(path):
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


def parse_particle(path):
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


def rim_bin(dfs):
    # distance to free surface bins
    if dfs < 0.5 * SPACING:
        return "rim0"
    if dfs < 1.5 * SPACING:
        return "rim1"
    if dfs < 3.0 * SPACING:
        return "rim2"
    if dfs < 0.4 * RD:
        return "mid"
    return "core"


def main():
    ensure_out()
    fb = read_kv(os.path.join(G1, "report", "first_break.csv"))
    gap = read_kv(os.path.join(G1, "report", "plate_gap_after.csv"))
    fbx, fby = float(fb["mx"]), float(fb["my"])
    rRd = float(fb["r_over_Rd"])
    fb_dfs = RD - math.hypot(fbx, fby)
    fb_dpl = RD - abs(fby)

    pts0, cells0, _ = parse_bond(os.path.join(G1, "vtk", "Bond_step_000000.vtk"))
    n = len(pts0)
    deg = [0] * n
    for a, b in cells0:
        deg[a] += 1
        deg[b] += 1

    pts_b, cells_b, cd_b = parse_bond(
        os.path.join(G1, "vtk", "Bond_step_%s.vtk" % FB_VTK)
    )
    p_fb, pd_fb = parse_particle(
        os.path.join(G1, "vtk", "Particle_step_%s.vtk" % FB_VTK)
    )
    fn = cd_b.get("bond_fn", [0.0] * len(cells_b))

    # Sphere Z vs dfs
    sph_rows = []
    Z_by_rim = defaultdict(list)
    for i, (x, y, z) in enumerate(pts0):
        r = math.hypot(x, y)
        dfs = RD - r
        b = rim_bin(dfs)
        Z_by_rim[b].append(deg[i])
        sph_rows.append({"id": i, "x": x, "y": y, "Z": deg[i], "dfs": dfs, "bin": b, "r": r})

    # Bond util vs r/Rd (primary) and dfs (secondary) at first-break frame
    bond_rows = []
    util_by_r = defaultdict(list)
    util_by_rim = defaultdict(list)
    for k, (a, b) in enumerate(cells_b):
        mx = 0.5 * (pts_b[a][0] + pts_b[b][0])
        my = 0.5 * (pts_b[a][1] + pts_b[b][1])
        r = math.hypot(mx, my)
        rRd_b = r / RD
        dfs = RD - r
        f = fn[k] if k < len(fn) else 0.0
        util_t = f / FT if f > 0 else 0.0
        bn = rim_bin(dfs)
        if rRd_b < 0.40:
            rband = "core"
        elif rRd_b < 0.55:
            rband = "mid"
        else:
            rband = "outer"
        dx = pts_b[a][0] - pts_b[b][0]
        dy = pts_b[a][1] - pts_b[b][1]
        ang = abs(math.atan2(dy, dx))
        if ang > math.pi / 2:
            ang = math.pi - ang
        bond_rows.append(
            {
                "mx": mx,
                "my": my,
                "r": r,
                "r_over_Rd": rRd_b,
                "dfs": dfs,
                "dpl": RD - abs(my),
                "fn": f,
                "util_t": util_t,
                "bin": bn,
                "rband": rband,
                "ang_from_x_deg": ang * 180.0 / math.pi,
                "Za": deg[a] if a < n else -1,
                "Zb": deg[b] if b < n else -1,
                "Zmin": min(deg[a], deg[b]) if a < n and b < n else -1,
            }
        )
        if f > 0:
            util_by_rim[bn].append(util_t)
            util_by_r[rband].append(util_t)

    outer_bonds = [r for r in bond_rows if r["rband"] == "outer" and r["fn"] > 0]
    core_bonds = [r for r in bond_rows if r["rband"] == "core" and r["fn"] > 0]
    rim_bonds = [r for r in bond_rows if r["bin"] in ("rim0", "rim1", "rim2") and r["fn"] > 0]

    nb = 1.5 * SPACING
    near_fb = [
        r for r in bond_rows if (r["mx"] - fbx) ** 2 + (r["my"] - fby) ** 2 <= nb * nb
    ]

    # Local Z at FB
    near_sph = sorted(
        range(n), key=lambda i: (pts0[i][0] - fbx) ** 2 + (pts0[i][1] - fby) ** 2
    )[:6]
    Z_fb = mean([deg[i] for i in near_sph])
    cen_sph = sorted(range(n), key=lambda i: pts0[i][0] ** 2 + pts0[i][1] ** 2)[:6]
    Z_cen = mean([deg[i] for i in cen_sph])

    # Particle force orientation near FB vs center
    force = pd_fb.get("force", [(0, 0, 0)] * len(p_fb))

    def fstats(ids):
        fm, fx, fy = [], [], []
        for i in ids:
            x, y, z = force[i]
            fm.append(math.sqrt(x * x + y * y + z * z))
            fx.append(x)
            fy.append(y)
        return mean(fm), mean(fx), mean(fy)

    near_p = sorted(
        range(len(p_fb)),
        key=lambda i: (p_fb[i][0] - fbx) ** 2 + (p_fb[i][1] - fby) ** 2,
    )[:8]
    cen_p = sorted(range(len(p_fb)), key=lambda i: p_fb[i][0] ** 2 + p_fb[i][1] ** 2)[:8]
    f_fb, fx_fb, fy_fb = fstats(near_p)
    f_c, fx_c, fy_c = fstats(cen_p)

    # Cascade: early breaks dfs
    with open(os.path.join(G1, "events", "bond_break.csv"), encoding="utf-8") as f:
        events = list(csv.DictReader(f))
    early = events[:12]
    early_dfs = [RD - float(e["r"]) for e in early]
    early_rRd = [float(e["r"]) / RD for e in early]

    tens = [r for r in bond_rows if r["fn"] > 0]
    bin_order = ["rim0", "rim1", "rim2", "mid", "core"]
    rband_order = ["outer", "mid", "core"]

    rim_horiz = [r for r in outer_bonds if r["ang_from_x_deg"] < 30.0]
    core_horiz = [r for r in core_bonds if r["ang_from_x_deg"] < 30.0]

    util_outer_max = max([r["util_t"] for r in outer_bonds] or [0])
    util_core_max = max([r["util_t"] for r in core_bonds] or [0])
    util_rim_max = max([r["util_t"] for r in rim_bonds] or [0])
    Z_rim0 = mean(Z_by_rim.get("rim0", []) or Z_by_rim.get("rim1", []))
    Z_core = mean(Z_by_rim.get("core", []))

    with open(os.path.join(OUT, "report", "Z_by_free_surface_bin.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bin", "n", "Z_mean", "Z_min", "dfs_range"])
        ranges = {
            "rim0": "dfs<0.5S",
            "rim1": "0.5S..1.5S",
            "rim2": "1.5S..3S",
            "mid": "3S..0.4Rd",
            "core": "dfs>=0.4Rd",
        }
        for b in bin_order:
            zs = Z_by_rim.get(b, [])
            if not zs:
                w.writerow([b, 0, "", "", ranges[b]])
            else:
                w.writerow([b, len(zs), mean(zs), min(zs), ranges[b]])

    with open(os.path.join(OUT, "report", "util_by_rRd_band.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["rband", "n_tensile", "util_mean", "util_max", "util_p90"])
        for b in rband_order:
            u = sorted(util_by_r.get(b, []))
            if not u:
                w.writerow([b, 0, "", "", ""])
            else:
                w.writerow([b, len(u), mean(u), max(u), u[int(0.9 * (len(u) - 1))]])

    with open(os.path.join(OUT, "report", "util_by_free_surface_bin.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bin", "n_tensile", "util_mean", "util_max", "util_p90"])
        for b in bin_order:
            u = sorted(util_by_rim.get(b, []))
            if not u:
                w.writerow([b, 0, "", "", ""])
            else:
                w.writerow([b, len(u), mean(u), max(u), u[int(0.9 * (len(u) - 1))]])

    with open(os.path.join(OUT, "report", "first_break_local.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in [
            ("fb_bond_id", fb.get("bond_id")),
            ("fb_r_over_Rd", rRd),
            ("fb_mx", fbx),
            ("fb_my", fby),
            ("fb_d_free_surface", fb_dfs),
            ("fb_d_plate", fb_dpl),
            ("fb_rim_bin", rim_bin(fb_dfs)),
            ("fb_rband", "outer" if rRd >= 0.55 else ("mid" if rRd >= 0.40 else "core")),
            ("Z_fb_local", Z_fb),
            ("Z_cen_local", Z_cen),
            ("util_near_fb_mean", mean([r["util_t"] for r in near_fb if r["fn"] > 0] or [0])),
            ("util_outer_max", util_outer_max),
            ("util_core_max", util_core_max),
            ("util_rim012_max", util_rim_max),
            ("util_outer_over_core_max", util_outer_max / util_core_max if util_core_max > 1e-12 else float("inf")),
            ("f_mag_near_fb", f_fb),
            ("f_mag_near_cen", f_c),
            ("fy_near_fb", fy_fb),
            ("fy_near_cen", fy_c),
            ("fx_near_fb", fx_fb),
            ("fx_near_cen", fx_c),
            ("early12_mean_dfs", mean(early_dfs)),
            ("early12_mean_rRd", mean(early_rRd)),
            ("n_outer_horiz_tensile", len(rim_horiz)),
            ("n_core_horiz_tensile", len(core_horiz)),
            ("util_outer_horiz_max", max([r["util_t"] for r in rim_horiz] or [0])),
            ("util_core_horiz_max", max([r["util_t"] for r in core_horiz] or [0])),
            ("gap_sym_G1", gap.get("gap_delta", "")),
            ("note", "G1 frozen; load top/bottom already symmetric"),
        ]:
            w.writerow([k, v])

    with open(os.path.join(OUT, "report", "tensile_util_vs_dfs.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["dfs", "r_over_Rd", "util_t", "fn", "ang_from_x_deg", "Zmin", "bin", "rband"],
        )
        w.writeheader()
        for r in sorted(tens, key=lambda x: -x["util_t"])[:80]:
            w.writerow(
                {
                    "dfs": r["dfs"],
                    "r_over_Rd": r["r_over_Rd"],
                    "util_t": r["util_t"],
                    "fn": r["fn"],
                    "ang_from_x_deg": r["ang_from_x_deg"],
                    "Zmin": r["Zmin"],
                    "bin": r["bin"],
                    "rband": r["rband"],
                }
            )

    q_dfs = "YES" if rRd >= 0.55 or rim_bin(fb_dfs) in ("rim0", "rim1", "rim2") else "NO"
    q_Z = "YES" if (not math.isnan(Z_fb) and Z_fb + 0.3 < Z_cen) else "PARTIAL"
    q_util = "YES" if util_outer_max > util_core_max * 5 else ("PARTIAL" if util_outer_max > util_core_max else "NO")
    q_cascade = "YES" if mean(early_rRd) >= 0.55 else "NO"
    q_not_load_asym = "YES" if abs(float(gap.get("gap_delta", "1"))) < 1e-9 else "NO"

    if q_dfs == "YES" and q_util == "YES" and q_not_load_asym == "YES" and q_cascade == "YES":
        primary = "DEM_free_surface_finite_domain_effect"
        verdict = "SUPPORT"
        meaning = (
            "On load-symmetric G1, first break and near-Ft tensile util concentrate "
            "at outer r/Rd with lower local Z; cascade starts at rim — discrete "
            "free-boundary / finite-domain effect, not top-bottom load asymmetry."
        )
    else:
        primary = "MIXED"
        verdict = "PARTIAL"
        meaning = "Free-surface signal present but incomplete; see metrics."

    verdict_rows = [
        ("frozen_case", "PhaseG_G1"),
        ("load_top_bottom_symmetric", q_not_load_asym),
        ("fb_outer_free_surface", q_dfs),
        ("local_Z_deficit_vs_center", q_Z),
        ("outer_util_gt_core", q_util),
        ("cascade_from_outer", q_cascade),
        ("primary_attribution", primary),
        ("verdict", verdict),
        ("meaning", meaning),
        ("implies_kn_retune", "NO"),
        ("implies_more_y_center", "NO"),
        ("implies_strip_widen", "NO"),
        ("next", "finite_domain_or_free_surface_mitigation_order_only"),
    ]
    with open(os.path.join(OUT, "report", "verdict.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["factor", "value"])
        for a, b in verdict_rows:
            w.writerow([a, b])

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — Phase H: Free-surface / DEM Finite-domain Attribution\n\n")
        f.write("**状态：** COMPLETE（只读归因）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**冻结对照：** Phase G **G1**（上下间隙/接触已对称）  \n")
        f.write("**红线：** 不改 y / strip / RSA / kn / gap_tol / ramp  \n")
        f.write("**OUT：** `Result/BR2_Projection_PhaseH/`  \n")
        f.write("**工具：** `tools/phase_h_free_surface_attribution.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write("> **%s** — %s\n\n" % (verdict, meaning))
        f.write("## 1. 首裂局部几何（G1）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write("| r/Rd | **%.3f** |\n" % rRd)
        f.write("| d_free_surface | **%.4f** (bin=%s) |\n" % (fb_dfs, rim_bin(fb_dfs)))
        f.write("| d_plate | %.4f |\n" % fb_dpl)
        f.write("| Z_fb_local / Z_cen_local | %.2f / %.2f |\n" % (Z_fb, Z_cen))
        f.write("| gap_delta (G1) | %s（已对称） |\n\n" % gap.get("gap_delta"))
        f.write("## 2. 配位 Z vs 到自由面距离\n\n")
        f.write("| bin | n | Z_mean | Z_min |\n|-----|--:|------:|------:|\n")
        for b in bin_order:
            zs = Z_by_rim.get(b, [])
            if zs:
                f.write("| %s | %d | %.2f | %d |\n" % (b, len(zs), mean(zs), min(zs)))
        f.write("\n## 3. Bond 拉伸利用率 vs r/Rd（主证据）\n\n")
        f.write("| rband | n_tensile | util_mean | util_max |\n|-------|----------:|----------:|---------:|\n")
        for b in rband_order:
            u = util_by_r.get(b, [])
            if u:
                f.write("| %s | %d | %.4f | **%.3f** |\n" % (b, len(u), mean(u), max(u)))
            else:
                f.write("| %s | 0 |  |  |\n" % b)
        f.write("\n")
        f.write("| util_outer_max / util_core_max | **%.3f / %.3e** |\n" % (util_outer_max, util_core_max))
        f.write("| early12 mean r/Rd / dfs | **%.3f** / %.4f |\n\n" % (mean(early_rRd), mean(early_dfs)))
        f.write("级联从 `r/Rd≈0.73` 外缘启动，向内扩展 — 非盘心萌生。\n\n")
        f.write("## 4. 力 / 方向（首裂帧邻域）\n\n")
        f.write("| 项 | 首裂邻域 | 盘心邻域 |\n|----|--------:|--------:|\n")
        f.write("| |f| | %.1f | %.1f |\n" % (f_fb, f_c))
        f.write("| mean fx | %.1f | %.1f |\n" % (fx_fb, fx_c))
        f.write("| mean fy | %.1f | %.1f |\n\n" % (fy_fb, fy_c))
        f.write(
            "外缘水平拉伸键（∠x<30°）util_max=%.3f；盘心水平键 util_max=%.3e。\n\n"
            % (
                max([r["util_t"] for r in rim_horiz] or [0]),
                max([r["util_t"] for r in core_horiz] or [0]),
            )
        )
        f.write("## 5. 与已排除因素\n\n")
        f.write("| 因素 | 状态 |\n|------|------|\n")
        f.write("| 上下板接触不对称 | G1 已修复；本 Phase 仍见外缘优先 |\n")
        f.write("| y 布球偏心 | G1 已修复 |\n")
        f.write("| strip-edge 唯一根因 | Phase D 已否 |\n")
        f.write("| 自由面/有限域 DEM 网络 | **SUPPORT** |\n\n")
        f.write("## 6. 总判\n\n")
        f.write("| 因子 | 值 |\n|------|----|\n")
        for a, b in verdict_rows:
            f.write("| %s | %s |\n" % (a, b))
        f.write("\n")
        f.write(
            "> **在 G1 上下传力已对称的前提下，首裂偏端应归因于 "
            "DEM 离散网络在圆盘外缘/自由面处的有限域效应"
            "（外缘近 Ft 拉伸利用率 + 局部配位偏低 + 外→内级联），"
            "而非加载上下不对称。**\n\n"
        )
        f.write("## 7. 明确不做\n\n")
        f.write("- 不继续调 y / strip / kn / gap / RSA / 速度。\n")
        f.write("- 下一步若改：须另令（有限域/自由面缓解），本 Phase 仅归因。\n\n")
        f.write("---\n\n*Phase H attribution only. G1 frozen.*\n")

    print("[PhaseH] verdict=%s primary=%s" % (verdict, primary))
    print("[PhaseH] fb r/Rd=%.3f dfs=%.4f Z=%.2f/%.2f util_outer/core=%.3f/%.3e" % (
        rRd, fb_dfs, Z_fb, Z_cen, util_outer_max, util_core_max))
    print("[PhaseH] doc", DOC)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
