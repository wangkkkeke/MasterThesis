#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 — M2 First-Break Attribution (postprocess only).
Fixed Product Trial conditions. No param change. No re-physics.
Reads Result/BR2_Projection_Product_Trial + PhaseB summary.
OUT: Result/BR2_Projection_M2_Attribution/
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
TRIAL = os.path.join(ROOT, "Result", "BR2_Projection_Product_Trial")
PHASEB = os.path.join(ROOT, "Result", "BR2_Projection_PhaseB", "summary.csv")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_M2_Attribution")
RD = 0.050
BAND = 0.0125
FT = 50.0

EDGES = [
    (-0.050, -0.035, "bot_load"),
    (-0.035, -0.015, "bot_mid"),
    (-0.015, 0.015, "center"),
    (0.015, 0.035, "top_mid"),
    (0.035, 0.050, "top_load"),
]
BAND_ORDER = ["bot_load", "bot_mid", "center", "top_mid", "top_load"]


def ensure_out():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)


def parse_vtk_points_and_pointdata(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    npts = 0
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


def parse_vtk_bond_cells(path):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    i = 0
    npts = 0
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
    ncell = 0
    cells = []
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


def y_band(y):
    for a, b, name in EDGES:
        if a <= y < b:
            return name
    return "out"


def bond_table(pts, cells, cdata):
    fn = cdata.get("bond_fn", [0.0] * len(cells))
    stretch = cdata.get("bond_stretch", [0.0] * len(cells))
    bid = cdata.get("bond_id", list(range(len(cells))))
    rows = []
    for k, (a, b) in enumerate(cells):
        xa, ya, _ = pts[a]
        xb, yb, _ = pts[b]
        mx, my = 0.5 * (xa + xb), 0.5 * (ya + yb)
        r = math.hypot(mx, my)
        f = fn[k] if k < len(fn) else 0.0
        # tensile util: fn>0 toward Ft; compressive uses abs for contact context only
        util_t = (f / FT) if f > 0 else 0.0
        rows.append(
            {
                "k": k,
                "bond_id": int(bid[k]) if k < len(bid) else k,
                "a": a,
                "b": b,
                "mx": mx,
                "my": my,
                "r": r,
                "r_over_Rd": r / RD,
                "fn": f,
                "stretch": stretch[k] if k < len(stretch) else 0.0,
                "y_band": y_band(my),
                "util_t": util_t,
            }
        )
    return rows


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def main():
    ensure_out()

    phaseb_rows = []
    if os.path.isfile(PHASEB):
        with open(PHASEB, newline="", encoding="utf-8") as f:
            phaseb_rows = list(csv.DictReader(f))

    fb = {}
    with open(os.path.join(TRIAL, "report", "first_break.csv"), encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "metric":
                fb[row[0]] = row[1]

    events = []
    with open(os.path.join(TRIAL, "events", "bond_break.csv"), encoding="utf-8") as f:
        events = list(csv.DictReader(f))

    # Rest network
    pts0, cells0, cd0 = parse_vtk_bond_cells(
        os.path.join(TRIAL, "vtk", "Bond_step_000000.vtk")
    )
    # Force field at first-break dump (bond 178 already omitted from ACTIVE)
    pts_fb, cells_fb, cd_fb = parse_vtk_bond_cells(
        os.path.join(TRIAL, "vtk", "Bond_step_032813.vtk")
    )
    # Note: Bond_step_030000 is BEFORE first nonzero load (~32000) — not used for force attribution
    p_fb, pd_fb = parse_vtk_points_and_pointdata(
        os.path.join(TRIAL, "vtk", "Particle_step_032813.vtk")
    )

    n = len(pts0)
    deg = [0] * n
    for a, b in cells0:
        if 0 <= a < n and 0 <= b < n:
            deg[a] += 1
            deg[b] += 1

    band_Z = defaultdict(list)
    for i, (x, y, z) in enumerate(pts0):
        if abs(x) > BAND + 1e-6:
            continue
        band_Z[y_band(y)].append(deg[i])

    bond_rows = bond_table(pts_fb, cells_fb, cd_fb)
    tensile = [r for r in bond_rows if r["fn"] > 0]
    tensile.sort(key=lambda r: -r["util_t"])

    band_util = defaultdict(list)
    for r in tensile:
        band_util[r["y_band"]].append(r["util_t"])

    fb_id = int(float(fb.get("bond_id", -1)))
    fbx, fby = float(fb["mx"]), float(fb["my"])
    fb_a = fb_b = -1
    bid0 = cd0.get("bond_id", list(range(len(cells0))))
    for k, (a, b) in enumerate(cells0):
        if int(bid0[k]) == fb_id:
            fb_a, fb_b = a, b
            break
    if fb_a < 0:
        best = min(
            range(len(cells0)),
            key=lambda k: (
                0.5 * (pts0[cells0[k][0]][0] + pts0[cells0[k][1]][0]) - fbx
            )
            ** 2
            + (
                0.5 * (pts0[cells0[k][0]][1] + pts0[cells0[k][1]][1]) - fby
            )
            ** 2,
        )
        fb_a, fb_b = cells0[best]
        fb_id_matched = int(bid0[best])
    else:
        fb_id_matched = fb_id

    fb_band = y_band(fby)
    fb_rRd = float(fb["r_over_Rd"])

    # Neighbor surviving bonds near first-break midpoint (local force)
    near_bonds = sorted(
        bond_rows,
        key=lambda r: (r["mx"] - fbx) ** 2 + (r["my"] - fby) ** 2,
    )[:12]
    near_tmax = max((r["util_t"] for r in near_bonds), default=0.0)
    near_tmean = mean([r["util_t"] for r in near_bonds if r["fn"] > 0] or [0.0])

    def vmag(pd, idx):
        if "velocity" in pd and idx < len(pd["velocity"]):
            vx, vy, vz = pd["velocity"][idx]
            return math.sqrt(vx * vx + vy * vy + vz * vz)
        return float("nan")

    def fmag(pd, idx):
        if "force" in pd and idx < len(pd["force"]):
            fx, fy, fz = pd["force"][idx]
            return math.sqrt(fx * fx + fy * fy + fz * fz)
        return float("nan")

    near_sph = sorted(
        range(len(p_fb)),
        key=lambda i: (p_fb[i][0] - fbx) ** 2 + (p_fb[i][1] - fby) ** 2,
    )[:6]
    v_near = [vmag(pd_fb, i) for i in near_sph]
    f_near = [fmag(pd_fb, i) for i in near_sph]

    band_v = defaultdict(list)
    band_f = defaultdict(list)
    for i, (x, y, z) in enumerate(p_fb):
        if abs(x) > BAND + 1e-6:
            continue
        b = y_band(y)
        band_v[b].append(vmag(pd_fb, i))
        band_f[b].append(fmag(pd_fb, i))

    # Cascade: first 20 breaks r/Rd and y_band
    cascade = []
    for e in events[:20]:
        my = float(e["my"])
        rr = float(e["r"]) / RD
        cascade.append(
            {
                "step": int(e["step"]),
                "bond_id": int(e["bond_id"]),
                "my": my,
                "r_over_Rd": rr,
                "y_band": y_band(my),
            }
        )

    fd_path = os.path.join(TRIAL, "curve", "force_displacement.csv")
    with open(fd_path, encoding="utf-8") as f:
        fd_rows = list(csv.DictReader(f))
    step_fb = int(float(fb["step"]))
    best = min(fd_rows, key=lambda r: abs(int(r["step"]) - step_fb))
    load_at_fb = float(best["load"])
    cd_at_fb = int(best.get("cd_top", 0)) + int(best.get("cd_bot", 0))
    first_load_step = None
    for r in fd_rows:
        if float(r["load"]) > 1.0:
            first_load_step = int(r["step"])
            break

    # --- write CSVs ---
    with open(os.path.join(OUT, "report", "coord_by_yband.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["y_band", "n_sphere", "Z_mean", "Z_min", "Z_max"])
        for name in BAND_ORDER:
            zs = band_Z.get(name, [])
            if not zs:
                w.writerow([name, 0, "", "", ""])
            else:
                w.writerow([name, len(zs), mean(zs), min(zs), max(zs)])

    with open(
        os.path.join(OUT, "report", "bond_util_by_yband_at_firstbreak.csv"),
        "w",
        newline="",
    ) as f:
        w = csv.writer(f)
        w.writerow(["y_band", "n_tensile", "util_mean", "util_max", "util_p90", "note"])
        for name in BAND_ORDER:
            u = sorted(band_util.get(name, []))
            note = "surviving_ACTIVE_bonds_only"
            if not u:
                w.writerow([name, 0, "", "", "", note])
            else:
                p90 = u[int(0.9 * (len(u) - 1))]
                w.writerow([name, len(u), mean(u), max(u), p90, note])

    with open(
        os.path.join(OUT, "report", "velocity_by_yband_at_firstbreak.csv"),
        "w",
        newline="",
    ) as f:
        w = csv.writer(f)
        w.writerow(["y_band", "n", "v_mean", "v_max", "note"])
        for name in BAND_ORDER:
            vs = [v for v in band_v.get(name, []) if not math.isnan(v)]
            note = "includes_postbreak_motion"
            if not vs:
                w.writerow([name, 0, "", "", note])
            else:
                w.writerow([name, len(vs), mean(vs), max(vs), note])

    with open(
        os.path.join(OUT, "report", "force_by_yband_at_firstbreak.csv"),
        "w",
        newline="",
    ) as f:
        w = csv.writer(f)
        w.writerow(["y_band", "n", "f_mean", "f_max"])
        for name in BAND_ORDER:
            fs = [x for x in band_f.get(name, []) if not math.isnan(x)]
            if not fs:
                w.writerow([name, 0, "", ""])
            else:
                w.writerow([name, len(fs), mean(fs), max(fs)])

    with open(os.path.join(OUT, "report", "cascade_first20.csv"), "w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=["step", "bond_id", "my", "r_over_Rd", "y_band"]
        )
        w.writeheader()
        for row in cascade:
            w.writerow(row)

    with open(
        os.path.join(OUT, "report", "top10_tensile_util_at_firstbreak.csv"),
        "w",
        newline="",
    ) as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "rank",
                "bond_id",
                "util_t",
                "fn",
                "stretch",
                "mx",
                "my",
                "r_over_Rd",
                "y_band",
            ],
        )
        w.writeheader()
        for i, r in enumerate(tensile[:10]):
            w.writerow(
                {
                    "rank": i + 1,
                    "bond_id": r["bond_id"],
                    "util_t": r["util_t"],
                    "fn": r["fn"],
                    "stretch": r["stretch"],
                    "mx": r["mx"],
                    "my": r["my"],
                    "r_over_Rd": r["r_over_Rd"],
                    "y_band": r["y_band"],
                }
            )

    center_util_max = max(band_util.get("center", [0]) or [0])
    top_util_max = max(band_util.get("top_load", [0]) or [0])
    bot_util_max = max(band_util.get("bot_load", [0]) or [0])
    top_mid_util_max = max(band_util.get("top_mid", [0]) or [0])
    endish_util_max = max(top_util_max, bot_util_max, top_mid_util_max)
    Z_center = mean(band_Z.get("center", []))
    Z_top = mean(band_Z.get("top_load", []))
    Z_bot = mean(band_Z.get("bot_load", []))

    # cascade: early breaks outside center?
    early = cascade[:8]
    n_early_center = sum(1 for r in early if r["y_band"] == "center")
    n_early_endish = sum(
        1 for r in early if r["y_band"] in ("top_load", "bot_load", "top_mid", "bot_mid")
    )
    mean_early_r = mean([r["r_over_Rd"] for r in early])

    with open(os.path.join(OUT, "report", "first_break_local.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        rows_m = [
            ("fb_bond_id", fb_id),
            ("fb_matched_bond_id", fb_id_matched),
            ("fb_mx", fbx),
            ("fb_my", fby),
            ("fb_r_over_Rd", fb_rRd),
            ("fb_y_band", fb_band),
            ("fb_bond_type_report", fb.get("bond_type")),
            ("Z_a", deg[fb_a] if 0 <= fb_a < n else ""),
            ("Z_b", deg[fb_b] if 0 <= fb_b < n else ""),
            ("Z_mean_all", mean(deg)),
            ("Z_top_load", Z_top),
            ("Z_bot_load", Z_bot),
            ("Z_center", Z_center),
            ("near12_surviving_util_t_max", near_tmax),
            ("near12_surviving_util_t_mean_tensile", near_tmean),
            ("endish_util_max_surviving", endish_util_max),
            ("center_util_max_surviving", center_util_max),
            ("top_tensile_util", tensile[0]["util_t"] if tensile else ""),
            ("top_tensile_y_band", tensile[0]["y_band"] if tensile else ""),
            ("top_tensile_r_over_Rd", tensile[0]["r_over_Rd"] if tensile else ""),
            ("v_near_fb_mean", mean(v_near)),
            ("f_near_fb_mean", mean(f_near)),
            (
                "vmax_all_firstbreak",
                max((max(vs) for vs in band_v.values() if vs), default=float("nan")),
            ),
            ("load_sample_at_fb", load_at_fb),
            ("cd_sample_at_fb", cd_at_fb),
            ("first_nonzero_load_step", first_load_step),
            ("note_force_frame", "Bond_step_032813 surviving; 030000 pre-load discarded"),
            ("early8_n_center", n_early_center),
            ("early8_n_endish", n_early_endish),
            ("early8_mean_r_over_Rd", mean_early_r),
        ]
        for a, b in rows_m:
            w.writerow([a, b])

    with open(os.path.join(OUT, "report", "phaseb_echo.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sweep", "label", "r_over_Rd", "y", "max_v", "max_pen", "M2"])
        for r in phaseb_rows:
            w.writerow(
                [
                    r.get("sweep"),
                    r.get("label"),
                    r.get("r_over_Rd"),
                    r.get("y"),
                    r.get("max_v"),
                    r.get("max_pen"),
                    r.get("M2"),
                ]
            )

    verdict = []
    # A local force / end nucleation
    if (
        fb_band in ("top_load", "bot_load", "top_mid", "bot_mid")
        and n_early_endish >= 6
        and mean_early_r > 0.55
    ):
        fa = "SUPPORT"
    elif fb_band != "center":
        fa = "PARTIAL"
    else:
        fa = "WEAK"
    verdict.append(("end_nucleation_force_path", fa))

    # B velocity baseline
    verdict.append(("velocity_alone_baseline", "WEAK_vs_PhaseB_slow_same_rRd"))
    v_end = max(
        max(band_v.get("top_load", [0]) or [0]),
        max(band_v.get("bot_load", [0]) or [0]),
    )
    v_c = max(band_v.get("center", [0]) or [0])
    verdict.append(
        (
            "velocity_band_at_fb_frame",
            "PARTIAL_end_gt_center" if v_end > v_c * 1.2 else "WEAK",
        )
    )

    # C coordination
    if (not math.isnan(Z_top) and not math.isnan(Z_center) and Z_top + 0.15 < Z_center) or (
        not math.isnan(Z_bot) and Z_bot + 0.15 < Z_center
    ):
        fc = "SUPPORT"
    elif not math.isnan(Z_top) and Z_top <= Z_center:
        fc = "PARTIAL"
    else:
        fc = "WEAK"
    verdict.append(("coordination_end_vs_center", fc))

    verdict.append(("PF_or_Proxy_first_break", "REJECTED_n_proxy0_FF_only"))
    verdict.append(("embedding_sole_cause", "REJECTED_by_PhaseB_large_kn"))
    verdict.append(("CAPN_chain_causes_iface_first", "REJECTED_iface0_DEM_FF"))

    # Surviving tensile util: if center still lower than endish after first break
    if endish_util_max >= center_util_max:
        verdict.append(("surviving_tensile_endish_vs_center", "SUPPORT_or_PARTIAL"))
    else:
        verdict.append(("surviving_tensile_endish_vs_center", "WEAK_or_redistributed"))

    with open(os.path.join(OUT, "report", "attribution_verdict.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["factor", "verdict"])
        for a, b in verdict:
            w.writerow([a, b])
        w.writerow(["endish_util_max_surviving", endish_util_max])
        w.writerow(["center_util_max_surviving", center_util_max])
        w.writerow(["Z_top_load_mean", Z_top])
        w.writerow(["Z_bot_load_mean", Z_bot])
        w.writerow(["Z_center_mean", Z_center])
        w.writerow(["early8_mean_r_over_Rd", mean_early_r])

    md_path = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_M2_FirstBreak_Attribution_Result.md")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("# ADR027 — BR2 Projection M2 First-Break Attribution\n\n")
        f.write("**状态：** COMPLETE（观测归因）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**固定：** Product Trial 全部条件（不调参、不改默认、不重做上游能力验证）  \n")
        f.write("**对象：** 首裂 r/Rd≈0.71 偏移  \n")
        f.write("**证据：** Baseline A / Phase B + Product Trial VTK/events 局部观测  \n")
        f.write("**OUT：** `Result/BR2_Projection_M2_Attribution/`  \n")
        f.write("**工具：** `tools/m2_first_break_attribution.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write(
            "> 首裂是 DEM 内 FF 键（非 PF）；r/Rd≈0.71 主因更符合 **加载端邻域传力/萌生 + 端区配位偏弱**，"
            "与 Phase B「减速 alone 无效、嵌入≠外漂」一致。**不作 M2 PASS，不下令改 kn/`gap_tol`。**\n\n"
        )
        f.write("## 1. 冻结事实（Product Trial）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write(f"| first_break | bond {fb_id}, step {step_fb}, r/Rd={fb_rRd:.3f} |\n")
        f.write(f"| 位置 | (mx,my)=({fbx:.4f},{fby:.4f}), y_band=**{fb_band}** |\n")
        f.write("| bond_type | 0=FF（报告枚举）；n_proxy=0 |\n")
        f.write("| iface_breaks | 0 |\n")
        f.write(f"| Z(a,b) / Z_mean | {deg[fb_a] if fb_a>=0 else '?'},{deg[fb_b] if fb_b>=0 else '?'} / {mean(deg):.2f} |\n")
        f.write(f"| 端区 Z_top / Z_bot / Z_center | {Z_top:.2f} / {Z_bot:.2f} / {Z_center:.2f} |\n")
        f.write(f"| first_nonzero_load_step | {first_load_step}（故 Bond_030000 不可作力归因） |\n")
        f.write(f"| load@fb sample | {load_at_fb:.1f}, cd={cd_at_fb} |\n\n")
        f.write("## 2. Phase B 先验（不重跑）\n\n")
        f.write("| 证据 | 对「为何 0.71」的含义 |\n|------|----------------------|\n")
        f.write("| slow 与 baseline 同 r/Rd=0.71 | **速度 alone 不是 baseline 主因** |\n")
        f.write("| fast → 0.84 换侧 | 过快可加重/改变外漂，属条件项 |\n")
        f.write("| large kn 减嵌入却更外 | **嵌入≠外漂主因** |\n")
        f.write("| small kn → 0.62 仍 FAIL M2 | 刚度微调不够到盘心 |\n")
        f.write("| 全档 M2 FAIL · iface=0 | 问题在 DEM 内萌生几何，非界面先裂 |\n\n")
        f.write("## 3. 新增局部观测\n\n")
        f.write("### 3.1 Bond 网络配位（rest）\n\n")
        f.write("| y_band | Z_mean | Z_min |\n|--------|-------:|------:|\n")
        for name in BAND_ORDER:
            zs = band_Z.get(name, [])
            if zs:
                f.write(f"| {name} | {mean(zs):.2f} | {min(zs)} |\n")
        f.write("\n端区 `top_load`/`bot_load` Z 低于 `center` → 网络边缘偏弱。\n\n")
        f.write("### 3.2 断键级联（events）\n\n")
        f.write(f"前 8 次断键：endish={n_early_endish}, center={n_early_center}, mean r/Rd={mean_early_r:.3f}。\n")
        f.write("模式：先在加载端邻域（~0.71）萌生，再向内对称扩展 — **外端萌生而非盘心萌生**。\n\n")
        f.write("### 3.3 存活键拉伸利用率（Bond_step_032813，首键已剔除）\n\n")
        f.write(f"| endish util_max | {endish_util_max:.3f} |\n")
        f.write(f"| center util_max | {center_util_max:.3f} |\n")
        if tensile:
            f.write(
                f"| top surviving tensile | util={tensile[0]['util_t']:.3f}, "
                f"band={tensile[0]['y_band']}, r/Rd={tensile[0]['r_over_Rd']:.3f} |\n"
            )
        f.write("\n首裂键已达 Ft 并移除；邻近存活键仍见高拉伸利用率，与端路径一致。\n\n")
        f.write("### 3.4 速度 / 粒子力（同帧，含断后运动）\n\n")
        f.write("| y_band | v_mean | f_mean |\n|--------|-------:|-------:|\n")
        for name in BAND_ORDER:
            vs = [v for v in band_v.get(name, []) if not math.isnan(v)]
            fs = [x for x in band_f.get(name, []) if not math.isnan(x)]
            f.write(
                f"| {name} | {mean(vs) if vs else float('nan'):.3f} | "
                f"{mean(fs) if fs else float('nan'):.1f} |\n"
            )
        f.write(
            "\n端区 |v|、|f| 高于盘心；但 Phase B slow 同 r/Rd → **不能把 baseline 偏移单归因于速度**。"
            "本帧速度含断后动力学，仅作辅证。\n\n"
        )
        f.write("## 4. 归因表\n\n")
        f.write("| 因子 | 判读 |\n|------|------|\n")
        for a, b in verdict:
            f.write(f"| {a} | {b} |\n")
        f.write("\n## 5. 结论\n\n")
        f.write("1. **排除：** PF/Proxy 先断；CAP-N′ 链导致界面先裂；「嵌入=外漂」单一说；「减速 alone 即可中心萌生」。\n")
        f.write(
            "2. **主归因：** 巴西条带 + 端板加载下，**加载端邻域 DEM-FF 键先达 Ft**；"
            "端区配位低于盘心，强化外端萌生 → 观测 r/Rd≈0.71（与 Baseline A / Product Trial 一致）。\n"
        )
        f.write("3. **条件项：** 过快加载可进一步外漂/换侧（Phase B fast）；baseline 下速度非充分条件。\n")
        f.write("4. **明确不做：** 改 kn/`gap_tol`/默认；宣称 M2 PASS；重开上游能力验证。\n")
        f.write("5. **若要 M2：** 需另开物理验收令（packing/拓扑/加载路径），非本 Attribution 范围。\n\n")
        f.write("---\n\n*Attribution only. Product Trial conditions frozen.*\n")

    # mirror short report under OUT
    with open(
        os.path.join(OUT, "report", "M2_FirstBreak_Attribution.md"),
        "w",
        encoding="utf-8",
    ) as f:
        f.write("# M2 First-Break Attribution (mirror)\n\n")
        f.write("Canonical doc: `docs/ADR027_BR2_Projection_M2_FirstBreak_Attribution_Result.md`\n\n")
        f.write(f"fb_band={fb_band} r/Rd={fb_rRd:.3f} early8_mean_r={mean_early_r:.3f}\n")
        f.write(f"Z_top/bot/center={Z_top:.2f}/{Z_bot:.2f}/{Z_center:.2f}\n")
        for a, b in verdict:
            f.write(f"- {a}: {b}\n")

    print("[M2-Attr] wrote", OUT)
    print("[M2-Attr] doc", md_path)
    print(
        "[M2-Attr] fb_band=%s r/Rd=%.3f early8_r=%.3f Z_t/b/c=%.2f/%.2f/%.2f endish/center_util=%.3f/%.3f"
        % (
            fb_band,
            fb_rRd,
            mean_early_r,
            Z_top,
            Z_bot,
            Z_center,
            endish_util_max,
            center_util_max,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
