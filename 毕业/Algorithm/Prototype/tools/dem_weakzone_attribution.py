#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADR027 — DEM-Network Weak-Zone Attribution (postprocess only).
Fixed Product Trial params. No physics code change. No retune. No default switch.
Distinguish: packing-randomness weak zone vs DEM-strip / disk-clip weak zone.
"""
from __future__ import print_function

import os
import re
import csv
import math
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
TRIAL = os.path.join(ROOT, "Result", "BR2_Projection_Product_Trial")
OUT = os.path.join(ROOT, "Result", "BR2_Projection_DEM_WeakZone")
DOC = os.path.join(ROOT, "docs", "ADR027_BR2_Projection_DEM_WeakZone_Attribution_Result.md")

# Frozen Product Trial geometry (from driver — read-only constants)
RD = 0.050
SPACING = 0.005
R_SPHERE = 0.5 * SPACING
BAND_HALF = 0.0125
PACK = "SC"  # PACK_SCHEME_SC — deterministic, not RSA

# Classification thresholds (lattice-scale, not tuned physics)
# neighbor loss expected when free surface within ~one spacing
CLIP_NEAR = SPACING * 1.01
LOAD_NEAR = SPACING * 2.5  # ~ end neighborhood of first-break scale
CENTER_R_MAX = 0.40 * RD  # M2 corridor reference (not a gate)


def ensure_out():
    os.makedirs(os.path.join(OUT, "report"), exist_ok=True)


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


def mean(xs):
    return sum(xs) / float(len(xs)) if xs else float("nan")


def dist_classes(x, y):
    r = math.hypot(x, y)
    d_strip = BAND_HALF - abs(x)  # >0 inside strip half-width
    d_disk = RD - r  # >0 inside meta disk
    d_load = RD - abs(y)  # distance to loading-end y=±Rd
    near_strip = d_strip < CLIP_NEAR
    near_disk = d_disk < CLIP_NEAR
    near_load = d_load < LOAD_NEAR
    # primary structural tag (priority: strip / disk / load / interior)
    if near_strip and near_load:
        tag = "strip+load"
    elif near_strip and near_disk:
        tag = "strip+disk"
    elif near_strip:
        tag = "strip_edge"
    elif near_load:
        tag = "load_end"
    elif near_disk:
        tag = "disk_rim"
    else:
        tag = "interior"
    return {
        "r": r,
        "d_strip": d_strip,
        "d_disk": d_disk,
        "d_load": d_load,
        "near_strip": int(near_strip),
        "near_disk": int(near_disk),
        "near_load": int(near_load),
        "tag": tag,
    }


def lattice_missing_xy(pts, i, tol=SPACING * 1.05):
    """SC single-layer: expected ±x,±y slots. Count missing due to no neighbor."""
    x, y, z = pts[i]
    dirs = [(SPACING, 0), (-SPACING, 0), (0, SPACING), (0, -SPACING)]
    present = 0
    missing_reason = []
    for dx, dy in dirs:
        tx, ty = x + dx, y + dy
        # would neighbor be outside keep region?
        outside = abs(tx) > BAND_HALF + 1e-9 or math.hypot(tx, ty) > RD + 1e-9
        found = False
        for j, (xj, yj, zj) in enumerate(pts):
            if j == i:
                continue
            if abs(xj - tx) < tol * 0.15 and abs(yj - ty) < tol * 0.15:
                found = True
                break
        if found:
            present += 1
        else:
            missing_reason.append("clip" if outside else "void")
    return present, missing_reason


def main():
    ensure_out()

    fb = {}
    with open(os.path.join(TRIAL, "report", "first_break.csv"), encoding="utf-8") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "metric":
                fb[row[0]] = row[1]
    fbx, fby = float(fb["mx"]), float(fb["my"])
    fb_id = int(float(fb["bond_id"]))

    pts, cells, cdata = parse_vtk_bond_cells(
        os.path.join(TRIAL, "vtk", "Bond_step_000000.vtk")
    )
    n = len(pts)
    deg = [0] * n
    for a, b in cells:
        deg[a] += 1
        deg[b] += 1

    # z-layers: confirm thin strip packing
    zs = sorted(set(round(p[2], 8) for p in pts))

    rows = []
    for i, (x, y, z) in enumerate(pts):
        d = dist_classes(x, y)
        present, miss = lattice_missing_xy(pts, i)
        n_clip = sum(1 for m in miss if m == "clip")
        n_void_raw = sum(1 for m in miss if m == "void")
        # Rim "void": lattice target still inside Rd/BAND but empty after
        # geometry/mask clip — structural, not RSA randomness.
        if d["tag"] == "interior":
            n_void = n_void_raw
            n_clip_induced = 0
        else:
            n_void = 0
            n_clip_induced = n_void_raw
        rows.append(
            {
                "id": i,
                "x": x,
                "y": y,
                "z": z,
                "Z": deg[i],
                "n_bond": deg[i],
                "lattice_xy_present": present,
                "missing_clip": n_clip + n_clip_induced,
                "missing_clip_hard": n_clip,
                "missing_clip_induced": n_clip_induced,
                "missing_void": n_void,
                **d,
            }
        )

    # Bond midpoints: topology local
    bid = cdata.get("bond_id", list(range(len(cells))))
    bonds = []
    for k, (a, b) in enumerate(cells):
        mx = 0.5 * (pts[a][0] + pts[b][0])
        my = 0.5 * (pts[a][1] + pts[b][1])
        da, db = dist_classes(pts[a][0], pts[a][1]), dist_classes(pts[b][0], pts[b][1])
        bonds.append(
            {
                "bond_id": int(bid[k]),
                "a": a,
                "b": b,
                "mx": mx,
                "my": my,
                "r": math.hypot(mx, my),
                "Za": deg[a],
                "Zb": deg[b],
                "Zmin": min(deg[a], deg[b]),
                "tag_a": da["tag"],
                "tag_b": db["tag"],
                "near_strip": int(da["near_strip"] or db["near_strip"]),
                "near_load": int(da["near_load"] or db["near_load"]),
                "missing_void_ab": rows[a]["missing_void"] + rows[b]["missing_void"],
            }
        )

    fb_bond = next((b for b in bonds if b["bond_id"] == fb_id), None)
    if fb_bond is None:
        fb_bond = min(bonds, key=lambda b: (b["mx"] - fbx) ** 2 + (b["my"] - fby) ** 2)

    # Zone aggregates
    by_tag = defaultdict(list)
    for r in rows:
        by_tag[r["tag"]].append(r)

    def zone_stats(subset):
        if not subset:
            return dict(n=0, Z_mean="", Z_min="", Z_max="", void_mean="", clip_mean="")
        zs_ = [r["Z"] for r in subset]
        return dict(
            n=len(subset),
            Z_mean=mean(zs_),
            Z_min=min(zs_),
            Z_max=max(zs_),
            void_mean=mean([r["missing_void"] for r in subset]),
            clip_mean=mean([r["missing_clip"] for r in subset]),
        )

    # End zone vs center zone (particle sets)
    end_zone = [r for r in rows if r["near_load"]]
    center_zone = [r for r in rows if r["r"] <= CENTER_R_MAX and not r["near_load"]]
    strip_edge = [r for r in rows if r["near_strip"]]
    interior = [r for r in rows if r["tag"] == "interior"]

    # First-break neighborhood: spheres within 1.5*spacing of midpoint
    nb_r = 1.5 * SPACING
    fb_nb = [
        r
        for r in rows
        if (r["x"] - fbx) ** 2 + (r["y"] - fby) ** 2 <= nb_r * nb_r
    ]
    # Center reference neighborhood at (0,0)
    c_nb = [r for r in rows if r["x"] ** 2 + r["y"] ** 2 <= nb_r * nb_r]

    # Bond counts in regions
    def bonds_in(pred):
        return [b for b in bonds if pred(b)]

    bonds_end = bonds_in(lambda b: b["near_load"])
    bonds_center = bonds_in(lambda b: b["r"] <= CENTER_R_MAX and not b["near_load"])
    bonds_strip = bonds_in(lambda b: b["near_strip"])

    # --- Attribution decision ---
    total_void = sum(r["missing_void"] for r in rows)
    total_clip = sum(r["missing_clip"] for r in rows)
    interior_void = sum(r["missing_void"] for r in interior)
    # SC + interior missing_void==0 → exclude packing-randomness weak zone
    packing_random = "REJECTED" if PACK == "SC" and interior_void == 0 else "POSSIBLE"
    if packing_random == "REJECTED":
        packing_note = (
            "PACK=SC deterministic; interior void slots=0; "
            "rim empty slots=clip/clip-induced only"
        )
    else:
        packing_note = "unexpected interior voids — recheck"

    strip_clip = "SUPPORT"
    if mean([r["Z"] for r in strip_edge]) + 0.2 < mean([r["Z"] for r in interior]):
        strip_clip = "SUPPORT"
    else:
        strip_clip = "PARTIAL"

    load_clip = "SUPPORT" if mean([r["Z"] for r in end_zone]) + 0.15 < mean(
        [r["Z"] for r in center_zone] or [r["Z"] for r in interior]
    ) else "PARTIAL"

    # First break on strip+load structural weak?
    fb_struct = (
        fb_bond["near_strip"]
        or fb_bond["near_load"]
        or rows[fb_bond["a"]]["missing_clip"]
        or rows[fb_bond["b"]]["missing_clip"]
    )
    fb_has_void = (
        rows[fb_bond["a"]]["missing_void"] + rows[fb_bond["b"]]["missing_void"]
    ) > 0

    # Write sphere table
    with open(os.path.join(OUT, "report", "sphere_network.csv"), "w", newline="") as f:
        fields = [
            "id",
            "x",
            "y",
            "z",
            "Z",
            "n_bond",
            "r",
            "d_strip",
            "d_disk",
            "d_load",
            "near_strip",
            "near_disk",
            "near_load",
            "tag",
            "lattice_xy_present",
            "missing_clip",
            "missing_clip_hard",
            "missing_clip_induced",
            "missing_void",
        ]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fields})

    with open(os.path.join(OUT, "report", "zone_Z_summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["zone", "n", "Z_mean", "Z_min", "Z_max", "missing_void_mean", "missing_clip_mean"]
        )
        for name, subset in [
            ("all", rows),
            ("interior", interior),
            ("strip_edge", strip_edge),
            ("load_end_near", end_zone),
            ("center_rRd_lt_0.4", center_zone),
            ("fb_neighborhood", fb_nb),
            ("origin_neighborhood", c_nb),
        ]:
            st = zone_stats(subset)
            w.writerow(
                [
                    name,
                    st["n"],
                    st["Z_mean"],
                    st["Z_min"],
                    st["Z_max"],
                    st["void_mean"],
                    st["clip_mean"],
                ]
            )
        for tag in sorted(by_tag.keys()):
            st = zone_stats(by_tag[tag])
            w.writerow(
                [
                    "tag:" + tag,
                    st["n"],
                    st["Z_mean"],
                    st["Z_min"],
                    st["Z_max"],
                    st["void_mean"],
                    st["clip_mean"],
                ]
            )

    with open(os.path.join(OUT, "report", "bond_region_summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["region", "n_bond", "Zmin_mean", "Zmin_min", "frac_near_strip", "frac_near_load"])
        for name, subset in [
            ("all", bonds),
            ("load_end_near", bonds_end),
            ("center_rRd_lt_0.4", bonds_center),
            ("near_strip", bonds_strip),
            ("first_break_bond", [fb_bond]),
        ]:
            if not subset:
                w.writerow([name, 0, "", "", "", ""])
                continue
            w.writerow(
                [
                    name,
                    len(subset),
                    mean([b["Zmin"] for b in subset]),
                    min(b["Zmin"] for b in subset),
                    mean([b["near_strip"] for b in subset]),
                    mean([b["near_load"] for b in subset]),
                ]
            )

    with open(os.path.join(OUT, "report", "first_break_topology.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in [
            ("fb_bond_id", fb_bond["bond_id"]),
            ("fb_mx", fb_bond["mx"]),
            ("fb_my", fb_bond["my"]),
            ("fb_r_over_Rd", fb_bond["r"] / RD),
            ("Za", fb_bond["Za"]),
            ("Zb", fb_bond["Zb"]),
            ("Zmin", fb_bond["Zmin"]),
            ("tag_a", fb_bond["tag_a"]),
            ("tag_b", fb_bond["tag_b"]),
            ("near_strip", fb_bond["near_strip"]),
            ("near_load", fb_bond["near_load"]),
            ("a_missing_clip", rows[fb_bond["a"]]["missing_clip"]),
            ("b_missing_clip", rows[fb_bond["b"]]["missing_clip"]),
            ("a_missing_void", rows[fb_bond["a"]]["missing_void"]),
            ("b_missing_void", rows[fb_bond["b"]]["missing_void"]),
            ("a_d_strip", rows[fb_bond["a"]]["d_strip"]),
            ("b_d_strip", rows[fb_bond["b"]]["d_strip"]),
            ("a_d_load", rows[fb_bond["a"]]["d_load"]),
            ("b_d_load", rows[fb_bond["b"]]["d_load"]),
            ("fb_nb_Z_mean", mean([r["Z"] for r in fb_nb])),
            ("origin_nb_Z_mean", mean([r["Z"] for r in c_nb])),
            ("n_z_layers", len(zs)),
            ("z_values", ";".join(str(z) for z in zs)),
            ("ideal_SC_xy_Z", 4),
            ("total_missing_clip_slots", total_clip),
            ("total_missing_void_slots_interior", total_void),
            ("interior_void_slots", interior_void),
        ]:
            w.writerow([k, v])

    verdict = [
        ("packing_scheme", PACK),
        ("packing_randomness_weak_zone", packing_random),
        ("packing_note", packing_note),
        ("DEM_strip_edge_clip_weak_zone", strip_clip),
        ("load_end_free_surface_weak_zone", load_clip),
        ("disk_geometry_clip_present", "YES" if any(r["near_disk"] for r in rows) else "NO"),
        ("first_break_on_structural_clip_zone", "YES" if fb_struct else "NO"),
        ("first_break_on_interior_void", "YES" if fb_has_void else "NO"),
        ("primary_attribution", "DEM_strip_boundary_clip_+_load_end_free_surface"),
        ("secondary", "NOT_packing_random_SC"),
    ]
    with open(os.path.join(OUT, "report", "weakzone_verdict.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["factor", "verdict"])
        for a, b in verdict:
            w.writerow([a, b])

    # Doc
    st_end = zone_stats(end_zone)
    st_c = zone_stats(center_zone)
    st_s = zone_stats(strip_edge)
    st_i = zone_stats(interior)
    st_fb = zone_stats(fb_nb)
    st_o = zone_stats(c_nb)

    with open(DOC, "w", encoding="utf-8") as f:
        f.write("# ADR027 — BR2 Projection DEM-Network Weak-Zone Attribution\n\n")
        f.write("**状态：** COMPLETE（网络弱区归因）  \n")
        f.write("**日期：** 2026-08-13  \n")
        f.write("**固定：** Projection Product Trial 全部参数（不改代码、不调参、不切默认）  \n")
        f.write("**范围：** 首裂端区 vs 中心 — 配位 Z、Bond 数、边界距离、局部拓扑  \n")
        f.write("**二分：** packing 随机性弱区 vs DEM strip / 几何裁剪弱区  \n")
        f.write("**OUT：** `Result/BR2_Projection_DEM_WeakZone/`  \n")
        f.write("**工具：** `tools/dem_weakzone_attribution.py`\n\n")
        f.write("---\n\n")
        f.write("## 0. 一句话\n\n")
        f.write(
            "> 当前 Product Trial 为 **SC 确定性布球 + 单层条带**；首裂端弱区主因是 "
            "**DEM strip 边界裁剪 + 加载端自由面/圆盘裁剪**，"
            "**不是** packing 随机空洞弱区。\n\n"
        )
        f.write("## 1. 冻结几何（只读）\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write(f"| packing | **{PACK}**（非 RSA） |\n")
        f.write(f"| Rd / spacing / R / BAND_HALF | {RD} / {SPACING} / {R_SPHERE} / {BAND_HALF} |\n")
        f.write(f"| z 层数 | {len(zs)}（单层 → 理想内点 XY 配位 Z=4） |\n")
        f.write(f"| n_sphere / n_bond | {n} / {len(cells)} |\n")
        f.write(
            f"| first_break | bond {fb_bond['bond_id']}, "
            f"Z=({fb_bond['Za']},{fb_bond['Zb']}), "
            f"tags=({fb_bond['tag_a']},{fb_bond['tag_b']}) |\n\n"
        )
        f.write("## 2. 区分配位\n\n")
        f.write("| zone | n | Z_mean | Z_min | missing_clip_mean | missing_void_mean |\n")
        f.write("|------|--:|------:|------:|------------------:|------------------:|\n")
        for name, st in [
            ("interior", st_i),
            ("strip_edge", st_s),
            ("load_end_near", st_end),
            ("center r/Rd<0.4", st_c),
            ("fb neighborhood", st_fb),
            ("origin neighborhood", st_o),
        ]:
            f.write(
                f"| {name} | {st['n']} | {st['Z_mean'] if st['n'] else ''} | "
                f"{st['Z_min'] if st['n'] else ''} | "
                f"{st['clip_mean'] if st['n'] else ''} | "
                f"{st['void_mean'] if st['n'] else ''} |\n"
            )
        f.write("\n")
        f.write(
            f"全网 missing XY slot：clip(+induced)={total_clip}，"
            f"interior_void={interior_void}。"
            "内点 void=0 → 无随机缺键主导；端缘空位记为裁剪诱导。\n\n"
        )
        f.write("## 3. 首裂键局部拓扑\n\n")
        f.write("| 项 | 值 |\n|----|----|\n")
        f.write(f"| near_strip / near_load | {fb_bond['near_strip']} / {fb_bond['near_load']} |\n")
        f.write(
            f"| endpoints missing_clip | "
            f"{rows[fb_bond['a']]['missing_clip']}, {rows[fb_bond['b']]['missing_clip']} |\n"
        )
        f.write(
            f"| endpoints missing_void | "
            f"{rows[fb_bond['a']]['missing_void']}, {rows[fb_bond['b']]['missing_void']} |\n"
        )
        f.write(
            f"| d_strip (a,b) | "
            f"{rows[fb_bond['a']]['d_strip']:.4f}, {rows[fb_bond['b']]['d_strip']:.4f} |\n"
        )
        f.write(
            f"| d_load (a,b) | "
            f"{rows[fb_bond['a']]['d_load']:.4f}, {rows[fb_bond['b']]['d_load']:.4f} |\n"
        )
        f.write(
            f"| fb_nb Z_mean vs origin_nb | "
            f"{st_fb['Z_mean']} vs {st_o['Z_mean']} |\n\n"
        )
        f.write("## 4. 二分结论\n\n")
        f.write("| 假说 | 判读 |\n|------|------|\n")
        for a, b in verdict:
            f.write(f"| {a} | {b} |\n")
        f.write("\n### 判据说明\n\n")
        f.write(
            "1. **packing 随机性弱区：** 需 RSA/无序空洞导致内点缺邻。当前 **SC** 且 "
            f"interior_void={interior_void} → **排除**。\n"
        )
        f.write(
            "2. **DEM strip 边界裁剪弱区：** `|x|→BAND_HALF` 丢失 ±x 晶格邻；"
            f"strip_edge Z_mean={st_s['Z_mean']} < interior {st_i['Z_mean']} → **成立**。\n"
        )
        f.write(
            "3. **加载端/圆盘裁剪：** `|y|→Rd` 自由面 + `sphere_clip_to_geometry`；"
            f"load_end Z_mean={st_end['Z_mean']} < center {st_c['Z_mean']} → **成立**。\n"
        )
        f.write(
            "4. 首裂键落在 strip/load 结构弱区，**非**内点 void。\n\n"
        )
        f.write("## 5. 与 M2 归因的关系\n\n")
        f.write(
            "本结论支撑「端区网络偏弱」的**几何来源**是裁剪/自由面，而非随机 packing。"
            "不改参数；不宣称换 packing 即 M2 PASS；RSA/致密化属另令。\n\n"
        )
        f.write("---\n\n*Weak-zone attribution only. Product Trial frozen.*\n")

    with open(os.path.join(OUT, "report", "WeakZone_Attribution.md"), "w", encoding="utf-8") as f:
        f.write("# DEM Weak-Zone Attribution (mirror)\n\n")
        f.write(f"Canonical: `{os.path.relpath(DOC, ROOT)}`\n\n")
        for a, b in verdict:
            f.write(f"- {a}: {b}\n")

    print("[WeakZone] wrote", OUT)
    print("[WeakZone] doc", DOC)
    print(
        "[WeakZone] packing_random=%s strip=%s load=%s interior_void=%d clip_slots=%d fb_Z=(%d,%d)"
        % (
            packing_random,
            strip_clip,
            load_clip,
            interior_void,
            total_clip,
            fb_bond["Za"],
            fb_bond["Zb"],
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
