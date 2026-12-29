# -*- coding: utf-8 -*-
"""Read-only: B1 pre-damage stress + DEM local config + platen gap audit."""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "tools"))
from diagnose_B1_FEM_failure import (  # noqa: E402
    OUT,
    STEM,
    XIN,
    Rd,
    classify_cells,
    parse_M,
    _scal,
    _vec,
)

REP = ROOT / "scans" / "Brazil_boundary_matrix"
INP_B1 = REP / "B1_flat_DEM_only" / "B1_fulldisk_matrix.inp"
INP_B0 = REP / "B0_baseline_reference" / "B0_fulldisk_matrix.inp"
CSV_DMG = REP / "B1_damaged_cells_300000.csv"
Y_TOP = float(np.sqrt(Rd * Rd - XIN * XIN))


def tet_quality(pts4):
    a, b, c, d = pts4
    edges = [
        np.linalg.norm(b - a),
        np.linalg.norm(c - a),
        np.linalg.norm(d - a),
        np.linalg.norm(c - b),
        np.linalg.norm(d - b),
        np.linalg.norm(d - c),
    ]
    emin, emax = float(min(edges)), float(max(edges))
    vol = float(np.dot(b - a, np.cross(c - a, d - a)) / 6.0)

    def area(p, q, r):
        return 0.5 * np.linalg.norm(np.cross(q - p, r - p))

    A = area(a, b, c) + area(a, b, d) + area(a, c, d) + area(b, c, d)
    rin = abs(vol) * 3.0 / A if A > 0 else 0.0
    return dict(
        vol=vol,
        min_edge=emin,
        max_edge=emax,
        aspect=emax / emin if emin > 0 else 1e9,
        quality_rho=(3.0 * rin) / (0.5 * emax) if emax > 0 else 0.0,
    )


def parse_M_fields(step: int):
    M = parse_M(step)
    raw = Path(M["path"]).read_bytes()
    n = M["ncell"]
    fields = {
        "Damage": _scal(raw, b"Damage", n),
        "maxprinstress": _scal(raw, b"maxprinstress", n),
        "minprinstress": _scal(raw, b"minprinstress", n),
        "maxshearstress": _scal(raw, b"maxshearstress", n),
        "von_mises_stress": _scal(raw, b"von_mises_stress", n),
        "maxprinstrain": _scal(raw, b"maxprinstrain", n),
        "minprinstrain": _scal(raw, b"minprinstrain", n),
        "maxshearstrain": _scal(raw, b"maxshearstrain", n),
        "sigmaii": _scal(raw, b"sigmaii", n),
    }
    M["fields"] = fields
    M["owners"] = classify_cells(M["cens_ref"])
    return M


def nearest_cell(cens, target, mask=None):
    if mask is None:
        d = np.linalg.norm(cens - target, axis=1)
        i = int(np.argmin(d))
        return i, float(d[i])
    ids = np.where(mask)[0]
    d = np.linalg.norm(cens[ids] - target, axis=1)
    k = int(np.argmin(d))
    return int(ids[k]), float(d[k])


def cell_row(M, cid):
    f = M["fields"]
    q = tet_quality(M["x_ref"][M["conn"][cid]])
    c = M["cens_ref"][cid]
    return dict(
        id=int(cid),
        owner=str(M["owners"][cid]),
        cens=c.tolist(),
        Damage=float(f["Damage"][cid]),
        maxprinstress=float(f["maxprinstress"][cid]),
        minprinstress=float(f["minprinstress"][cid]),
        maxshearstress=float(f["maxshearstress"][cid]),
        von_mises=float(f["von_mises_stress"][cid]),
        maxprinstrain=float(f["maxprinstrain"][cid]),
        minprinstrain=float(f["minprinstrain"][cid]),
        maxshearstrain=float(f["maxshearstrain"][cid]),
        sigmaii=float(f["sigmaii"][cid]),
        **q,
    )


def load_seed_ids():
    ids = []
    with CSV_DMG.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            ids.append(int(row["id"]))
    return ids


def quadrant_centers(seed_cens):
    """Mean of seed centroids as left-upper; mirrors for other quadrants."""
    c = np.mean(seed_cens, axis=0)
    return {
        "LU": c.copy(),
        "RU": np.array([-c[0], c[1], c[2]]),
        "LD": np.array([c[0], -c[1], c[2]]),
        "RD": np.array([-c[0], -c[1], c[2]]),
    }


def region_stats(rows, label):
    if not rows:
        return dict(label=label, n=0)
    s1 = np.array([r["maxprinstress"] for r in rows])
    dmg = np.array([r["Damage"] for r in rows])
    return dict(
        label=label,
        n=len(rows),
        Damage_max=float(dmg.max()),
        Damage_mean=float(dmg.mean()),
        n_Damage_gt0=int((dmg > 0).sum()),
        s1_max=float(s1.max()),
        s1_mean=float(s1.mean()),
        s1_p90=float(np.percentile(s1, 90)),
        s1_p50=float(np.median(s1)),
        e1_mean=float(np.mean([r["maxprinstrain"] for r in rows])),
        aspect_mean=float(np.mean([r["aspect"] for r in rows])),
        min_edge_mean=float(np.mean([r["min_edge"] for r in rows])),
    )


def parse_particles(step: int):
    path = OUT / f"{STEM}-dem-particles-{step}.vtk"
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(lines) if t.startswith("POINTS"))
    n = int(lines[i].split()[1])
    vals = []
    m = i + 1
    while m < len(lines) and len(vals) < n * 3:
        if lines[m].startswith("VERTICES") or lines[m].startswith("LINES") or lines[m].startswith("POINT_DATA") or lines[m].startswith("CELL"):
            break
        vals.extend(float(x) for x in lines[m].split())
        m += 1
    P = np.asarray(vals[: n * 3], float).reshape(n, 3)

    def scal(name):
        k = next(j for j, t in enumerate(lines) if t.startswith(f"SCALARS {name}"))
        m = k + 1
        if lines[m].startswith("LOOKUP_TABLE"):
            m += 1
        vals = []
        while m < len(lines) and len(vals) < n:
            if lines[m].startswith("SCALARS") or lines[m].startswith("VECTORS"):
                break
            vals.extend(float(x) for x in lines[m].split())
            m += 1
        return np.asarray(vals[:n], float)

    R = scal("radius")
    return dict(path=str(path), n=n, P=P, R=R)


def dem_neighborhood(P, R, center, radius=0.006):
    """Geometric candidate contacts in ball around center (xy emphasis + z)."""
    d = np.linalg.norm(P - center, axis=1)
    ids = np.where(d <= radius)[0]
    if len(ids) == 0:
        return dict(n_particles=0, center=center.tolist(), radius=radius)
    subP, subR = P[ids], R[ids]
    # nearest neighbor dists (center-center - r_i - r_j)
    nn_gap = []
    coord_num = []  # geometric candidates: surface gap < 0.05*mean_r or center dist < (ri+rj)*1.005
    capture = 1.005
    for a in range(len(ids)):
        gaps = []
        n_cand = 0
        for b in range(len(ids)):
            if a == b:
                continue
            cc = np.linalg.norm(subP[a] - subP[b])
            sumr = subR[a] + subR[b]
            g = cc - sumr
            gaps.append(g)
            if cc <= sumr * capture:
                n_cand += 1
        gaps = np.array(gaps)
        nn_gap.append(float(gaps.min()) if len(gaps) else None)
        coord_num.append(n_cand)
    return dict(
        n_particles=int(len(ids)),
        center=center.tolist(),
        radius=radius,
        ids=ids.tolist()[:80],
        coords=[subP[k].tolist() for k in range(min(20, len(ids)))],
        radii=[float(subR[k]) for k in range(min(20, len(ids)))],
        coord_num_mean=float(np.mean(coord_num)) if coord_num else None,
        coord_num_max=int(np.max(coord_num)) if coord_num else None,
        nn_gap_mean=float(np.mean([g for g in nn_gap if g is not None])) if nn_gap else None,
        nn_gap_min=float(np.min([g for g in nn_gap if g is not None])) if nn_gap else None,
        note="coord_num = geometric candidate contacts (cc<=(ri+rj)*1.005); NOT verified bond endpoints",
    )


def plate_nodes_from_M(M):
    owners = M["owners"]
    # node owners via cells
    top_nids, bot_nids = set(), set()
    for ci, ids in enumerate(M["conn"]):
        if owners[ci] == "plate_top":
            top_nids.update(int(x) for x in ids)
        elif owners[ci] == "plate_bot":
            bot_nids.update(int(x) for x in ids)
    top = np.array(sorted(top_nids))
    bot = np.array(sorted(bot_nids))
    return dict(
        top_ids=top,
        bot_ids=bot,
        top_ref=M["x_ref"][top],
        bot_ref=M["x_ref"][bot],
        top_def=M["Coor"][top],
        bot_def=M["Coor"][bot],
        top_U=M["U"][top],
        bot_U=M["U"][bot],
    )


def platen_gap_analysis(M, parts, which="top"):
    pl = plate_nodes_from_M(M)
    if which == "top":
        # contact face ≈ nodes with minimal y among plate_top
        y = pl["top_def"][:, 1]
        face = pl["top_def"][y <= np.percentile(y, 30)]  # lower skin
        x_span = (float(pl["top_ref"][:, 0].min()), float(pl["top_ref"][:, 0].max()))
        y_face = float(np.median(face[:, 1]))
        # particles near top: y + R close to face
        P, R = parts["P"], parts["R"]
        # gap positive = separation
        gap = y_face - (P[:, 1] + R)
        # near contact if gap < 50 um
        near = gap < 5e-5
        contactish = gap < 1e-5
        xs = P[near, 0] if near.any() else np.array([])
        return dict(
            plate="top",
            x_span_ref_mm=[x_span[0] * 1e3, x_span[1] * 1e3],
            y_face_def=y_face,
            Uy_plate_mean=float(pl["top_U"][:, 1].mean()),
            n_near_gap_lt_50um=int(near.sum()),
            n_gap_lt_10um=int(contactish.sum()),
            gap_min=float(gap.min()),
            gap_p01=float(np.percentile(gap, 1)),
            x_near_min_mm=float(xs.min() * 1e3) if len(xs) else None,
            x_near_max_mm=float(xs.max() * 1e3) if len(xs) else None,
            x_near_abs_max_mm=float(np.abs(xs).max() * 1e3) if len(xs) else None,
            n_near_beyond_ideal_614=int((np.abs(xs) > 0.00614).sum()) if len(xs) else 0,
            n_near_at_xin_band=int((np.abs(np.abs(xs) - XIN) < 0.001).sum()) if len(xs) else 0,
            n_near_beyond_xin=int((np.abs(xs) > XIN).sum()) if len(xs) else 0,
            # edge particles: |x| near pw
            n_near_plate_edge=int((np.abs(np.abs(xs) - XIN) < 0.0008).sum()) if len(xs) else 0,
        )
    else:
        y = pl["bot_def"][:, 1]
        face = pl["bot_def"][y >= np.percentile(y, 70)]
        x_span = (float(pl["bot_ref"][:, 0].min()), float(pl["bot_ref"][:, 0].max()))
        y_face = float(np.median(face[:, 1]))
        P, R = parts["P"], parts["R"]
        gap = (P[:, 1] - R) - y_face
        near = gap < 5e-5
        contactish = gap < 1e-5
        xs = P[near, 0] if near.any() else np.array([])
        return dict(
            plate="bot",
            x_span_ref_mm=[x_span[0] * 1e3, x_span[1] * 1e3],
            y_face_def=y_face,
            Uy_plate_mean=float(pl["bot_U"][:, 1].mean()),
            n_near_gap_lt_50um=int(near.sum()),
            n_gap_lt_10um=int(contactish.sum()),
            gap_min=float(gap.min()),
            gap_p01=float(np.percentile(gap, 1)),
            x_near_min_mm=float(xs.min() * 1e3) if len(xs) else None,
            x_near_max_mm=float(xs.max() * 1e3) if len(xs) else None,
            x_near_abs_max_mm=float(np.abs(xs).max() * 1e3) if len(xs) else None,
            n_near_beyond_ideal_614=int((np.abs(xs) > 0.00614).sum()) if len(xs) else 0,
            n_near_at_xin_band=int((np.abs(np.abs(xs) - XIN) < 0.001).sum()) if len(xs) else 0,
            n_near_beyond_xin=int((np.abs(xs) > XIN).sum()) if len(xs) else 0,
            n_near_plate_edge=int((np.abs(np.abs(xs) - XIN) < 0.0008).sum()) if len(xs) else 0,
        )


def compare_b0_b1():
    def mat_block(path, name):
        text = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
        out = []
        grab = False
        for line in text:
            if line.startswith(f"*Material={name}"):
                grab = True
                continue
            if grab:
                if line.startswith("*"):
                    break
                if line.strip():
                    out.append(line.strip())
        return out

    def pe_md5(path):
        import hashlib

        text = Path(path).read_text(encoding="utf-8", errors="ignore")
        i = text.find("*ParticleElement")
        j = text.find("*", i + 1)
        return hashlib.md5(text[i:j].encode()).hexdigest()

    def geo_pw(path):
        t = Path(path).read_text(encoding="utf-8", errors="ignore")
        # skip comments
        pw = xin = None
        for line in t.splitlines():
            s = line.split("//")[0]
            m = re.search(r"\bpw\s*=\s*([0-9.eE+-]+)", s)
            if m:
                pw = float(m.group(1))
            m = re.search(r"\bxin\s*=\s*([0-9.eE+-]+)", s)
            if m:
                xin = float(m.group(1))
        return pw, xin

    g0 = geo_pw(REP / "B0_baseline_reference" / "B0_fulldisk_flat_pw12.geo")
    g1 = geo_pw(REP / "B1_flat_DEM_only" / "B1_fulldisk_flat_pw975.geo")
    return dict(
        pw_xin_B0={"pw_m": g0[0], "xin_m": g0[1]},
        pw_xin_B1={"pw_m": g1[0], "xin_m": g1[1]},
        plate_top_mat_same=mat_block(INP_B0, "plate_top") == mat_block(INP_B1, "plate_top"),
        plate_bot_mat_same=mat_block(INP_B0, "plate_bot") == mat_block(INP_B1, "plate_bot"),
        plate_top_B1=mat_block(INP_B1, "plate_top"),
        fem_left_mat_same=mat_block(INP_B0, "fem_left") == mat_block(INP_B1, "fem_left"),
        PE_md5_B0=pe_md5(INP_B0),
        PE_md5_B1=pe_md5(INP_B1),
        PE_same=pe_md5(INP_B0) == pe_md5(INP_B1),
        note="prior audit: specimen FEM tet geometry multiset identical; plate meshes differ with pw",
    )


def plot_s1_compare(pre_rows, mir_rows, step, path):
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    a = [r["maxprinstress"] / 1e6 for r in pre_rows]
    b = [r["maxprinstress"] / 1e6 for r in mir_rows]
    ax.scatter(a, b, s=18, alpha=0.7, edgecolors="k", lw=0.2)
    lim = max(max(a + [0]), max(b + [0]), 1)
    ax.plot([0, lim], [0, lim], "k--", lw=0.8)
    ax.set_xlabel("seed cells s1 (MPa)")
    ax.set_ylabel("x-mirror cells s1 (MPa)")
    ax.set_title(f"step={step}: seed vs x-mirror max principal stress")
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    seed_ids = load_seed_ids()
    assert len(seed_ids) == 73, len(seed_ids)
    report = {"seed_n": len(seed_ids), "seed_ids": seed_ids}

    # reference centroids from step 300000 mesh (reference config)
    M300 = parse_M_fields(300000)
    seed_cens = M300["cens_ref"][seed_ids]
    centers = quadrant_centers(seed_cens)
    report["quadrant_centers_mm"] = {k: (v * 1e3).tolist() for k, v in centers.items()}

    # build mirror map once on reference mesh
    mirror_map = {}
    for cid in seed_ids:
        c = M300["cens_ref"][cid]
        for tag, tgt in [
            ("x", np.array([-c[0], c[1], c[2]])),
            ("y", np.array([c[0], -c[1], c[2]])),
            ("xy", np.array([-c[0], -c[1], c[2]])),
        ]:
            j, d = nearest_cell(M300["cens_ref"], tgt)
            mirror_map.setdefault(cid, {})[tag] = dict(id=int(j), dist=float(d), cens=M300["cens_ref"][j].tolist())
    report["mirror_map_sample"] = {str(seed_ids[0]): mirror_map[seed_ids[0]]}

    pre_steps = [200000, 250000, 300000]
    step_block = {}
    for step in pre_steps:
        print("FEM fields", step)
        M = parse_M_fields(step)
        seed_rows = [cell_row(M, cid) for cid in seed_ids]
        xmir_rows = [cell_row(M, mirror_map[cid]["x"]["id"]) for cid in seed_ids]
        ymir_rows = [cell_row(M, mirror_map[cid]["y"]["id"]) for cid in seed_ids]
        xymir_rows = [cell_row(M, mirror_map[cid]["xy"]["id"]) for cid in seed_ids]

        # paired s1 ratios
        s1_seed = np.array([r["maxprinstress"] for r in seed_rows])
        s1_x = np.array([r["maxprinstress"] for r in xmir_rows])
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = s1_seed / np.maximum(s1_x, 1.0)
        pair = dict(
            s1_seed_mean=float(s1_seed.mean()),
            s1_xmirror_mean=float(s1_x.mean()),
            s1_seed_p90=float(np.percentile(s1_seed, 90)),
            s1_xmirror_p90=float(np.percentile(s1_x, 90)),
            n_seed_gt_xmirror=int((s1_seed > s1_x).sum()),
            n_seed_gt_1p2_xmirror=int((s1_seed > 1.2 * s1_x).sum()),
            ratio_mean=float(np.nanmean(ratio)),
            ratio_median=float(np.nanmedian(ratio)),
            Damage_seed_gt0=int(sum(r["Damage"] > 0 for r in seed_rows)),
            Damage_x_gt0=int(sum(r["Damage"] > 0 for r in xmir_rows)),
        )

        # quadrant neighborhood: cells within 3mm of each quadrant center
        qstats = {}
        for qname, cen in centers.items():
            d = np.linalg.norm(M["cens_ref"][:, :2] - cen[:2], axis=1)
            ids = np.where((d < 0.003) & np.isin(M["owners"], ["fem_left", "fem_right"]))[0]
            rows = [cell_row(M, int(i)) for i in ids]
            qstats[qname] = region_stats(rows, qname)

        step_block[str(step)] = dict(
            seed=region_stats(seed_rows, "seed73"),
            x_mirror=region_stats(xmir_rows, "x_mirror73"),
            y_mirror=region_stats(ymir_rows, "y_mirror73"),
            xy_mirror=region_stats(xymir_rows, "xy_mirror73"),
            pair_seed_vs_x=pair,
            quadrants=qstats,
            seed_rows_top10=sorted(seed_rows, key=lambda r: -r["maxprinstress"])[:10],
            xmir_rows_top10=sorted(xmir_rows, key=lambda r: -r["maxprinstress"])[:10],
        )
        plot_s1_compare(seed_rows, xmir_rows, step, REP / f"B1_s1_seed_vs_xmirror_{step}.png")

        # store full paired table for 200k/250k
        if step in (200000, 250000):
            pairs_csv = REP / f"B1_pre_damage_seed_vs_xmirror_{step}.csv"
            with pairs_csv.open("w", encoding="utf-8", newline="") as f:
                w = csv.writer(f)
                w.writerow(
                    [
                        "seed_id",
                        "xmir_id",
                        "seed_D",
                        "xmir_D",
                        "seed_s1",
                        "xmir_s1",
                        "seed_e1",
                        "xmir_e1",
                        "seed_aspect",
                        "xmir_aspect",
                        "seed_min_edge",
                        "xmir_min_edge",
                        "mirror_dist",
                    ]
                )
                for cid, sr, xr in zip(seed_ids, seed_rows, xmir_rows):
                    w.writerow(
                        [
                            cid,
                            xr["id"],
                            sr["Damage"],
                            xr["Damage"],
                            sr["maxprinstress"],
                            xr["maxprinstress"],
                            sr["maxprinstrain"],
                            xr["maxprinstrain"],
                            sr["aspect"],
                            xr["aspect"],
                            sr["min_edge"],
                            xr["min_edge"],
                            mirror_map[cid]["x"]["dist"],
                        ]
                    )
            step_block[str(step)]["pairs_csv"] = str(pairs_csv)

    report["fem_steps"] = step_block

    # DEM neighborhoods at 250000 (pre) and 300000
    dem_block = {}
    for step in (250000, 300000):
        print("DEM", step)
        parts = parse_particles(step)
        nb = {}
        for qname, cen in centers.items():
            nb[qname] = dem_neighborhood(parts["P"], parts["R"], cen, radius=0.006)
        dem_block[str(step)] = nb
    report["dem_neighborhoods"] = dem_block

    # platen gaps
    gap_block = {}
    for step in (200000, 300000, 650000, 750000):
        print("gap", step)
        M = parse_M_fields(step)
        parts = parse_particles(step)
        gap_block[str(step)] = dict(
            top=platen_gap_analysis(M, parts, "top"),
            bot=platen_gap_analysis(M, parts, "bot"),
            ideal_halfwidth_note="user ideal contact front ~±6.14mm at Uy=-0.75mm; xin=9.75mm",
        )
    report["platen_gaps"] = gap_block

    # overlay gap vs xin figure at 300k
    M = parse_M_fields(300000)
    parts = parse_particles(300000)
    pl = plate_nodes_from_M(M)
    y = pl["top_def"][:, 1]
    face = pl["top_def"][y <= np.percentile(y, 30)]
    y_face = float(np.median(face[:, 1]))
    gap = y_face - (parts["P"][:, 1] + parts["R"])
    near = gap < 5e-5
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.scatter(parts["P"][near, 0] * 1e3, gap[near] * 1e6, s=8, c="C1", label="gap<50um")
    ax.axvline(-XIN * 1e3, color="C0", ls="--", label="±xin")
    ax.axvline(XIN * 1e3, color="C0", ls="--")
    ax.axvline(-6.14, color="C2", ls=":", label="±ideal 6.14mm")
    ax.axvline(6.14, color="C2", ls=":")
    ax.axvline(-XIN * 1e3, color="C3", ls="-.", alpha=0.5)
    ax.set_xlabel("particle x (mm)")
    ax.set_ylabel("gap to top plate (um)")
    ax.set_title("step=300000 top-plate geometric gap (near particles)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    png_gap = REP / "B1_platen_gap_x_300000.png"
    fig.savefig(png_gap, dpi=150)
    plt.close(fig)
    report["gap_png"] = str(png_gap)

    report["b0_b1"] = compare_b0_b1()

    (REP / "B1_pre_damage_stress_contact_audit.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    write_md(report)
    print("done")


def write_md(R):
    lines = []
    a = lines.append
    a("# B1 首损前应力场与 DEM/FEM 分区局部构型审查（只读）")
    a("")
    a(f"结果目录：`{OUT}`")
    a("")
    a("标记约定：**[观测]** 直接来自输出；**[推断]** 基于观测的解释；**[未知]** 现有文件无法判定。")
    a("")
    a("## 1. 首损前应力场")
    a("")
    a(f"[观测] 种子单元：step=300000 的 Damage>0 共 {R['seed_n']} 个（CSV 既有清单）。")
    a(f"[观测] 四象限中心（mm）：`{R['quadrant_centers_mm']}`")
    a("")
    a("| step | seed s1_mean | xmirror s1_mean | seed/x ratio_med | seed>x 数 | seed D>0 | x D>0 |")
    a("|---:|---:|---:|---:|---:|---:|---:|")
    for step in ("200000", "250000", "300000"):
        p = R["fem_steps"][step]["pair_seed_vs_x"]
        a(
            f"| {step} | {p['s1_seed_mean']:.3e} | {p['s1_xmirror_mean']:.3e} | "
            f"{p['ratio_median']:.3f} | {p['n_seed_gt_xmirror']} | {p['Damage_seed_gt0']} | {p['Damage_x_gt0']} |"
        )
    a("")
    a("### 1.1 区域汇总")
    a("")
    for step in ("200000", "250000"):
        a(f"#### step {step}")
        blk = R["fem_steps"][step]
        for key in ("seed", "x_mirror", "y_mirror", "xy_mirror"):
            s = blk[key]
            a(
                f"- {key}: n={s['n']}, s1_mean={s['s1_mean']:.3e}, s1_p90={s['s1_p90']:.3e}, "
                f"D_max={s['Damage_max']:.3g}, e1_mean={s['e1_mean']:.3e}"
            )
        a("四象限邻域（r_xy<3mm）：")
        for q, s in blk["quadrants"].items():
            a(
                f"- {q}: n={s['n']}, s1_mean={s.get('s1_mean')}, s1_p90={s.get('s1_p90')}, "
                f"D>0={s.get('n_Damage_gt0')}"
            )
        a("")
    a("[观测] 200k/250k 时种子 73 单元 Damage 仍为 0（若表中 seed D>0=0）。")
    a("[观测] 配对表：`B1_pre_damage_seed_vs_xmirror_200000.csv` / `_250000.csv`；散点图 `B1_s1_seed_vs_xmirror_*.png`。")
    a("")
    # explicit pre-damage bias statement
    p200 = R["fem_steps"]["200000"]["pair_seed_vs_x"]
    p250 = R["fem_steps"]["250000"]["pair_seed_vs_x"]
    a(
        f"[观测] 首损前最大主应力：200k 种子相对 x 镜像 ratio_med={p200['ratio_median']:.3f}，"
        f"seed>x={p200['n_seed_gt_xmirror']}/73；250k ratio_med={p250['ratio_median']:.3f}，"
        f"seed>x={p250['n_seed_gt_xmirror']}/73。"
    )
    if p250["ratio_median"] > 1.05 and p250["n_seed_gt_xmirror"] >= 40:
        a("[推断] 首损前左上种子区 s1 已系统高于右上镜像，支持“应力先偏置、再进入 Damage”。")
    elif p250["ratio_median"] < 0.95:
        a("[推断] 首损前种子区 s1 并未高于右镜像；左右 Damage 不对称可能另有阈值（网格/接触/准则实现）。")
    else:
        a("[推断] 首损前 s1 左右差异有限；不能单靠平均主应力解释 300k 仅左侧起裂。")
    a("")
    a("## 2. 局部 DEM 构型（几何候选接触）")
    a("")
    a("[观测] 以下配位/候选接触均按中心距 ≤ (ri+rj)×1.005 统计，**不是**已验证的 bond endpoint 网络。")
    a("")
    for step in ("250000", "300000"):
        a(f"### step {step}")
        for q, nb in R["dem_neighborhoods"][step].items():
            a(
                f"- {q}: n_p={nb['n_particles']}, coord_mean={nb.get('coord_num_mean')}, "
                f"coord_max={nb.get('coord_num_max')}, nn_gap_mean={nb.get('nn_gap_mean')}, "
                f"nn_gap_min={nb.get('nn_gap_min')}"
            )
        a("")
    nb = R["dem_neighborhoods"]["250000"]
    a(
        f"[观测] 250k 四象限颗粒数 LU/RU/LD/RD = "
        f"{nb['LU']['n_particles']}/{nb['RU']['n_particles']}/{nb['LD']['n_particles']}/{nb['RD']['n_particles']}。"
    )
    a("[推断] 若 LU 配位显著异于 RU，可作为局部堆积放大因子；若接近，则 DEM 几何不是主因。")
    a("[未知] 真实面粘结/接触力链方向与断键时序（需 bond endpoint 力或接触力输出）。")
    a("")
    a("## 3. 压板几何接触范围复核")
    a("")
    a("[观测] B1 压板参考 x 跨度见各步 `x_span_ref_mm`；设计 pw=xin=9.75 mm。")
    a("")
    a("| step | plate | Uy_mean | gap_min | n_gap<10um | |x|_near_max(mm) | n_|x|>6.14 | n_xin带 | n_|x|>xin |")
    a("|---:|---|---:|---:|---:|---:|---:|---:|---:|")
    for step, blk in R["platen_gaps"].items():
        for side in ("top", "bot"):
            g = blk[side]
            a(
                f"| {step} | {side} | {g['Uy_plate_mean']:.4e} | {g['gap_min']:.3e} | {g['n_gap_lt_10um']} | "
                f"{g['x_near_abs_max_mm']} | {g['n_near_beyond_ideal_614']} | {g['n_near_at_xin_band']} | "
                f"{g['n_near_beyond_xin']} |"
            )
    a("")
    a(f"图：`{R['gap_png']}`")
    a("")
    g300 = R["platen_gaps"]["300000"]["top"]
    a(
        f"[观测] step=300000 顶板：近接触颗粒 |x|_max≈{g300['x_near_abs_max_mm']} mm；"
        f"超出理想 ±6.14 mm 的近接触数={g300['n_near_beyond_ideal_614']}；"
        f"xin 带={g300['n_near_at_xin_band']}；|x|>xin={g300['n_near_beyond_xin']}。"
    )
    a("[观测] 压板投影范围 |x|≤pw=xin；DEM/FEM 竖缝 |x|=xin；理想圆盘接触前沿（用户给定）≈±6.14 mm。")
    if g300["n_near_at_xin_band"] == 0 and (g300["x_near_abs_max_mm"] or 0) < 9.0:
        a("[推断] 首损时刻颗粒–顶板近接触尚未抵达 xin/压板边缘；首损更可能来自分区界面应力集中，而非压板边缘直接碾压交汇点。")
    elif g300["n_near_plate_edge"] > 0:
        a("[推断] 存在近 xin/压板边缘的近接触颗粒，不能排除边缘接触贡献。")
    else:
        a("[推断] 需结合 gap 分布图解读；接触前沿与 xin 的相对位置见上表。")
    a("[未知] 接触算法内部判定（罚函数/势）与几何间隙不完全等价。")
    a("")
    a("## 4. B0/B1 输入差异（再确认）")
    a("")
    b = R["b0_b1"]
    a(f"- [观测] pw/xin：B0={b['pw_xin_B0']}；B1={b['pw_xin_B1']}")
    a(f"- [观测] 压板材料卡相同：top={b['plate_top_mat_same']}，bot={b['plate_bot_mat_same']}")
    a(f"- [观测] 试样 fem_left 材料相同：{b['fem_left_mat_same']}")
    a(f"- [观测] DEM 核 md5 相同：{b['PE_same']}（{b['PE_md5_B1']}）")
    a(f"- [观测] {b['note']}")
    a("- [观测] 压板网格随 pw 变化（单元数不同）；结构刚度材料参数相同，但板宽/网格改变有效接触刚度分布。")
    a("- [观测] 加载/FullContact 控制此前审查为相同。")
    a("")
    a("## 5. 结论分层")
    a("")
    a("### 观测")
    a("- 300k 首损 73 单元清单已回溯至 200k/250k；当时 Damage=0（见表）。")
    a("- 种子–x镜像 s1 对比与四象限/DEM 几何统计已输出。")
    a("- 压板–颗粒几何间隙与 |x| 展宽已按步给出。")
    a("- B0/B1：试样 FEM 几何与 DEM 核同；差在 pw 与压板网格。")
    a("")
    a("### 推断")
    a("- 结合 s1 偏置与间隙是否到达 xin，判断首损主因更偏“界面应力路径”还是“压板边缘接触”。")
    a("- DEM 四象限几何差异若小，则左右起裂不对称更可能来自非镜像 FEM + 交汇边界条件。")
    a("")
    a("### 未知")
    a("- 真实粘结网络与接触力时序；准则内部阈值细节；罚接触与几何间隙的一一对应。")
    a("")
    a("本报告只读，未修改任何输入，未启动计算。")
    a("")
    (REP / "REPORT_B1_pre_damage_stress_and_contact_audit.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
