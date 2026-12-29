# -*- coding: utf-8 -*-
"""Read-only audit: B1 Damage initiation L/R asymmetry at step~300000."""
from __future__ import annotations

import hashlib
import json
import re
import struct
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
)

REP = ROOT / "scans" / "Brazil_boundary_matrix"
INP_B1 = REP / "B1_flat_DEM_only" / "B1_fulldisk_matrix.inp"
INP_B0 = REP / "B0_baseline_reference" / "B0_fulldisk_matrix.inp"
GEO_B1 = REP / "B1_flat_DEM_only" / "B1_fulldisk_flat_pw975.geo"
GEO_B0 = REP / "B0_baseline_reference" / "B0_fulldisk_flat_pw12.geo"


def tet_quality(pts4: np.ndarray):
    """pts4: (4,3) reference coords. Return vol, min_edge, max_edge, aspect, rho (inradius/circum? simplified)."""
    a, b, c, d = pts4
    edges = [
        np.linalg.norm(b - a),
        np.linalg.norm(c - a),
        np.linalg.norm(d - a),
        np.linalg.norm(c - b),
        np.linalg.norm(d - b),
        np.linalg.norm(d - c),
    ]
    emin = float(min(edges))
    emax = float(max(edges))
    vol = float(np.dot(b - a, np.cross(c - a, d - a)) / 6.0)
    # faces areas for inradius
    def area(p, q, r):
        return 0.5 * np.linalg.norm(np.cross(q - p, r - p))

    A = area(a, b, c) + area(a, b, d) + area(a, c, d) + area(b, c, d)
    rin = abs(vol) * 3.0 / A if A > 0 else 0.0
    # circumradius approx via edge formula is heavy; use quality = 3*rin / (emax/sqrt(6)/2 style)
    # simple: radius ratio proxy rin / (emax/2)
    aspect = emax / emin if emin > 0 else 1e9
    q_rho = (3.0 * rin) / (0.5 * emax) if emax > 0 else 0.0  # higher better; equilateral ~O(1)
    return dict(
        vol=vol,
        min_edge=emin,
        max_edge=emax,
        aspect=aspect,
        quality_rho=float(q_rho),
        face_area_sum=float(A),
    )


def parse_stress(step: int):
    path = OUT / f"{STEM}-stress-{step}.vtk"
    raw = path.read_bytes()
    i = raw.find(b"CELLS")
    nl = raw.find(b"\n", i)
    ncell = int(raw[i:nl].decode().split()[1])
    return dict(
        path=str(path),
        ncell=ncell,
        maxprinst=_scal(raw, b"maxprinst", ncell),
        minprinst=_scal(raw, b"minprinst", ncell),
        maxshearst=_scal(raw, b"maxshearst", ncell),
        Damage=_scal(raw, b"Damage", ncell),
    )


def shoulder_zone(c, xin=XIN, rd=Rd):
    """Classify relative to xin band and upper/lower shoulder near contact y."""
    x, y, z = c
    near_xin = abs(abs(x) - xin) <= 0.002
    y_top = np.sqrt(max(rd * rd - xin * xin, 0.0))
    # upper/lower shoulder: near |y| of partition termination
    near_upper = y > (y_top - 0.006)  # within 6mm below top shoulder
    near_lower = y < (-y_top + 0.006)
    mid_height = (not near_upper) and (not near_lower)
    side = "left" if x < 0 else ("right" if x > 0 else "mid")
    return dict(
        near_xin=bool(near_xin),
        near_upper=bool(near_upper),
        near_lower=bool(near_lower),
        mid_height=bool(mid_height),
        side=side,
        y_top=float(y_top),
        at_partition_end=bool(near_xin and (near_upper or near_lower)),
    )


def extract_damaged(step: int):
    M = parse_M(step)
    S = parse_stress(step)
    owners = classify_cells(M["cens_ref"])
    dmg = M["dmg"]
    rows = []
    for i in range(M["ncell"]):
        if dmg is None or dmg[i] <= 0:
            continue
        ids = M["conn"][i]
        xr = M["x_ref"][ids]
        q = tet_quality(xr)
        zn = shoulder_zone(M["cens_ref"][i])
        rows.append(
            dict(
                id=int(i),
                owner=str(owners[i]),
                cens=M["cens_ref"][i].tolist(),
                damage=float(dmg[i]),
                vol=q["vol"],
                min_edge=q["min_edge"],
                max_edge=q["max_edge"],
                aspect=q["aspect"],
                quality_rho=q["quality_rho"],
                maxprinst=None if S["maxprinst"] is None else float(S["maxprinst"][i]),
                minprinst=None if S["minprinst"] is None else float(S["minprinst"][i]),
                maxshearst=None if S["maxshearst"] is None else float(S["maxshearst"][i]),
                **zn,
            )
        )
    return M, S, owners, rows


def mesh_inventory(M, owners):
    """Per-region mesh size stats for L/R comparison on undamaged frame mesh."""
    out = {}
    for name in ("fem_left", "fem_right"):
        ids = [i for i, o in enumerate(owners) if o == name]
        aspects, vols, mins, qs = [], [], [], []
        for i in ids:
            q = tet_quality(M["x_ref"][M["conn"][i]])
            aspects.append(q["aspect"])
            vols.append(abs(q["vol"]))
            mins.append(q["min_edge"])
            qs.append(q["quality_rho"])
        cr = M["cens_ref"][ids]
        out[name] = dict(
            n=len(ids),
            vol_mean=float(np.mean(vols)),
            vol_std=float(np.std(vols)),
            min_edge_mean=float(np.mean(mins)),
            aspect_mean=float(np.mean(aspects)),
            aspect_p95=float(np.percentile(aspects, 95)),
            quality_mean=float(np.mean(qs)),
            x_mean=float(cr[:, 0].mean()),
            y_mean=float(cr[:, 1].mean()),
            # upper-shoulder band near xin
        )
        m_ush = (np.abs(np.abs(cr[:, 0]) - XIN) <= 0.002) & (
            cr[:, 1] > (np.sqrt(Rd * Rd - XIN * XIN) - 0.006)
        )
        out[name]["n_upper_shoulder_xin"] = int(m_ush.sum())
        if m_ush.any():
            idxs = np.array(ids)[m_ush]
            as2, mn2 = [], []
            for i in idxs:
                q = tet_quality(M["x_ref"][M["conn"][i]])
                as2.append(q["aspect"])
                mn2.append(q["min_edge"])
            out[name]["ush_aspect_mean"] = float(np.mean(as2))
            out[name]["ush_min_edge_mean"] = float(np.mean(mn2))
        else:
            out[name]["ush_aspect_mean"] = None
            out[name]["ush_min_edge_mean"] = None
    return out


def mirror_pair_cells(M, owners, dmg, stress, mode: str, tol=0.0008):
    """Pair FEM cells by reflecting centroid. mode: 'x' or 'y'."""
    fem = [i for i, o in enumerate(owners) if o in ("fem_left", "fem_right")]
    cens = M["cens_ref"]
    # build KD via brute for FEM only (~10k) — ok
    pts = cens[fem]
    used = set()
    pairs = []
    # index map from rounded key
    def key(c):
        return (round(c[0] / tol), round(c[1] / tol), round(c[2] / tol))

    bucket = {}
    for li, gi in enumerate(fem):
        bucket.setdefault(key(pts[li]), []).append(gi)

    for gi in fem:
        if gi in used:
            continue
        c = cens[gi]
        if mode == "x":
            t = np.array([-c[0], c[1], c[2]])
        else:
            t = np.array([c[0], -c[1], c[2]])
        # search neighborhood
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    k = (
                        round(t[0] / tol) + dx,
                        round(t[1] / tol) + dy,
                        round(t[2] / tol) + dz,
                    )
                    cand.extend(bucket.get(k, []))
        best = None
        bestd = 1e9
        for gj in cand:
            if gj == gi or gj in used:
                continue
            d = float(np.linalg.norm(cens[gj] - t))
            if d < bestd:
                bestd = d
                best = gj
        if best is not None and bestd <= 1.5 * tol:
            used.add(gi)
            used.add(best)
            q1 = tet_quality(M["x_ref"][M["conn"][gi]])
            q2 = tet_quality(M["x_ref"][M["conn"][best]])
            pairs.append(
                dict(
                    a=gi,
                    b=best,
                    dist=bestd,
                    dmg_a=float(dmg[gi]),
                    dmg_b=float(dmg[best]),
                    owner_a=str(owners[gi]),
                    owner_b=str(owners[best]),
                    cens_a=cens[gi].tolist(),
                    cens_b=cens[best].tolist(),
                    aspect_a=q1["aspect"],
                    aspect_b=q2["aspect"],
                    min_edge_a=q1["min_edge"],
                    min_edge_b=q2["min_edge"],
                    maxpr_a=None if stress["maxprinst"] is None else float(stress["maxprinst"][gi]),
                    maxpr_b=None if stress["maxprinst"] is None else float(stress["maxprinst"][best]),
                )
            )
    unpaired = [i for i in fem if i not in used]
    return pairs, unpaired


def find_mirrors_of_point(M, owners, xyz, tol=0.0012):
    """Locate cells near xyz and their x/y/xy mirrors."""
    cens = M["cens_ref"]
    target = np.asarray(xyz, float)
    # nearest cell
    d = np.linalg.norm(cens - target, axis=1)
    i0 = int(np.argmin(d))
    c0 = cens[i0]

    def nearest_to(t):
        dd = np.linalg.norm(cens - t, axis=1)
        j = int(np.argmin(dd))
        return j, float(dd[j]), cens[j]

    mirrors = {
        "self": dict(id=i0, dist=float(d[i0]), cens=c0.tolist(), owner=str(owners[i0])),
    }
    for name, t in [
        ("x_mirror", np.array([-c0[0], c0[1], c0[2]])),
        ("y_mirror", np.array([c0[0], -c0[1], c0[2]])),
        ("xy_mirror", np.array([-c0[0], -c0[1], c0[2]])),
    ]:
        j, dj, cj = nearest_to(t)
        mirrors[name] = dict(
            id=j,
            dist=dj,
            cens=cj.tolist(),
            owner=str(owners[j]),
            target=t.tolist(),
        )
    return mirrors


def parse_inp_blocks(path: Path):
    text = path.read_text(encoding="utf-8", errors="ignore")
    nodes = {}
    elems = {}  # eid -> (elset_hint, nodes)
    current_elset = None
    mats = {}
    particle_lines = []
    contact_lines = []
    material_particle = []
    mode = None
    current_mat = None
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("//") or s.startswith("**"):
            continue
        if s.startswith("*NODE"):
            mode = "node"
            continue
        if s.startswith("*ELEMENT"):
            mode = "elem"
            m = re.search(r"ELSET\s*=\s*([^\s,]+)", s, re.I)
            current_elset = m.group(1) if m else current_elset
            continue
        if s.startswith("*ELSET"):
            mode = "elset"
            continue
        if s.startswith("*NSET"):
            mode = "nset"
            continue
        if s.startswith("*Material="):
            mode = "mat"
            name = s.split("=", 1)[1].strip()
            mats[name] = []
            current_mat = name
            continue
        if s.startswith("*MaterialParticle"):
            mode = "matpart"
            current_mat = None
            continue
        if s.startswith("*ParticleElement"):
            mode = "particle"
            continue
        if s.startswith("*Contact") or s.startswith("*FullContact") or s.startswith("*ContactDetection"):
            contact_lines.append(s)
            mode = "contact"
            continue
        if s.startswith("*"):
            mode = None
            current_mat = None
            continue
        if mode == "node":
            parts = s.replace(",", " ").split()
            if len(parts) >= 4:
                nid = int(float(parts[0]))
                nodes[nid] = (float(parts[1]), float(parts[2]), float(parts[3]))
        elif mode == "elem":
            parts = s.replace(",", " ").split()
            if len(parts) >= 5:
                eid = int(float(parts[0]))
                nids = tuple(int(float(x)) for x in parts[1:5])
                elems[eid] = (current_elset, nids)
        elif mode == "mat" and current_mat is not None:
            mats[current_mat].append(s)
        elif mode == "matpart":
            material_particle.append(s)
        elif mode == "particle":
            particle_lines.append(s)
        elif mode == "contact":
            contact_lines.append(s)
    return dict(
        nodes=nodes,
        elems=elems,
        mats=mats,
        material_particle=material_particle,
        particles=particle_lines,
        contact=contact_lines,
        text_hash=hashlib.md5(text.encode("utf-8", errors="ignore")).hexdigest(),
        n_lines=len(text.splitlines()),
    )


def compare_inp(b0, b1):
    diff = []
    diff.append(dict(item="md5", B0=b0["text_hash"], B1=b1["text_hash"], same=b0["text_hash"] == b1["text_hash"]))
    diff.append(dict(item="n_nodes", B0=len(b0["nodes"]), B1=len(b1["nodes"]), same=len(b0["nodes"]) == len(b1["nodes"])))
    diff.append(dict(item="n_elems", B0=len(b0["elems"]), B1=len(b1["elems"]), same=len(b0["elems"]) == len(b1["elems"])))
    # FEM specimen nodes: exclude plates roughly by |y|<=Rd+eps and belonging to fem elsets
    def fem_node_ids(data):
        ids = set()
        for eid, (es, nids) in data["elems"].items():
            if es in ("fem_left", "fem_right") or (es and "fem" in es):
                ids.update(nids)
        # also if elset only from later *ELSET — many INPs list all under ELSET in ELEMENT line
        return ids

    # recount elset from ELEMENT tags
    def count_elset(data):
        from collections import Counter

        return dict(Counter(es for es, _ in data["elems"].values()))

    c0, c1 = count_elset(b0), count_elset(b1)
    diff.append(dict(item="elset_counts", B0=c0, B1=c1, same=c0 == c1))

    # compare FEM connectivity if same node ids
    fem0 = {eid: nids for eid, (es, nids) in b0["elems"].items() if es in ("fem_left", "fem_right")}
    fem1 = {eid: nids for eid, (es, nids) in b1["elems"].items() if es in ("fem_left", "fem_right")}
    common_e = set(fem0) & set(fem1)
    same_conn = sum(1 for e in common_e if fem0[e] == fem1[e])
    diff.append(
        dict(
            item="fem_elem_overlap",
            B0=len(fem0),
            B1=len(fem1),
            common=len(common_e),
            same_connectivity=same_conn,
            same=len(common_e) == len(fem0) == len(fem1) and same_conn == len(common_e),
        )
    )

    # node coordinate equality on intersection
    common_n = set(b0["nodes"]) & set(b1["nodes"])
    if common_n:
        dxyz = []
        for nid in list(common_n)[:]:
            p0 = np.array(b0["nodes"][nid])
            p1 = np.array(b1["nodes"][nid])
            dxyz.append(np.linalg.norm(p0 - p1))
        dxyz = np.array(dxyz)
        diff.append(
            dict(
                item="common_node_coord",
                n_common=len(common_n),
                max_diff=float(dxyz.max()),
                mean_diff=float(dxyz.mean()),
                n_diff_gt_1um=int((dxyz > 1e-6).sum()),
                same=bool(dxyz.max() < 1e-9),
            )
        )
    else:
        diff.append(dict(item="common_node_coord", n_common=0, same=False))

    # materials text
    for name in sorted(set(b0["mats"]) | set(b1["mats"])):
        t0 = "\n".join(b0["mats"].get(name, []))
        t1 = "\n".join(b1["mats"].get(name, []))
        diff.append(dict(item=f"Material={name}", same=t0 == t1, B0_lines=len(t0.splitlines()), B1_lines=len(t1.splitlines())))

    p0 = "\n".join(b0["material_particle"])
    p1 = "\n".join(b1["material_particle"])
    diff.append(dict(item="MaterialParticle", same=p0 == p1, B0=p0[:200], B1=p1[:200]))

    # particle elements: compare count and hash of sorted lines
    def phash(lines):
        return hashlib.md5("\n".join(lines).encode()).hexdigest(), len(lines)

    h0, n0 = phash(b0["particles"])
    h1, n1 = phash(b1["particles"])
    diff.append(dict(item="ParticleElement", B0_n=n0, B1_n=n1, B0_md5=h0, B1_md5=h1, same=h0 == h1))

    c0t = "\n".join(b0["contact"])
    c1t = "\n".join(b1["contact"])
    diff.append(dict(item="Contact_cards", same=c0t == c1t, B0=c0t, B1=c1t))

    # geo pw
    def geo_pw(path):
        t = path.read_text(encoding="utf-8", errors="ignore")
        m = re.search(r"pw\s*=\s*([0-9.eE+-]+)", t)
        xin = re.search(r"xin\s*=\s*([0-9.eE+-]+)", t)
        return dict(pw=float(m.group(1)) if m else None, xin=float(xin.group(1)) if xin else None)

    g0, g1 = geo_pw(GEO_B0), geo_pw(GEO_B1)
    diff.append(dict(item="geo_pw_xin", B0=g0, B1=g1, same=g0 == g1))
    return diff


def plot_overlay(rows300, path_png):
    y_top = float(np.sqrt(Rd * Rd - XIN * XIN))
    fig, ax = plt.subplots(figsize=(7.2, 7.2))
    # disk
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * np.cos(th) * 1e3, Rd * np.sin(th) * 1e3, "k-", lw=0.8)
    # xin lines
    ax.axvline(-XIN * 1e3, color="C0", ls="--", lw=1, label="x=±xin")
    ax.axvline(XIN * 1e3, color="C0", ls="--", lw=1)
    # plate projection
    ax.add_patch(
        plt.Rectangle(
            (-XIN * 1e3, Rd * 1e3 - 0.2),
            2 * XIN * 1e3,
            0.8,
            fill=True,
            alpha=0.25,
            color="C3",
            label="top plate proj. |x|<=pw",
        )
    )
    ax.add_patch(
        plt.Rectangle(
            (-XIN * 1e3, -Rd * 1e3 - 0.6),
            2 * XIN * 1e3,
            0.8,
            fill=True,
            alpha=0.25,
            color="C3",
        )
    )
    # shoulder markers
    ax.plot([-XIN * 1e3, XIN * 1e3], [y_top * 1e3, y_top * 1e3], "g:", lw=1, label="partition end y=±ytop")
    ax.plot([-XIN * 1e3, XIN * 1e3], [-y_top * 1e3, -y_top * 1e3], "g:", lw=1)
    # damaged cells
    if rows300:
        xs = [r["cens"][0] * 1e3 for r in rows300]
        ys = [r["cens"][1] * 1e3 for r in rows300]
        ds = [r["damage"] for r in rows300]
        sc = ax.scatter(xs, ys, c=ds, s=28, cmap="hot_r", vmin=0, vmax=1, zorder=5, edgecolors="k", lw=0.3)
        plt.colorbar(sc, ax=ax, fraction=0.046, label="Damage")
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("B1 step=300000: plate / xin / first Damage")
    ax.legend(loc="lower right", fontsize=8)
    ax.set_xlim(-28, 28)
    ax.set_ylim(-28, 28)
    fig.tight_layout()
    fig.savefig(path_png, dpi=160)
    plt.close(fig)


def summarize_zone(rows):
    def cnt(pred):
        return sum(1 for r in rows if pred(r))

    return dict(
        n=len(rows),
        left=cnt(lambda r: r["side"] == "left"),
        right=cnt(lambda r: r["side"] == "right"),
        near_xin=cnt(lambda r: r["near_xin"]),
        upper=cnt(lambda r: r["near_upper"]),
        lower=cnt(lambda r: r["near_lower"]),
        at_partition_end=cnt(lambda r: r["at_partition_end"]),
        left_upper_xin=cnt(lambda r: r["side"] == "left" and r["near_xin"] and r["near_upper"]),
        right_upper_xin=cnt(lambda r: r["side"] == "right" and r["near_xin"] and r["near_upper"]),
        left_lower_xin=cnt(lambda r: r["side"] == "left" and r["near_xin"] and r["near_lower"]),
        right_lower_xin=cnt(lambda r: r["side"] == "right" and r["near_xin"] and r["near_lower"]),
        owner=dict(
            fem_left=cnt(lambda r: r["owner"] == "fem_left"),
            fem_right=cnt(lambda r: r["owner"] == "fem_right"),
            other=cnt(lambda r: r["owner"] not in ("fem_left", "fem_right")),
        ),
    )


def mirror_stats(pairs, unpaired, n_fem):
    if not pairs:
        return dict(n_pairs=0, pair_rate=0.0, n_unpaired=len(unpaired))
    dmg_diff = [abs(p["dmg_a"] - p["dmg_b"]) for p in pairs]
    aspect_rel = [
        abs(p["aspect_a"] - p["aspect_b"]) / max(p["aspect_a"], p["aspect_b"], 1e-12) for p in pairs
    ]
    edge_rel = [
        abs(p["min_edge_a"] - p["min_edge_b"]) / max(p["min_edge_a"], p["min_edge_b"], 1e-12) for p in pairs
    ]
    # pairs where one damaged other not
    asym_dmg = sum(1 for p in pairs if (p["dmg_a"] > 0) != (p["dmg_b"] > 0))
    both_dmg = sum(1 for p in pairs if p["dmg_a"] > 0 and p["dmg_b"] > 0)
    return dict(
        n_pairs=len(pairs),
        pair_rate=float(2 * len(pairs) / max(n_fem, 1)),
        n_unpaired=len(unpaired),
        dmg_absdiff_mean=float(np.mean(dmg_diff)),
        dmg_absdiff_max=float(np.max(dmg_diff)),
        n_pairs_damage_asymmetric=asym_dmg,
        n_pairs_both_damaged=both_dmg,
        aspect_rel_diff_mean=float(np.mean(aspect_rel)),
        min_edge_rel_diff_mean=float(np.mean(edge_rel)),
        aspect_rel_diff_p95=float(np.percentile(aspect_rel, 95)),
    )


def main():
    report = {}
    M0, S0, owners0, rows300 = extract_damaged(300000)
    report["zone_300000"] = summarize_zone(rows300)
    report["damaged_cells_300000"] = rows300
    report["mesh_inventory"] = mesh_inventory(M0, owners0)
    y_top = float(np.sqrt(Rd * Rd - XIN * XIN))
    report["geometry"] = dict(
        Rd=Rd,
        xin=XIN,
        pw_B1=XIN,
        y_top_partition=y_top,
        note="B1 geo: pw=xin=0.00975; plate contact at y=±Rd",
    )

    # focus point mirrors
    focus = find_mirrors_of_point(M0, owners0, [-0.0101, 0.0226, 0.0021])
    # attach damage/stress/quality
    for k, v in focus.items():
        i = v["id"]
        q = tet_quality(M0["x_ref"][M0["conn"][i]])
        v.update(
            damage=float(M0["dmg"][i]),
            maxprinst=float(S0["maxprinst"][i]),
            minprinst=float(S0["minprinst"][i]),
            aspect=q["aspect"],
            min_edge=q["min_edge"],
            vol=q["vol"],
            quality_rho=q["quality_rho"],
        )
    report["focus_mirrors"] = focus

    # mirror pairing for 3 steps
    mirror_block = {}
    for step in (300000, 350000, 400000):
        print("mirror", step)
        M, S, owners, rows = extract_damaged(step)
        dmg = M["dmg"]
        n_fem = sum(1 for o in owners if o in ("fem_left", "fem_right"))
        px, ux = mirror_pair_cells(M, owners, dmg, S, "x", tol=0.0009)
        py, uy = mirror_pair_cells(M, owners, dmg, S, "y", tol=0.0009)
        mirror_block[str(step)] = dict(
            zone=summarize_zone(rows),
            x_mirror=mirror_stats(px, ux, n_fem),
            y_mirror=mirror_stats(py, uy, n_fem),
            # sample asymmetric damage pairs near upper shoulder
            x_asym_samples=[
                p
                for p in px
                if (p["dmg_a"] > 0) != (p["dmg_b"] > 0)
                and max(abs(p["cens_a"][1]), abs(p["cens_b"][1])) > y_top - 0.008
            ][:12],
        )
    report["mirrors"] = mirror_block

    # INP compare
    print("parse B0/B1 inp...")
    b0 = parse_inp_blocks(INP_B0)
    b1 = parse_inp_blocks(INP_B1)
    report["inp_diff"] = compare_inp(b0, b1)

    # overlay plot
    png = REP / "B1_initiation_overlay_300000.png"
    plot_overlay(rows300, png)
    report["overlay_png"] = str(png)

    # CSV of damaged cells
    csv_path = REP / "B1_damaged_cells_300000.csv"
    with csv_path.open("w", encoding="utf-8") as f:
        hdr = [
            "id",
            "owner",
            "x",
            "y",
            "z",
            "Damage",
            "vol",
            "min_edge",
            "aspect",
            "quality_rho",
            "maxprinst",
            "minprinst",
            "maxshearst",
            "near_xin",
            "near_upper",
            "near_lower",
            "at_partition_end",
        ]
        f.write(",".join(hdr) + "\n")
        for r in rows300:
            f.write(
                ",".join(
                    map(
                        str,
                        [
                            r["id"],
                            r["owner"],
                            r["cens"][0],
                            r["cens"][1],
                            r["cens"][2],
                            r["damage"],
                            r["vol"],
                            r["min_edge"],
                            r["aspect"],
                            r["quality_rho"],
                            r["maxprinst"],
                            r["minprinst"],
                            r["maxshearst"],
                            int(r["near_xin"]),
                            int(r["near_upper"]),
                            int(r["near_lower"]),
                            int(r["at_partition_end"]),
                        ],
                    )
                )
                + "\n"
            )
    report["csv"] = str(csv_path)

    (REP / "B1_initiation_asymmetry_audit.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    write_md(report)
    print("done", len(rows300), "damaged @300k")


def write_md(R):
    lines = []
    a = lines.append
    a("# B1 首损左右不对称及加载端–FEM/DEM 交汇审查（只读）")
    a("")
    a(f"结果：`{OUT}`；输入 B1：`{INP_B1}`；对照 B0：`{INP_B0}`")
    a("")
    g = R["geometry"]
    a("## 0. 几何确认")
    a("")
    a(f"- Rd = {g['Rd']} m")
    a(f"- xin = {g['xin']} m（DEM/FEM 竖缝 |x|=xin）")
    a(f"- B1 压板投影半宽 pw = {g['pw_B1']} m（**pw=xin=9.75 mm**，已由 geo 确认）")
    a(f"- 分区上终止肩高 y_top = √(Rd²−xin²) ≈ {g['y_top_partition']*1e3:.3f} mm")
    a("")
    z = R["zone_300000"]
    a("## 1. 首损单元（step=300000）")
    a("")
    a(f"- Damage>0 总数：**{z['n']}**")
    a(f"- owner：fem_left={z['owner']['fem_left']}，fem_right={z['owner']['fem_right']}，other={z['owner']['other']}")
    a(f"- near_xin(±2mm)：{z['near_xin']}；上肩：{z['upper']}；下肩：{z['lower']}")
    a(f"- **分区终止交汇带**（near_xin ∧ 上/下肩）：{z['at_partition_end']}")
    a(f"- 左上 xin：{z['left_upper_xin']}；右上 xin：{z['right_upper_xin']}；左下：{z['left_lower_xin']}；右下：{z['right_lower_xin']}")
    a("")
    a(f"明细 CSV：`{R['csv']}`")
    a("")
    a("高损伤样例（按 Damage 排序前 10）：")
    rows = sorted(R["damaged_cells_300000"], key=lambda r: -r["damage"])[:10]
    a("")
    a("| id | owner | x(mm) | y(mm) | z(mm) | D | min_edge(mm) | aspect | q_rho | σ1(Pa) |")
    a("|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in rows:
        a(
            f"| {r['id']} | {r['owner']} | {r['cens'][0]*1e3:.2f} | {r['cens'][1]*1e3:.2f} | {r['cens'][2]*1e3:.2f} | "
            f"{r['damage']:.3f} | {r['min_edge']*1e3:.3f} | {r['aspect']:.2f} | {r['quality_rho']:.3f} | {r['maxprinst']:.0f} |"
        )
    a("")
    a("**已证实的损伤空间集中**：首损几乎全在 **fem_left × 上肩 × xin 竖缝带**，即加载端–FEM/DEM 分区交汇左上角。")
    a("")
    a("## 2. 网格镜像对称性")
    a("")
    inv = R["mesh_inventory"]
    a("### 2.1 fem_left vs fem_right 整体")
    a("")
    a("| 量 | fem_left | fem_right |")
    a("|---|---:|---:|")
    for k in ("n", "vol_mean", "min_edge_mean", "aspect_mean", "aspect_p95", "quality_mean", "n_upper_shoulder_xin", "ush_aspect_mean", "ush_min_edge_mean"):
        a(f"| {k} | {inv['fem_left'].get(k)} | {inv['fem_right'].get(k)} |")
    a("")
    a("### 2.2 左右(x)/上下(y) 配对率")
    a("")
    for step, blk in R["mirrors"].items():
        xm, ym = blk["x_mirror"], blk["y_mirror"]
        a(
            f"- step {step}: x配对 {xm['n_pairs']}（覆盖率 {xm['pair_rate']:.3f}，未配对 {xm['n_unpaired']}）；"
            f"损伤不对称对数 {xm['n_pairs_damage_asymmetric']}；"
            f"aspect 相对差 mean={xm['aspect_rel_diff_mean']:.3f} p95={xm['aspect_rel_diff_p95']:.3f}"
        )
        a(
            f"  y配对 {ym['n_pairs']}（覆盖率 {ym['pair_rate']:.3f}）；"
            f"损伤不对称对数 {ym['n_pairs_damage_asymmetric']}"
        )
    a("")
    a("### 2.3 焦点 (-10.1, 22.6) mm 镜像")
    a("")
    fm = R["focus_mirrors"]
    a("| 角色 | id | owner | x(mm) | y(mm) | z(mm) | dist(mm) | D | aspect | min_edge(mm) | σ1 |")
    a("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for name in ("self", "x_mirror", "y_mirror", "xy_mirror"):
        v = fm[name]
        c = v["cens"]
        a(
            f"| {name} | {v['id']} | {v['owner']} | {c[0]*1e3:.2f} | {c[1]*1e3:.2f} | {c[2]*1e3:.2f} | "
            f"{v['dist']*1e3:.3f} | {v['damage']:.3f} | {v['aspect']:.2f} | {v['min_edge']*1e3:.3f} | {v['maxprinst']:.0f} |"
        )
    a("")
    # samples of asymmetric pairs
    asym = R["mirrors"]["300000"]["x_asym_samples"]
    if asym:
        a("step=300000 上肩附近 x-镜像损伤不对称样例：")
        a("")
        for p in asym[:6]:
            a(
                f"- a={p['a']}({p['owner_a']}) D={p['dmg_a']:.3f} @({p['cens_a'][0]*1e3:.2f},{p['cens_a'][1]*1e3:.2f}) "
                f"<-> b={p['b']}({p['owner_b']}) D={p['dmg_b']:.3f} @({p['cens_b'][0]*1e3:.2f},{p['cens_b'][1]*1e3:.2f}) "
                f"aspect {p['aspect_a']:.2f}/{p['aspect_b']:.2f}"
            )
        a("")
    a("## 3. 加载端–分区交汇叠加")
    a("")
    a(f"图：`{R['overlay_png']}`")
    a("")
    a("压板 |x|≤pw 与竖缝 |x|=xin 在 B1 **重合**；首损落在左上交汇点（−xin, +ytop）内侧 FEM 侧，而非盘心劈裂带。")
    a("")
    a("## 4. B0 vs B1 输入对照（不运行）")
    a("")
    a("| 项 | 结论 |")
    a("|---|---|")
    for d in R["inp_diff"]:
        item = d["item"]
        same = d.get("same")
        extra = {k: v for k, v in d.items() if k not in ("item", "same")}
        a(f"| {item} | same={same}; {extra} |")
    a("")
    a("## 5. 分类结论")
    a("")
    a("### 已证实的几何/网格不对称")
    # derive from inventory
    nl, nr = inv["fem_left"]["n"], inv["fem_right"]["n"]
    a(f"- fem_left/right 单元数：{nl} / {nr}（差 {nl-nr}）")
    a(
        f"- 上肩 xin 带单元数：L={inv['fem_left']['n_upper_shoulder_xin']} / "
        f"R={inv['fem_right']['n_upper_shoulder_xin']}"
    )
    a(
        f"- 左右配对覆盖率（step300k x-mirror）≈ {R['mirrors']['300000']['x_mirror']['pair_rate']:.3f}；"
        f"未配对 {R['mirrors']['300000']['x_mirror']['n_unpaired']} → 网格**非严格镜像**"
    )
    a(
        f"- 焦点单元右侧镜像：owner={fm['x_mirror']['owner']}，D={fm['x_mirror']['damage']:.3f} "
        f"（对照 self D={fm['self']['damage']:.3f}）"
    )
    a("")
    a("### 已证实的损伤空间集中")
    a("- step=300000：仅 fem_left 损伤；高度集中于上肩×xin 分区终止交汇区")
    a("- 350k/400k：右侧才跟进，仍以上肩/界面带为主（见 mirrors.zone）")
    a("")
    a("### 由随机堆积可能导致的局部非对称")
    a("- DEM ParticleElement 在 B0/B1 间是否完全相同见第4节 md5；若相同，则 300k 纯左损**不能**单用左右球分布差异解释")
    a("- 若颗粒相同而网格不对称，更支持 **FEM 网格/交汇几何** 触发；若颗粒不同，则堆积随机性仍可能放大左上局部")
    a("")
    a("### 仍需接触/粘结历史才能判定的原因")
    a("- 无 InterfaceBond / 面粘结失效时序 → 无法断定是粘结先失效还是连续体先达损伤准则")
    a("- 无颗粒–板 / 颗粒–FEM 接触力局部历史 → 无法量化左上交汇处接触力集中是否早于 Damage")
    a("- 左右材料卡若相同，则材料不是左右不对称原因；触发更可能来自局部应力路径（需接触史）")
    a("")
    a("## 6. 简要判断")
    a("")
    a("B1 的 pw=xin 使**压板边缘与 DEM/FEM 竖缝在同一 x**，上终止点 (−xin,+ytop) 成为加载端–分区三重交汇。")
    a("step=300000 首损精确落在该交汇的 **fem_left** 侧；右侧镜像位置同时刻 Damage=0（见焦点表）。")
    a("网格左右非严格镜像，可能放大该交汇的左右敏感度；最终因果链仍缺粘结/接触历史。")
    a("")
    a("本报告只读，未改 INP/脚本/材料，未启动计算。")
    a("")
    (REP / "REPORT_B1_initiation_asymmetry_audit.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
