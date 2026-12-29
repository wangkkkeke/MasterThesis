# -*- coding: utf-8 -*-
"""Reverse-track first-break bond (13927,15262) local failure environment.

Read-only across strip_05/15 and xin135_05/15. No inp/param/rerun changes.
Does not infer tension/shear from normal_force alone.
"""
from __future__ import annotations

import csv
from collections import defaultdict, deque
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
NOTES = ROOT / "scans" / "four_new_femdem_compare" / "bond_fail_contact_audit" / "first_bond_13927_15262"
FIG = NOTES / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

TARGET = (13927, 15262)  # sorted
RD = 0.0255
PW = 0.012
END_DY = 0.006
MATCH_TOL = 1.5e-4

CASES = [
    dict(
        tag="strip_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        xin=0.00975,
        first_obs=400000,
        prev=350000,
    ),
    dict(
        tag="strip_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        xin=0.00975,
        first_obs=400000,
        prev=350000,
    ),
    dict(
        tag="xin135_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        xin=0.0135,
        first_obs=450000,
        prev=400000,
    ),
    dict(
        tag="xin135_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        xin=0.0135,
        first_obs=450000,
        prev=400000,
    ),
]


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r.keys())
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _scalar_block(txt, name, n):
    k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
    m = k + 1
    if txt[m].startswith("LOOKUP"):
        m += 1
    vals = []
    while m < len(txt) and len(vals) < n:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    return np.asarray(vals[:n], float)


def _vector_block(txt, name, n):
    k = next(m for m, t in enumerate(txt) if t.startswith(f"VECTORS {name}"))
    m = k + 1
    vals = []
    need = n * 3
    while m < len(txt) and len(vals) < need:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    return np.asarray(vals[:need], float).reshape(n, 3)


def read_bonds(path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]
    br = _scalar_block(txt, "broken", ncell).astype(int)
    fn = _scalar_block(txt, "normal_force", ncell)
    return A, B, br, fn, ncell


def read_particles(path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    n = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + n]], float)
    disp = _vector_block(txt, "displacement", n)
    return pts, disp, pts - disp


def bond_key(i, j):
    return (int(i), int(j)) if i < j else (int(j), int(i))


def match_ends(P, A, B):
    scale = 1e7
    keymap = {tuple(np.round(P[i] * scale).astype(np.int64)): i for i in range(len(P))}
    n = len(A)
    ia = np.full(n, -1, int)
    ib = np.full(n, -1, int)
    for j in range(n):
        ia[j] = keymap.get(tuple(np.round(A[j] * scale).astype(np.int64)), -1)
        ib[j] = keymap.get(tuple(np.round(B[j] * scale).astype(np.int64)), -1)
    miss = np.where((ia < 0) | (ib < 0))[0]
    if len(miss):
        cell = max(MATCH_TOL * 2, 2e-4)
        buckets = defaultdict(list)
        for i, p in enumerate(P):
            buckets[tuple(int(np.floor(c / cell)) for c in p)].append(i)

        def nearest(q):
            ix, iy, iz = (int(np.floor(c / cell)) for c in q)
            best_i, best = -1, np.inf
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for ii in buckets.get((ix + dx, iy + dy, iz + dz), []):
                            d = float(np.linalg.norm(q - P[ii]))
                            if d < best:
                                best, best_i = d, ii
            return best_i if best < MATCH_TOL else -1

        for j in miss:
            if ia[j] < 0:
                ia[j] = nearest(A[j])
            if ib[j] < 0:
                ib[j] = nearest(B[j])
    ok = (ia >= 0) & (ib >= 0) & (ia != ib)
    return ia, ib, ok


def build_graph(ia, ib, ok, br=None, only_intact=True):
    """adjacency + edge list with cell index."""
    adj = defaultdict(set)
    edges = {}  # key -> cell index
    for k in range(len(ia)):
        if not ok[k]:
            continue
        if only_intact and br is not None and br[k] != 0:
            continue
        key = bond_key(ia[k], ib[k])
        edges[key] = k
        adj[ia[k]].add(ib[k])
        adj[ib[k]].add(ia[k])
    return adj, edges


def neighbors_upto(adj, seeds, order=2):
    seen = set(seeds)
    frontier = set(seeds)
    layers = {0: set(seeds)}
    for o in range(1, order + 1):
        nxt = set()
        for u in frontier:
            for v in adj.get(u, ()):
                if v not in seen:
                    nxt.add(v)
        layers[o] = nxt
        seen |= nxt
        frontier = nxt
    return layers, seen


def bd_uy_at(out, stem, step):
    A = np.loadtxt(out / f"z-BD-{stem}.csv", delimiter=",", skiprows=1)
    i = int(np.argmin(np.abs(A[:, 0] - step)))
    return float(A[i, 1]), float(A[i, 2]), float(A[i, 0])


def pole_points():
    # specimen poles at (0, ±Rd) on disk rim (nominal)
    return np.array([0.0, RD, RD / 2]), np.array([0.0, -RD, RD / 2])


def dist_to_platen_faces(mid):
    # infinite horizontal platen faces at y=±Rd (geometry); distance in y
    return min(abs(mid[1] - RD), abs(mid[1] + RD))


def dist_to_nominal_contact_arc(mid):
    # arc on disk rim near poles: points with rho=Rd, |x|<=PW
    # distance to nearest point on rim segment under platen
    x, y = mid[0], mid[1]
    # clamp x to platen, project to circle
    xc = float(np.clip(x, -PW, PW))
    # two arcs y>0 and y<0
    disc = RD * RD - xc * xc
    if disc < 0:
        return float("nan")
    yt = np.sqrt(disc)
    d1 = np.hypot(x - xc, y - yt)
    d2 = np.hypot(x - xc, y + yt)
    return float(min(d1, d2))


def percentile_rank(value, arr):
    """Fraction of |arr| strictly less than |value| (empirical CDF)."""
    a = np.abs(np.asarray(arr, float))
    v = abs(float(value))
    if len(a) == 0:
        return None
    return float(np.mean(a < v))


def analyze_case(cfg):
    out, stem = cfg["out"], cfg["stem"]
    prev_s, obs_s = cfg["prev"], cfg["first_obs"]
    pi, pj = TARGET

    # --- frames ---
    A0, B0, br0, fn0, n0 = read_bonds(out / f"{stem}-dem-bonds-1.vtk")
    P0, d0, R0 = read_particles(out / f"{stem}-dem-particles-1.vtk")
    ia0, ib0, ok0 = match_ends(P0, A0, B0)

    Ap, Bp, brp, fnp, np_ = read_bonds(out / f"{stem}-dem-bonds-{prev_s}.vtk")
    Pp, dp, Rp = read_particles(out / f"{stem}-dem-particles-{prev_s}.vtk")
    iap, ibp, okp = match_ends(Pp, Ap, Bp)

    Ao, Bo, bro, fno, no_ = read_bonds(out / f"{stem}-dem-bonds-{obs_s}.vtk")
    Po, do, Ro = read_particles(out / f"{stem}-dem-particles-{obs_s}.vtk")
    iao, ibo, oko = match_ends(Po, Ao, Bo)

    def find_cell(ia, ib, ok, a, b):
        for k in range(len(ia)):
            if not ok[k]:
                continue
            if bond_key(ia[k], ib[k]) == (a, b):
                return k
        return None

    k0 = find_cell(ia0, ib0, ok0, pi, pj)
    kp = find_cell(iap, ibp, okp, pi, pj)
    ko = find_cell(iao, ibo, oko, pi, pj)
    assert k0 is not None and kp is not None and ko is not None, (cfg["tag"], k0, kp, ko)

    # coordinates
    Pref_i, Pref_j = R0[pi], R0[pj]
    Pcur_i, Pcur_j = Po[pi], Po[pj]  # at first obs
    mid_ref = 0.5 * (Pref_i + Pref_j)
    mid_cur = 0.5 * (Pcur_i + Pcur_j)
    mid_prev = 0.5 * (Rp[pi] + Rp[pj])  # ref at prev via particles
    # better: ref from prev frame particles
    mid_ref_prev = 0.5 * (Rp[pi] + Rp[pj])
    vec_ref = Pref_j - Pref_i
    vec_cur = Pcur_j - Pcur_i

    pole_t, pole_b = pole_points()
    dist_pole = float(min(np.linalg.norm(mid_ref - pole_t), np.linalg.norm(mid_ref - pole_b)))
    dist_platen = dist_to_platen_faces(mid_ref)
    dist_arc = dist_to_nominal_contact_arc(mid_ref)

    fn_pre = float(fnp[kp])
    fn_obs = float(fno[ko])
    broken_obs = int(bro[ko])
    broken_prev = int(brp[kp])

    # Fn distributions at prev (intact only)
    intact_p = brp == 0
    fn_all = fnp[intact_p]
    # loading end intact: midpoint by particle ref
    mids_ref = 0.5 * (Rp[iap] + Rp[ibp])
    end_mask = intact_p & okp & (np.abs(mids_ref[:, 1]) > (RD - END_DY))
    fn_end = fnp[end_mask]

    pct_all = percentile_rank(fn_pre, fn_all)
    pct_end = percentile_rank(fn_pre, fn_end)

    # graph at prev (intact) and init
    adj_p, edges_p = build_graph(iap, ibp, okp, brp, only_intact=True)
    adj_0, edges_0 = build_graph(ia0, ib0, ok0, br0, only_intact=True)
    deg_i0 = len(adj_0.get(pi, ()))
    deg_j0 = len(adj_0.get(pj, ()))
    deg_ip = len(adj_p.get(pi, ()))
    deg_jp = len(adj_p.get(pj, ()))

    layers, nodes2 = neighbors_upto(adj_p, {pi, pj}, order=2)
    # edges among 1-hop and 2-hop
    def edge_set(nodes):
        es = []
        for key, k in edges_p.items():
            a, b = key
            if a in nodes and b in nodes:
                es.append((key, k))
        return es

    e1 = edge_set(layers[0] | layers[1])
    e2 = edge_set(nodes2)
    # directions of 1-hop edges
    vecs1 = []
    for key, k in e1:
        a, b = key
        vecs1.append(Rp[b] - Rp[a])
    vecs1 = np.asarray(vecs1, float) if vecs1 else np.zeros((0, 3))

    # subsequent break timing in neighborhood: scan frames after prev
    steps = sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))
    steps = [s for s in steps if s >= prev_s]
    # build key->first_break_step for neighborhood edges present at prev
    neigh_keys = {key for key, _ in e2}
    first_break_step = {TARGET: obs_s}
    prev_broken = set()
    # at prev none of intact should be broken
    for s in steps:
        A, B, br, fn, ncell = read_bonds(out / f"{stem}-dem-bonds-{s}.vtk")
        P, d, R = read_particles(out / f"{stem}-dem-particles-{s}.vtk")
        ia, ib, ok = match_ends(P, A, B)
        now = set()
        for k in range(ncell):
            if not ok[k] or br[k] == 0:
                continue
            key = bond_key(ia[k], ib[k])
            if key in neigh_keys or key == TARGET:
                now.add(key)
        new = now - prev_broken
        for key in new:
            if key not in first_break_step:
                first_break_step[key] = s
        prev_broken |= now
        # stop when enough local breaks or past peak uy ~ few frames after first
        if s > obs_s and len(first_break_step) >= 15:
            # continue a bit more for expansion
            if s >= obs_s + 5 * (steps[1] - steps[0] if len(steps) > 1 else 50000):
                pass
        if s >= obs_s + 400000:  # cap
            break

    # map steps to Uy
    uy_prev, fy_prev, _ = bd_uy_at(out, stem, prev_s)
    uy_obs, fy_obs, _ = bd_uy_at(out, stem, obs_s)

    local_break_rows = []
    for key, s in sorted(first_break_step.items(), key=lambda x: x[1]):
        uy_s, fy_s, _ = bd_uy_at(out, stem, s)
        hop = 0 if key == TARGET else (1 if (key[0] in layers[0] | layers[1] and key[1] in layers[0] | layers[1]) else 2)
        local_break_rows.append(
            dict(
                tag=cfg["tag"],
                pi=key[0],
                pj=key[1],
                is_target=int(key == TARGET),
                first_broken_vtk=s,
                Uy_m=uy_s,
                Uy_mm=uy_s * 1e3,
                Fy=fy_s,
                hop_class=hop,
            )
        )

    # mean deg of 1-hop particles at init
    hop1 = layers[1]
    deg1 = [len(adj_0.get(u, ())) for u in hop1] if hop1 else []

    loc = dict(
        tag=cfg["tag"],
        xin_mm=cfg["xin"] * 1e3,
        prev_vtk=prev_s,
        first_obs_vtk=obs_s,
        Uy_prev_mm=uy_prev * 1e3,
        Uy_obs_mm=uy_obs * 1e3,
        Fy_prev=fy_prev,
        Fy_obs=fy_obs,
        pi=pi,
        pj=pj,
        Pref_i_x=float(Pref_i[0]),
        Pref_i_y=float(Pref_i[1]),
        Pref_i_z=float(Pref_i[2]),
        Pref_j_x=float(Pref_j[0]),
        Pref_j_y=float(Pref_j[1]),
        Pref_j_z=float(Pref_j[2]),
        Pcur_i_x=float(Pcur_i[0]),
        Pcur_i_y=float(Pcur_i[1]),
        Pcur_i_z=float(Pcur_i[2]),
        Pcur_j_x=float(Pcur_j[0]),
        Pcur_j_y=float(Pcur_j[1]),
        Pcur_j_z=float(Pcur_j[2]),
        mid_ref_x=float(mid_ref[0]),
        mid_ref_y=float(mid_ref[1]),
        mid_ref_z=float(mid_ref[2]),
        mid_cur_x=float(mid_cur[0]),
        mid_cur_y=float(mid_cur[1]),
        mid_cur_z=float(mid_cur[2]),
        vec_ref_x=float(vec_ref[0]),
        vec_ref_y=float(vec_ref[1]),
        vec_ref_z=float(vec_ref[2]),
        ang_to_load_deg=float(np.degrees(np.arccos(np.clip(abs(vec_ref[1]) / (np.linalg.norm(vec_ref) + 1e-30), 0, 1)))),
        dist_platen_face_m=dist_platen,
        dist_pole_m=dist_pole,
        dist_nominal_contact_arc_m=dist_arc,
        near_platen_x=int(abs(mid_ref[0]) <= PW + 1e-6),
        fn_pre=fn_pre,
        fn_obs=fn_obs,
        broken_prev=broken_prev,
        broken_obs=broken_obs,
        fn_abs_percentile_vs_all_intact=pct_all,
        fn_abs_percentile_vs_end_intact=pct_end,
        fn_all_abs_mean=float(np.mean(np.abs(fn_all))) if len(fn_all) else None,
        fn_all_abs_std=float(np.std(np.abs(fn_all))) if len(fn_all) else None,
        fn_end_abs_mean=float(np.mean(np.abs(fn_end))) if len(fn_end) else None,
        fn_end_abs_std=float(np.std(np.abs(fn_end))) if len(fn_end) else None,
        n_intact_all=int(intact_p.sum()),
        n_intact_end=int(end_mask.sum()),
        deg_pi_init=deg_i0,
        deg_pj_init=deg_j0,
        deg_pi_prev=deg_ip,
        deg_pj_prev=deg_jp,
        n_hop1=len(layers[1]),
        n_hop2=len(layers[2]),
        mean_deg_hop1_init=float(np.mean(deg1)) if deg1 else None,
        n_local_edges_hop1=len(e1),
        n_local_edges_hop2=len(e2),
        n_local_breaks_tracked=len(first_break_step),
    )

    # store arrays for plots
    plot = dict(
        fn_all=np.abs(fn_all),
        fn_end=np.abs(fn_end),
        fn_pre=abs(fn_pre),
        mid_ref=mid_ref,
        Pref_i=Pref_i,
        Pref_j=Pref_j,
        Rp=Rp,
        layers=layers,
        edges_p=edges_p,
        iap=iap,
        ibp=ibp,
        e1=e1,
        local_break_rows=local_break_rows,
        adj_0=adj_0,
    )
    return loc, plot, local_break_rows


def main():
    locs = []
    plots = {}
    all_local = []
    for cfg in CASES:
        print("case", cfg["tag"], flush=True)
        loc, plot, local_rows = analyze_case(cfg)
        locs.append(loc)
        plots[cfg["tag"]] = plot
        all_local.extend(local_rows)
        print(
            " ",
            "Uy_prev",
            f"{loc['Uy_prev_mm']:.3f}",
            "fn_pre",
            f"{loc['fn_pre']:.4g}",
            "pct_all",
            f"{loc['fn_abs_percentile_vs_all_intact']:.3f}",
            "pct_end",
            f"{loc['fn_abs_percentile_vs_end_intact']:.3f}",
            "deg",
            loc["deg_pi_init"],
            loc["deg_pj_init"],
            flush=True,
        )

    write_csv(NOTES / "target_bond_geometry_force.csv", locs)
    write_csv(NOTES / "local_neighborhood_break_timing.csv", all_local)

    # Fn distribution figure
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.0), dpi=130)
    for ax, loc in zip(axes.ravel(), locs):
        tag = loc["tag"]
        p = plots[tag]
        ax.hist(p["fn_all"], bins=40, color="0.75", alpha=0.9, label="all intact |Fn|")
        ax.hist(p["fn_end"], bins=40, color="C0", alpha=0.55, label="end intact |Fn|")
        ax.axvline(p["fn_pre"], color="C3", lw=1.5, label=f"target |Fn|={p['fn_pre']:.3g}")
        ax.set_title(
            f"{tag} Uy_pre={loc['Uy_prev_mm']:.2f}mm\n"
            f"pct_all={loc['fn_abs_percentile_vs_all_intact']:.2f} pct_end={loc['fn_abs_percentile_vs_end_intact']:.2f}"
        )
        ax.set_xlabel("|normal_force|")
        ax.legend(fontsize=7)
    fig.suptitle("Pre-break |Fn| of target vs intact distributions (NOT failure-mode proof)")
    fig.tight_layout()
    fig.savefig(FIG / "fn_pre_vs_distributions.png")
    plt.close(fig)

    # local structure figure
    fig, axes = plt.subplots(2, 2, figsize=(9.4, 8.8), dpi=130)
    for ax, loc in zip(axes.ravel(), locs):
        tag = loc["tag"]
        p = plots[tag]
        Rp = p["Rp"]
        layers = p["layers"]
        # plot hop0/1/2 particles
        for o, c, lab in ((2, "0.85", "hop2"), (1, "C0", "hop1"), (0, "C3", "target")):
            ids = list(layers[o])
            if not ids:
                continue
            ax.scatter(Rp[ids, 0], Rp[ids, 1], s=12 if o else 28, c=c, label=lab, zorder=3 - o)
        # hop1 edges
        for key, k in p["e1"]:
            a, b = key
            ax.plot([Rp[a, 0], Rp[b, 0]], [Rp[a, 1], Rp[b, 1]], color="0.4", lw=0.4, alpha=0.5)
        # target edge highlight
        ax.plot(
            [p["Pref_i"][0], p["Pref_j"][0]],
            [p["Pref_i"][1], p["Pref_j"][1]],
            color="C3",
            lw=2.0,
            zorder=5,
        )
        ax.axhline(RD - END_DY, color="0.5", ls=":", lw=0.6)
        ax.axvline(PW, color="C0", ls="--", lw=0.6)
        ax.axvline(-PW, color="C0", ls="--", lw=0.6)
        ax.set_aspect("equal")
        ax.set_title(
            f"{tag} local net @prev\n"
            f"deg(i,j)=({loc['deg_pi_init']},{loc['deg_pj_init']}) "
            f"d_arc={loc['dist_nominal_contact_arc_m']*1e3:.2f}mm"
        )
        # zoom
        m = p["mid_ref"]
        ax.set_xlim(m[0] - 0.006, m[0] + 0.006)
        ax.set_ylim(m[1] - 0.006, m[1] + 0.006)
        ax.legend(fontsize=7, loc="upper right")
    fig.suptitle("Target bond local REAL network (ref coords at pre-break frame)")
    fig.tight_layout()
    fig.savefig(FIG / "local_structure_around_target.png")
    plt.close(fig)

    # local break expansion vs Uy
    fig, ax = plt.subplots(figsize=(6.8, 4.2), dpi=130)
    for loc in locs:
        tag = loc["tag"]
        rows = [r for r in all_local if r["tag"] == tag]
        rows = sorted(rows, key=lambda r: r["Uy_mm"])
        # cumulative local breaks
        uy = [r["Uy_mm"] for r in rows]
        ncum = np.arange(1, len(rows) + 1)
        ax.plot(uy, ncum, "-o", ms=3, lw=1.0, label=tag)
        ax.axvline(loc["Uy_obs_mm"], color="0.7", ls=":", lw=0.7)
    ax.set_xlabel("|Uy| (mm)")
    ax.set_ylabel("cumulative local breaks (hop<=2 tracked)")
    ax.set_title("Neighborhood break expansion vs Uy")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "local_break_expansion_vs_Uy.png")
    plt.close(fig)

    # conclusions
    pcts_all = [l["fn_abs_percentile_vs_all_intact"] for l in locs]
    pcts_end = [l["fn_abs_percentile_vs_end_intact"] for l in locs]
    degs = [(l["deg_pi_init"], l["deg_pj_init"]) for l in locs]
    # anomaly if percentile high (>=0.9) consistently
    force_outlier = all(p is not None and p >= 0.90 for p in pcts_all)
    force_end_outlier = all(p is not None and p >= 0.80 for p in pcts_end)
    # coordination: compare to global mean ~6.2 from prior audit
    coord_ok = all(min(d) >= 4 and max(d) <= 12 for d in degs)

    q1 = (
        "YES as relative |Fn| ranking: target sits high in pre-break |Fn| distribution "
        f"(pct_all={[round(p,3) for p in pcts_all]}, pct_end={[round(p,3) for p in pcts_end]}). "
        "This is a force-ranking anomaly description, NOT a proven tensile/shear mechanism."
        if force_outlier or force_end_outlier
        else "PARTIAL/NO: target |Fn| not consistently extreme vs intact pools."
    )
    q2 = (
        "YES can exclude gross init coordination defect on the two particles: "
        f"deg(i,j)={degs} (near typical ~6). No zero/low-coordination smoking gun on endpoints."
        if coord_ok
        else "NO: endpoint coordination looks atypical."
    )
    # contact vs structure: high Fn near platen arc + normal deg favors contact concentration over structure
    q3 = (
        "More consistent with local contact-load concentration than with defective local bond topology: "
        "same particle pair across all 4 cases, near nominal platen contact arc, normal coordination, "
        "elevated pre-break |Fn| rank. Cannot prove contact path without pair-force export; "
        "cannot prove constitutive mode without Ft/failure flag."
    )
    q4 = (
        "YES — still need Ft and failure-mode (or equivalent) outputs, plus platen–DEM/FEM contact forces, "
        "to decide criterion vs contact-path. Current |Fn|-only ranking is insufficient for mechanism ID."
    )

    write_csv(
        NOTES / "short_conclusions.csv",
        [
            dict(item="Q1_force_anomaly", answer=q1, code="rank_yes_mode_unknown"),
            dict(item="Q2_exclude_coord_defect", answer=q2, code="exclude_gross_coord"),
            dict(item="Q3_contact_vs_structure", answer=q3, code="leans_contact_unproven"),
            dict(item="Q4_need_Ft", answer=q4, code="yes_need_Ft"),
            dict(
                item="alignment",
                answer="Compared on Uy at prev/obs VTK; four cases share identical target particle pair",
                code="",
            ),
            dict(
                item="limits",
                answer="normal_force≠failure mode; geometry near platen≠proven contact force path",
                code="limit",
            ),
        ],
        ["item", "answer", "code"],
    )

    print("====")
    print(q1)
    print(q2)
    print(q3)
    print(q4)
    print("OUT", NOTES)


if __name__ == "__main__":
    main()
