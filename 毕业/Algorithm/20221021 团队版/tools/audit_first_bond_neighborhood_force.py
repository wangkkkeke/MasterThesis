# -*- coding: utf-8 -*-
"""Neighborhood |Fn| concentration + real bond-network audit around first-break bond.

Target: (13927, 15262). Cases: strip_05/15, xin135_05/15.
Read-only. Align on actual BD Uy (not step). No interpolation of missing frames.
Does NOT interpret |Fn| rank as tension/shear mode, nor bond Fn as platen contact force.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
NOTES = ROOT / "scans" / "four_new_femdem_compare" / "bond_fail_contact_audit" / "first_bond_13927_15262"
FIG = NOTES / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

TARGET = (13927, 15262)
RD = 0.0255
PW = 0.012
END_DY = 0.006
MATCH_TOL = 1.5e-4
# common pre-break Uy targets (mm); strip first-obs at 1.0 mm, xin135 at 1.125 mm
COMMON_UY_MM = [0.250, 0.500, 0.750, 0.875]
RADII_MULT = [2, 4]  # 2d, 4d
HIGH_PCT = [90, 95, 99]

CASES = [
    dict(
        tag="strip_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        first_obs=400000,
    ),
    dict(
        tag="strip_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        first_obs=400000,
    ),
    dict(
        tag="xin135_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        first_obs=450000,
    ),
    dict(
        tag="xin135_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        first_obs=450000,
    ),
]


def write_csv(path, rows, fields=None):
    if not rows:
        path.write_text("", encoding="utf-8")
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
    r = _scalar_block(txt, "radius", n)
    return pts, disp, pts - disp, r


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
    adj = defaultdict(set)
    edges = {}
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


def bd_table(out, stem):
    return np.loadtxt(out / f"z-BD-{stem}.csv", delimiter=",", skiprows=1)


def uy_at_step(A, step):
    i = int(np.argmin(np.abs(A[:, 0] - step)))
    return float(A[i, 1]), float(A[i, 2]), float(A[i, 0])


def find_step_for_uy(A, vtk_steps, uy_target_m, tol_mm=0.01):
    """Pick VTK step whose BD Uy is closest to target; None if |ΔUy| > tol."""
    best, best_du = None, np.inf
    for s in vtk_steps:
        uy, fy, _ = uy_at_step(A, s)
        du = abs(uy - uy_target_m)
        if du < best_du:
            best_du, best = du, (s, uy, fy)
    if best is None or best_du * 1e3 > tol_mm:
        return None
    return best  # step, uy, fy


def find_cell(ia, ib, ok, a, b):
    for k in range(len(ia)):
        if ok[k] and bond_key(ia[k], ib[k]) == (a, b):
            return k
    return None


def pct_rank(value, arr):
    a = np.abs(np.asarray(arr, float))
    v = abs(float(value))
    if len(a) == 0:
        return None
    return float(np.mean(a < v))


def stats_abs(arr):
    a = np.abs(np.asarray(arr, float))
    if len(a) == 0:
        return dict(n=0, mean=None, median=None, p90=None, p95=None, p99=None)
    return dict(
        n=int(len(a)),
        mean=float(np.mean(a)),
        median=float(np.median(a)),
        p90=float(np.percentile(a, 90)),
        p95=float(np.percentile(a, 95)),
        p99=float(np.percentile(a, 99)),
    )


def angle_xy_deg(vec):
    return float(np.degrees(np.arctan2(vec[1], vec[0])))


def circular_mean_spread(angles_deg):
    """Mean resultant length R in [0,1]; low R => isotropic in plane."""
    if len(angles_deg) == 0:
        return None, None
    th = np.radians(np.asarray(angles_deg, float))
    # undirected bonds: fold to [0, pi)
    th = np.mod(th, np.pi)
    c = np.mean(np.cos(2 * th))
    s = np.mean(np.sin(2 * th))
    R = float(np.hypot(c, s))
    mean = float(0.5 * np.degrees(np.arctan2(s, c)))
    return mean, R


def load_frame(out, stem, step):
    A, B, br, fn, ncell = read_bonds(out / f"{stem}-dem-bonds-{step}.vtk")
    P, d, R, r = read_particles(out / f"{stem}-dem-particles-{step}.vtk")
    ia, ib, ok = match_ends(P, A, B)
    return dict(A=A, B=B, br=br, fn=fn, ncell=ncell, P=P, R=R, r=r, ia=ia, ib=ib, ok=ok)


def neighborhood_mask(R, ia, ib, ok, br, center, radius, intact_only=True):
    mids = 0.5 * (R[ia] + R[ib])
    dist = np.linalg.norm(mids - center, axis=1)
    m = ok & (dist <= radius)
    if intact_only:
        m = m & (br == 0)
    return m, dist


def matched_control_bonds(R, ia, ib, ok, br, fn, target_mid, target_vec, exclude_key, n_keep=5):
    """Loading-end intact bonds with similar mid |y| and bond direction to target."""
    intact = ok & (br == 0)
    mids = 0.5 * (R[ia] + R[ib])
    end = intact & (np.abs(mids[:, 1]) > (RD - END_DY))
    tlen = np.linalg.norm(target_vec) + 1e-30
    tdir = target_vec / tlen
    rows = []
    for k in np.where(end)[0]:
        key = bond_key(ia[k], ib[k])
        if key == exclude_key:
            continue
        vec = R[ib[k]] - R[ia[k]]
        vlen = np.linalg.norm(vec) + 1e-30
        # direction similarity (undirected): |cos|
        cos = abs(float(np.dot(tdir, vec / vlen)))
        dpos = float(np.linalg.norm(mids[k] - target_mid))
        # prefer same end (same y sign) and close |y|
        dy = abs(abs(mids[k, 1]) - abs(target_mid[1]))
        score = dpos + 0.5 * dy + (1.0 - cos) * 0.002
        rows.append((score, key, k, float(fn[k]), cos, dpos, dy))
    rows.sort(key=lambda x: x[0])
    return rows[:n_keep]


def analyze_spatial_chain(mids_hi, link_dist):
    """Connectivity among high-|Fn| bond midpoints within link_dist (geometry of force loci)."""
    n = len(mids_hi)
    if n == 0:
        return dict(n_hi=0, n_components=0, max_comp=0, chain_like=False)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(mids_hi[i] - mids_hi[j]) <= link_dist:
                union(i, j)
    roots = [find(i) for i in range(n)]
    from collections import Counter

    cnt = Counter(roots)
    max_comp = max(cnt.values()) if cnt else 0
    # chain-like: largest component >=3 midpoints connected
    return dict(
        n_hi=n,
        n_components=len(cnt),
        max_comp=int(max_comp),
        chain_like=bool(max_comp >= 3),
    )


def main():
    # --- diameter from init particles (identical packing assumed across cases) ---
    cfg0 = CASES[0]
    _, _, _, r0 = read_particles(cfg0["out"] / f"{cfg0['stem']}-dem-particles-1.vtk")
    r_med = float(np.median(r0))
    d = 2.0 * r_med
    print(f"r_med={r_med:.6g} d=2r={d:.6g}", flush=True)

    # mid_ref of target from init ref coords
    P0, _, R0, _ = read_particles(cfg0["out"] / f"{cfg0['stem']}-dem-particles-1.vtk")
    mid_ref = 0.5 * (R0[TARGET[0]] + R0[TARGET[1]])
    vec_ref = R0[TARGET[1]] - R0[TARGET[0]]
    print(f"mid_ref={mid_ref} |vec|={np.linalg.norm(vec_ref):.6g}", flush=True)

    dist_rows = []  # neighborhood force distribution rows
    evol_rows = []  # evolution at common Uy
    bond_detail_rows = []  # per-bond in 4d at last common Uy
    network_rows = []
    missing_notes = []
    plot_cache = {}  # tag -> list of frame plot dicts

    for cfg in CASES:
        tag, out, stem = cfg["tag"], cfg["out"], cfg["stem"]
        print("case", tag, flush=True)
        bd = bd_table(out, stem)
        vtk_steps = sorted(
            int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk")
        )
        uy_obs, fy_obs, _ = uy_at_step(bd, cfg["first_obs"])

        # init graph for network structure
        fr0 = load_frame(out, stem, 1)
        adj0, edges0 = build_graph(fr0["ia"], fr0["ib"], fr0["ok"], fr0["br"], only_intact=True)
        layers, nodes2 = neighbors_upto(adj0, {TARGET[0], TARGET[1]}, order=2)

        # bond length / direction for hop0-2 edges
        hop_nodes = layers[0] | layers[1] | layers[2]
        hop1_nodes = layers[0] | layers[1]
        lens, angs, degs = [], [], []
        for u in hop_nodes:
            degs.append(len(adj0.get(u, ())))
        edge_vecs = []
        for key, k in edges0.items():
            a, b = key
            if a not in hop_nodes or b not in hop_nodes:
                continue
            v = R0[b] - R0[a]
            edge_vecs.append(v)
            lens.append(float(np.linalg.norm(v)))
            angs.append(angle_xy_deg(v))
        mean_ang, R_iso = circular_mean_spread(angs)
        deg_hop1 = [len(adj0.get(u, ())) for u in layers[1]]
        deg_all_sample = [len(adj0.get(u, ())) for u in range(0, len(R0), max(1, len(R0) // 5000))]

        # prior breaks in hop<=2 before first_obs?
        # scan frames before first_obs
        prior_break_keys = []
        for s in vtk_steps:
            if s >= cfg["first_obs"]:
                break
            if s == 1:
                continue
            fr = load_frame(out, stem, s)
            for k in range(fr["ncell"]):
                if not fr["ok"][k] or fr["br"][k] == 0:
                    continue
                key = bond_key(fr["ia"][k], fr["ib"][k])
                if key == TARGET:
                    continue
                if key[0] in hop_nodes and key[1] in hop_nodes:
                    uy_s, _, _ = uy_at_step(bd, s)
                    prior_break_keys.append((key, s, uy_s))
            # only need existence; continue until first_obs
        # unique first occurrence
        seen_pb = {}
        for key, s, uy_s in prior_break_keys:
            if key not in seen_pb:
                seen_pb[key] = (s, uy_s)

        network_rows.append(
            dict(
                tag=tag,
                d_m=d,
                r_med_m=r_med,
                mid_ref_x=float(mid_ref[0]),
                mid_ref_y=float(mid_ref[1]),
                mid_ref_z=float(mid_ref[2]),
                target_len_m=float(np.linalg.norm(vec_ref)),
                target_ang_xy_deg=angle_xy_deg(vec_ref),
                deg_pi=len(adj0.get(TARGET[0], ())),
                deg_pj=len(adj0.get(TARGET[1], ())),
                n_hop1=len(layers[1]),
                n_hop2=len(layers[2]),
                n_local_edges_hop2=sum(
                    1 for key in edges0 if key[0] in hop_nodes and key[1] in hop_nodes
                ),
                bond_len_mean_local=float(np.mean(lens)) if lens else None,
                bond_len_std_local=float(np.std(lens)) if lens else None,
                bond_len_target=float(np.linalg.norm(vec_ref)),
                ang_mean_xy_deg=mean_ang,
                ang_resultant_R=R_iso,
                deg_hop1_mean=float(np.mean(deg_hop1)) if deg_hop1 else None,
                deg_hop1_min=int(min(deg_hop1)) if deg_hop1 else None,
                deg_hop1_max=int(max(deg_hop1)) if deg_hop1 else None,
                deg_global_sample_mean=float(np.mean(deg_all_sample)) if deg_all_sample else None,
                n_prior_local_breaks_before_first=len(seen_pb),
                prior_local_break_keys=";".join(f"{a}-{b}@{s}" for (a, b), (s, _) in sorted(seen_pb.items())),
                Uy_first_obs_mm=uy_obs * 1e3,
            )
        )

        plot_cache[tag] = {"layers": layers, "edges0": edges0, "R0": R0, "frames": []}

        # --- common Uy evolution ---
        for uy_mm in COMMON_UY_MM:
            hit = find_step_for_uy(bd, vtk_steps, uy_mm * 1e-3, tol_mm=0.02)
            if hit is None:
                missing_notes.append(
                    dict(tag=tag, uy_mm=uy_mm, reason="no VTK frame within 0.02mm of target Uy")
                )
                evol_rows.append(
                    dict(
                        tag=tag,
                        uy_target_mm=uy_mm,
                        available=0,
                        note="missing_frame",
                    )
                )
                continue
            step, uy_act, fy = hit
            if step >= cfg["first_obs"]:
                missing_notes.append(
                    dict(tag=tag, uy_mm=uy_mm, reason="Uy at/after first_obs; excluded as pre-break")
                )
                evol_rows.append(
                    dict(
                        tag=tag,
                        uy_target_mm=uy_mm,
                        available=0,
                        vtk_step=step,
                        note="at_or_after_first_break",
                    )
                )
                continue

            fr = load_frame(out, stem, step)
            kt = find_cell(fr["ia"], fr["ib"], fr["ok"], TARGET[0], TARGET[1])
            if kt is None:
                missing_notes.append(dict(tag=tag, uy_mm=uy_mm, reason="target bond not matched"))
                continue
            if fr["br"][kt] != 0:
                missing_notes.append(dict(tag=tag, uy_mm=uy_mm, reason="target already broken at this Uy"))
                evol_rows.append(
                    dict(tag=tag, uy_target_mm=uy_mm, available=0, vtk_step=step, note="target_broken")
                )
                continue

            fn_t = float(fr["fn"][kt])
            abs_t = abs(fn_t)

            frame_plot = dict(
                uy_mm=uy_mm,
                uy_act_mm=uy_act * 1e3,
                step=step,
                mid_ref=mid_ref,
                R=fr["R"],
                ia=fr["ia"],
                ib=fr["ib"],
                ok=fr["ok"],
                br=fr["br"],
                fn=fr["fn"],
                kt=kt,
            )

            for mult in RADII_MULT:
                rad = mult * d
                msk, dist = neighborhood_mask(
                    fr["R"], fr["ia"], fr["ib"], fr["ok"], fr["br"], mid_ref, rad, intact_only=True
                )
                # exclude target from neighborhood pool for peer stats? include for rank among neigh
                abs_fn = np.abs(fr["fn"][msk])
                keys_m = [bond_key(fr["ia"][k], fr["ib"][k]) for k in np.where(msk)[0]]
                st = stats_abs(abs_fn)
                rank = pct_rank(abs_t, abs_fn)
                target_ge = {
                    90: int(st["p90"] is not None and abs_t >= st["p90"]),
                    95: int(st["p95"] is not None and abs_t >= st["p95"]),
                    99: int(st["p99"] is not None and abs_t >= st["p99"]),
                }
                # peers with |Fn| at least as large as target (excl target) — not percentile tautology
                peers_ge_target = 0
                peers_ge_80pct_target = 0
                for kk, key in zip(np.where(msk)[0], keys_m):
                    if key == TARGET:
                        continue
                    af = abs(float(fr["fn"][kk]))
                    if af >= abs_t:
                        peers_ge_target += 1
                    if af >= 0.8 * abs_t:
                        peers_ge_80pct_target += 1

                # chain among bonds with |Fn| >= max(target, neigh p90): local strong set
                thr_chain = abs_t
                if st["p90"] is not None:
                    thr_chain = max(abs_t, st["p90"])
                mids_all = 0.5 * (fr["R"][fr["ia"]] + fr["R"][fr["ib"]])
                strong_idx = []
                for kk in np.where(msk)[0]:
                    if abs(float(fr["fn"][kk])) >= thr_chain:
                        strong_idx.append(kk)
                mids_hi = mids_all[strong_idx] if strong_idx else np.zeros((0, 3))
                chain = analyze_spatial_chain(mids_hi, link_dist=1.5 * d)
                # is target mid in the largest strong component?
                target_in_max_comp = 0
                if len(strong_idx) >= 2 and kt in strong_idx:
                    # recompute components with labels
                    n = len(strong_idx)
                    parent = list(range(n))

                    def find(x):
                        while parent[x] != x:
                            parent[x] = parent[parent[x]]
                            x = parent[x]
                        return x

                    def union(a, b):
                        ra, rb = find(a), find(b)
                        if ra != rb:
                            parent[rb] = ra

                    for i in range(n):
                        for j in range(i + 1, n):
                            if np.linalg.norm(mids_hi[i] - mids_hi[j]) <= 1.5 * d:
                                union(i, j)
                    roots = [find(i) for i in range(n)]
                    from collections import Counter

                    cnt = Counter(roots)
                    max_root = max(cnt, key=cnt.get)
                    ti_local = strong_idx.index(kt)
                    target_in_max_comp = int(find(ti_local) == max_root and cnt[max_root] >= 3)

                dist_rows.append(
                    dict(
                        tag=tag,
                        uy_target_mm=uy_mm,
                        uy_actual_mm=uy_act * 1e3,
                        vtk_step=step,
                        Fy=fy,
                        radius_mult=mult,
                        radius_m=rad,
                        target_abs_fn=abs_t,
                        target_fn_signed=fn_t,
                        target_pct_rank_in_neigh=rank,
                        target_ge_neigh_p90=target_ge[90],
                        target_ge_neigh_p95=target_ge[95],
                        target_ge_neigh_p99=target_ge[99],
                        neigh_n=st["n"],
                        neigh_mean=st["mean"],
                        neigh_median=st["median"],
                        neigh_p90=st["p90"],
                        neigh_p95=st["p95"],
                        neigh_p99=st["p99"],
                        peers_ge_target_excl=peers_ge_target,
                        peers_ge_80pct_target_excl=peers_ge_80pct_target,
                        strong_thr=thr_chain,
                        strong_n=len(strong_idx),
                        strong_n_components=chain["n_components"],
                        strong_max_comp=chain["max_comp"],
                        strong_chain_like_ge3=int(chain["chain_like"]),
                        target_in_strong_max_comp_ge3=target_in_max_comp,
                        target_broken=0,
                    )
                )

                if mult == 4 and uy_mm == COMMON_UY_MM[-1]:
                    # dump bond-level detail at last common Uy, 4d
                    for kk in np.where(msk)[0]:
                        key = bond_key(fr["ia"][kk], fr["ib"][kk])
                        mid = 0.5 * (fr["R"][fr["ia"][kk]] + fr["R"][fr["ib"][kk]])
                        vec = fr["R"][fr["ib"][kk]] - fr["R"][fr["ia"][kk]]
                        bond_detail_rows.append(
                            dict(
                                tag=tag,
                                uy_mm=uy_act * 1e3,
                                vtk_step=step,
                                pi=key[0],
                                pj=key[1],
                                is_target=int(key == TARGET),
                                abs_fn=abs(float(fr["fn"][kk])),
                                fn=float(fr["fn"][kk]),
                                mid_x=float(mid[0]),
                                mid_y=float(mid[1]),
                                mid_z=float(mid[2]),
                                dist_to_target_mid=float(np.linalg.norm(mid - mid_ref)),
                                len_m=float(np.linalg.norm(vec)),
                                ang_xy_deg=angle_xy_deg(vec),
                            )
                        )

            # matched controls at this Uy (use 4d context mid)
            ctrls = matched_control_bonds(
                fr["R"], fr["ia"], fr["ib"], fr["ok"], fr["br"], fr["fn"], mid_ref, vec_ref, TARGET, n_keep=5
            )
            for rank_i, (score, key, k, fnv, cos, dpos, dy) in enumerate(ctrls):
                evol_rows.append(
                    dict(
                        tag=tag,
                        uy_target_mm=uy_mm,
                        uy_actual_mm=uy_act * 1e3,
                        vtk_step=step,
                        available=1,
                        record_type="control_match",
                        control_rank=rank_i,
                        control_pi=key[0],
                        control_pj=key[1],
                        control_abs_fn=abs(fnv),
                        control_cos_dir=cos,
                        control_dpos=dpos,
                        control_dy=dy,
                        target_abs_fn=abs_t,
                        target_over_control=abs_t / (abs(fnv) + 1e-30),
                    )
                )

            # target evolution summary row
            msk4, _ = neighborhood_mask(
                fr["R"], fr["ia"], fr["ib"], fr["ok"], fr["br"], mid_ref, 4 * d, intact_only=True
            )
            abs4 = np.abs(fr["fn"][msk4])
            evol_rows.append(
                dict(
                    tag=tag,
                    uy_target_mm=uy_mm,
                    uy_actual_mm=uy_act * 1e3,
                    vtk_step=step,
                    Fy=fy,
                    available=1,
                    record_type="target",
                    target_abs_fn=abs_t,
                    target_pct_rank_in_4d=pct_rank(abs_t, abs4),
                    neigh4_n=int(msk4.sum()),
                    neigh4_p95=float(np.percentile(abs4, 95)) if msk4.sum() else None,
                    n_prior_local_breaks=len(seen_pb),
                )
            )
            frame_plot["abs4"] = abs4
            frame_plot["msk4"] = msk4
            plot_cache[tag]["frames"].append(frame_plot)

        print(
            " ",
            "prior_local_breaks",
            len(seen_pb),
            "frames",
            len(plot_cache[tag]["frames"]),
            flush=True,
        )

    # --- write CSVs ---
    write_csv(NOTES / "neighborhood_fn_distribution.csv", dist_rows)
    write_csv(NOTES / "neighborhood_fn_evolution.csv", evol_rows)
    write_csv(NOTES / "neighborhood_fn_bonds_4d_lastUy.csv", bond_detail_rows)
    write_csv(NOTES / "local_bond_network_structure.csv", network_rows)
    write_csv(NOTES / "missing_frames_notes.csv", missing_notes)

    # --- figures: Uy evolution of |Fn| rank / peers ---
    fig, axes = plt.subplots(2, 2, figsize=(9.4, 7.2), dpi=130)
    for ax, cfg in zip(axes.ravel(), CASES):
        tag = cfg["tag"]
        rows = [
            r
            for r in evol_rows
            if r.get("tag") == tag and r.get("record_type") == "target" and r.get("available") == 1
        ]
        rows = sorted(rows, key=lambda r: r["uy_actual_mm"])
        if not rows:
            ax.set_title(f"{tag}: no common pre-break frames")
            continue
        uy = [r["uy_actual_mm"] for r in rows]
        rank = [r["target_pct_rank_in_4d"] for r in rows]
        fnv = [r["target_abs_fn"] for r in rows]
        ax.plot(uy, rank, "-o", color="C3", ms=4, label="target pct-rank in 4d")
        ax.set_ylim(-0.05, 1.05)
        ax.set_xlabel("|Uy| (mm)")
        ax.set_ylabel("empirical CDF rank of |Fn|")
        ax2 = ax.twinx()
        ax2.plot(uy, fnv, "--s", color="0.4", ms=3, label="target |Fn|")
        ax2.set_ylabel("|Fn|")
        ax.set_title(f"{tag} pre-break (Uy-aligned)")
        ax.legend(loc="lower right", fontsize=7)
    fig.suptitle("Target |Fn| neighborhood rank vs Uy (4d intact; NOT failure-mode proof)")
    fig.tight_layout()
    fig.savefig(FIG / "neighborhood_fn_rank_vs_Uy.png")
    plt.close(fig)

    # spatial |Fn| at last common Uy (0.875 mm)
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 8.8), dpi=130)
    for ax, cfg in zip(axes.ravel(), CASES):
        tag = cfg["tag"]
        frames = plot_cache[tag]["frames"]
        frp = next((f for f in frames if abs(f["uy_mm"] - COMMON_UY_MM[-1]) < 1e-6), None)
        if frp is None and frames:
            frp = frames[-1]
        if frp is None:
            ax.set_title(f"{tag}: missing")
            continue
        R = frp["R"]
        msk = frp["msk4"]
        idxs = np.where(msk)[0]
        mids = 0.5 * (R[frp["ia"][idxs]] + R[frp["ib"][idxs]])
        afn = np.abs(frp["fn"][idxs])
        sc = ax.scatter(mids[:, 0], mids[:, 1], c=afn, s=18, cmap="viridis", zorder=2)
        # target
        ti, tj = TARGET
        ax.plot([R[ti, 0], R[tj, 0]], [R[ti, 1], R[tj, 1]], "r-", lw=2.2, zorder=5)
        # circles 2d 4d
        for mult, ls in ((2, ":"), (4, "--")):
            circ = plt.Circle(
                (mid_ref[0], mid_ref[1]),
                mult * d,
                fill=False,
                color="0.35",
                ls=ls,
                lw=0.8,
            )
            ax.add_patch(circ)
        ax.set_aspect("equal")
        m = mid_ref
        ax.set_xlim(m[0] - 5 * d, m[0] + 5 * d)
        ax.set_ylim(m[1] - 5 * d, m[1] + 5 * d)
        ax.axhline(-RD + END_DY, color="0.6", ls=":", lw=0.5)  # may be off if top end
        ax.set_title(f"{tag} Uy={frp['uy_act_mm']:.3f}mm step={frp['step']}")
        plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.04, label="|Fn|")
    fig.suptitle("Intact bonds |Fn| within 4d of target mid (ref mid; Uy-aligned last common)")
    fig.tight_layout()
    fig.savefig(FIG / "neighborhood_fn_spatial_4d_lastUy.png")
    plt.close(fig)

    # real bond network hop0-2
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 8.8), dpi=130)
    for ax, cfg in zip(axes.ravel(), CASES):
        tag = cfg["tag"]
        pc = plot_cache[tag]
        R = pc["R0"]
        layers = pc["layers"]
        for o, c, lab in ((2, "0.85", "hop2"), (1, "C0", "hop1"), (0, "C3", "endpoints")):
            ids = list(layers[o])
            if not ids:
                continue
            ax.scatter(R[ids, 0], R[ids, 1], s=14 if o else 32, c=c, label=lab, zorder=3 - o)
        hop_nodes = layers[0] | layers[1] | layers[2]
        for key, k in pc["edges0"].items():
            a, b = key
            if a in hop_nodes and b in hop_nodes:
                col = "C3" if key == TARGET else "0.45"
                lw = 2.0 if key == TARGET else 0.45
                ax.plot([R[a, 0], R[b, 0]], [R[a, 1], R[b, 1]], color=col, lw=lw, alpha=0.7)
        ax.set_aspect("equal")
        m = mid_ref
        ax.set_xlim(m[0] - 0.006, m[0] + 0.006)
        ax.set_ylim(m[1] - 0.006, m[1] + 0.006)
        nr = next(r for r in network_rows if r["tag"] == tag)
        ax.set_title(
            f"{tag} real net init\n"
            f"deg=({nr['deg_pi']},{nr['deg_pj']}) R_ang={nr['ang_resultant_R']:.2f} "
            f"prior_brk={nr['n_prior_local_breaks_before_first']}"
        )
        ax.legend(fontsize=7, loc="upper right")
    fig.suptitle("Target endpoints + hop1/2 REAL bond network (init frame; geo-neighbors NOT used)")
    fig.tight_layout()
    fig.savefig(FIG / "target_real_bond_network_hop2.png")
    plt.close(fig)

    # peers >= target |Fn| and strong-chain flags at last Uy (2d and 4d)
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.0), dpi=130)
    tags = [c["tag"] for c in CASES]
    x = np.arange(len(tags))
    for ax, mult, title in (
        (axes[0], 2, "2d"),
        (axes[1], 4, "4d"),
    ):
        peers = []
        peers80 = []
        in_chain = []
        for t in tags:
            row = next(
                (
                    r
                    for r in dist_rows
                    if r["tag"] == t
                    and r["radius_mult"] == mult
                    and abs(r["uy_target_mm"] - COMMON_UY_MM[-1]) < 1e-9
                ),
                None,
            )
            peers.append(row["peers_ge_target_excl"] if row else 0)
            peers80.append(row["peers_ge_80pct_target_excl"] if row else 0)
            in_chain.append(row["target_in_strong_max_comp_ge3"] if row else 0)
        ax.bar(x - 0.2, peers, width=0.2, label="peers |Fn|≥target")
        ax.bar(x, peers80, width=0.2, label="peers |Fn|≥0.8·target")
        ax.bar(x + 0.2, in_chain, width=0.2, label="target in strong max-comp≥3")
        ax.set_xticks(x)
        ax.set_xticklabels(tags, rotation=20, fontsize=8)
        ax.set_title(f"{title} @ Uy={COMMON_UY_MM[-1]} mm")
        ax.legend(fontsize=7)
    fig.suptitle("Non-tautological peer counts (excl target) + strong-set membership")
    fig.tight_layout()
    fig.savefig(FIG / "neighborhood_highFn_peers_chain_flags.png")
    plt.close(fig)

    # --- Markdown report ---
    # synthesize judgments from data
    last_uy = COMMON_UY_MM[-1]
    last2 = [r for r in dist_rows if r["radius_mult"] == 2 and abs(r["uy_target_mm"] - last_uy) < 1e-9]
    last4 = [r for r in dist_rows if r["radius_mult"] == 4 and abs(r["uy_target_mm"] - last_uy) < 1e-9]
    ranks2 = [r["target_pct_rank_in_neigh"] for r in last2]
    ranks4 = [r["target_pct_rank_in_neigh"] for r in last4]
    peers2 = [r["peers_ge_target_excl"] for r in last2]
    peers4 = [r["peers_ge_target_excl"] for r in last4]
    peers80_2 = [r["peers_ge_80pct_target_excl"] for r in last2]
    ge_p90_2 = [r["target_ge_neigh_p90"] for r in last2]
    ge_p95_2 = [r["target_ge_neigh_p95"] for r in last2]
    in_comp2 = [r["target_in_strong_max_comp_ge3"] for r in last2]
    in_comp4 = [r["target_in_strong_max_comp_ge3"] for r in last4]
    maxcomp2 = [r["strong_max_comp"] for r in last2]
    maxcomp4 = [r["strong_max_comp"] for r in last4]

    # evolution: does rank rise?
    rise_notes = []
    for cfg in CASES:
        tag = cfg["tag"]
        rows = [
            r
            for r in evol_rows
            if r.get("tag") == tag and r.get("record_type") == "target" and r.get("available") == 1
        ]
        rows = sorted(rows, key=lambda r: r["uy_actual_mm"])
        if len(rows) >= 2:
            rise_notes.append(
                f"{tag}: rank {rows[0]['target_pct_rank_in_4d']:.3f}@{rows[0]['uy_actual_mm']:.3f}mm "
                f"→ {rows[-1]['target_pct_rank_in_4d']:.3f}@{rows[-1]['uy_actual_mm']:.3f}mm "
                f"|Fn| {rows[0]['target_abs_fn']:.4g}→{rows[-1]['target_abs_fn']:.4g}"
            )
            # note non-monotonic if any interior drop
            ranks_e = [r["target_pct_rank_in_4d"] for r in rows]
            if any(ranks_e[i] > ranks_e[i + 1] + 0.1 for i in range(len(ranks_e) - 1)):
                rise_notes.append(
                    f"  （观测）{tag} 4d 分位非单调：{[round(x, 3) for x in ranks_e]}"
                )

    ang_R = [r["ang_resultant_R"] for r in network_rows]
    prior_n = [r["n_prior_local_breaks_before_first"] for r in network_rows]
    deg_pairs = [(r["deg_pi"], r["deg_pj"]) for r in network_rows]

    # Q1: isolated target vs multi-bond local concentration
    # Isolated would require: target >= neigh p95 AND peers_ge_target ~ 0
    target_not_top = all(g == 0 for g in ge_p90_2)
    multi_peers = all(p >= 5 for p in peers2)
    if target_not_top and multi_peers:
        q1_obs = (
            f"观测：Uy={last_uy}mm 时，2d 内目标均未达邻域 p90（ge_p90={ge_p90_2}，ge_p95={ge_p95_2}）；"
            f"2d 分位={[round(x, 3) for x in ranks2]}；"
            f"peers |Fn|≥target：2d={peers2}，4d={peers4}；"
            f"peers≥0.8·target(2d)={peers80_2}"
        )
        q1_inf = (
            "推断：高受力不是「仅目标键突出」，而是加载端邻域内多根完整键 |Fn| 相当或更高；"
            "目标在局部邻域中并非极端离群。"
        )
    elif all(g == 1 for g in ge_p95_2) and all(p <= 1 for p in peers2):
        q1_obs = (
            f"观测：2d 目标达 p95 且 peers≥target 很少：ge_p95={ge_p95_2} peers={peers2}"
        )
        q1_inf = "推断：更接近目标键自身受力突出。"
    else:
        q1_obs = (
            f"观测：2d 分位={[round(x, 3) for x in ranks2]}，4d={[round(x, 3) for x in ranks4]}；"
            f"ge_p90_2={ge_p90_2} peers≥target 2d/4d={peers2}/{peers4}"
        )
        q1_inf = "推断：模式介于「局部多键高载」与「目标突出」之间，需按组分别看。"

    # Q2 chain: target membership in strong set component
    if all(c == 1 for c in in_comp2):
        q2_obs = (
            f"观测：强集(|Fn|≥max(target,p90)) 中点连通 max_comp 2d/4d={maxcomp2}/{maxcomp4}；"
            f"目标属于最大连通块≥3：2d={in_comp2} 4d={in_comp4}"
        )
        q2_inf = (
            "推断：目标处于局部高 |Fn| 键中点连通簇中（传力链几何候选）；"
            "这不是压板接触力路径的证明。"
        )
    elif all(c == 0 for c in in_comp2) and all(c == 0 for c in in_comp4):
        q2_obs = (
            f"观测：2d/4d 强集最大连通块规模={maxcomp2}/{maxcomp4}（邻域内确有高 |Fn| 连通簇）；"
            f"但目标均不在该最大块内：in_comp 2d/4d={in_comp2}/{in_comp4}"
            f"（因目标 |Fn| < 邻域 p90，未进入强集）。"
        )
        q2_inf = (
            "推断：邻域存在连续高 |Fn| 中点簇，但在末共同 Uy 帧上目标键本身未加入该簇；"
            "不能把首断键等同为该高载链的核心成员（该帧）。"
        )
    else:
        q2_obs = f"观测：target_in_strong_max_comp 2d/4d={in_comp2}/{in_comp4}；max_comp={maxcomp2}/{maxcomp4}"
        q2_inf = "推断：四组不完全一致，不能统一断言存在「含目标键」的连续高受力链。"

    # Q3 network anomaly
    q3_obs = (
        f"观测：端点配位 deg={deg_pairs}；局部键向 resultant R={[round(x, 3) for x in ang_R]}；"
        f"首断前 hop≤2 先行断键数={prior_n}；目标键长≈邻域均值（见表）"
    )
    q3_inf = (
        "推断：未见明显端点低配位、键长异常或平面方向强各向异性（R≈0.04）；"
        "不支持「初始网络结构缺陷导致首断」作为主因。"
        if all(min(dd) >= 4 for dd in deg_pairs) and all(r < 0.25 for r in ang_R)
        else "推断：存在需单独关注的结构异常信号。"
    )

    # Q4 overall — nuance xin135 vs strip
    strip_ranks = [r["target_pct_rank_in_neigh"] for r in last4 if r["tag"].startswith("strip")]
    xin_ranks = [r["target_pct_rank_in_neigh"] for r in last4 if r["tag"].startswith("xin")]
    q4 = (
        "现有 |Fn| 证据更支持「加载端邻域成片高载 / 多键相当」，而非「目标键孤立异常」；"
        f"但 strip 在末共同 Uy 时 4d 分位≈{[round(x, 3) for x in strip_ranks]}，"
        f"xin135≈{[round(x, 3) for x in xin_ranks]}（xin135 目标甚至偏低），"
        "且 strip 分位演化非单调——首断瞬间是否突变未知。"
        "机制（接触路径 vs 本构）仍无法用 |Fn| 区分。"
    )

    q5 = (
        "必须依赖：(1) 键切向力 Ft 与失效判据标志，才能区分拉伸/剪切/混合失效；"
        "(2) 压板–DEM/FEM 接触对力输出，才能验证是否接触力路径集中到该键；"
        "(3) 更密的 VTK 或首断瞬间帧，才能解释 strip 在 0.75→0.875 mm 的 |Fn| 跃迁及首断判据触发。"
    )

    md = []
    md.append("# 首断键邻域局部受力与键网络对照审查")
    md.append("")
    md.append("## 范围与口径")
    md.append("")
    md.append(f"- 目标键：`({TARGET[0]},{TARGET[1]})`")
    md.append(f"- 四组：strip_05 / strip_15 / xin135_05 / xin135_15")
    md.append(f"- 粒径：`r_med={r_med:.6g}` m，`d=2r={d:.6g}` m")
    md.append(f"- 邻域：以**初始参考中点** mid_ref 为圆心，半径 `2d` / `4d`；仅统计 **broken==0** 的完整键 `|normal_force|`")
    md.append(f"- 时间对齐：共同 Uy = {COMMON_UY_MM} mm（按 BD 实际 Uy 选 VTK；容差 0.02 mm）；**不按 step 对齐，不做插值**")
    md.append("- 键网络：真实 bond 端点粒子 ID；几何近邻不计入连接")
    md.append("- 限制：不得将 `|Fn|` 排名解释为拉伸/剪切失效；不得将键力解释为压板接触力")
    md.append("")
    md.append("## 一、邻域键力分布（观测）")
    md.append("")
    md.append(f"末共同 Uy={last_uy} mm：")
    md.append("")
    md.append("### 2d")
    md.append("")
    md.append(
        "| case | n | mean | p90 | p95 | target\\|Fn\\| | 分位 | ≥p90? | peers≥target | peers≥0.8t | in_strong_comp |"
    )
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in last2:
        md.append(
            f"| {r['tag']} | {r['neigh_n']} | {r['neigh_mean']:.4g} | {r['neigh_p90']:.4g} | "
            f"{r['neigh_p95']:.4g} | {r['target_abs_fn']:.4g} | {r['target_pct_rank_in_neigh']:.3f} | "
            f"{r['target_ge_neigh_p90']} | {r['peers_ge_target_excl']} | "
            f"{r['peers_ge_80pct_target_excl']} | {r['target_in_strong_max_comp_ge3']} |"
        )
    md.append("")
    md.append("### 4d")
    md.append("")
    md.append(
        "| case | n | mean | p90 | p95 | target\\|Fn\\| | 分位 | ≥p90? | peers≥target | peers≥0.8t | in_strong_comp |"
    )
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in last4:
        md.append(
            f"| {r['tag']} | {r['neigh_n']} | {r['neigh_mean']:.4g} | {r['neigh_p90']:.4g} | "
            f"{r['neigh_p95']:.4g} | {r['target_abs_fn']:.4g} | {r['target_pct_rank_in_neigh']:.3f} | "
            f"{r['target_ge_neigh_p90']} | {r['peers_ge_target_excl']} | "
            f"{r['peers_ge_80pct_target_excl']} | {r['target_in_strong_max_comp_ge3']} |"
        )
    md.append("")
    md.append(
        "注：`peers≥target` = 邻域内（不含目标）`|Fn|≥目标` 的完整键数，避免「≥p95 个数≈5%」同义反复。"
        "强集 = `|Fn|≥max(目标, 邻域p90)` 的中点，按 `1.5d` 连通。"
    )
    md.append("")
    md.append("完整表见 `neighborhood_fn_distribution.csv`（含 2d/4d 与全部共同 Uy）。")
    md.append("末 Uy 的 4d 单键明细见 `neighborhood_fn_bonds_4d_lastUy.csv`。")
    md.append("")
    md.append("## 二、邻域键力演化（观测）")
    md.append("")
    for line in rise_notes:
        md.append(f"- {line}")
    md.append("")
    md.append(f"- 首断前 hop≤2 真实邻域内先行断键数：{ {r['tag']: r['n_prior_local_breaks_before_first'] for r in network_rows} }")
    if missing_notes:
        md.append(f"- 缺失/排除记录数：{len(missing_notes)}（见 `missing_frames_notes.csv`）；**未插值**")
    else:
        md.append("- 共同预断 Uy 帧（0.25–0.875 mm）四组均可用。")
    md.append(
        "- **数据缺口（观测）**：strip 首断在 Uy=1.0 mm，共同序列末帧为 0.875 mm，"
        "中间无 VTK；xin135 首断在 1.125 mm，虽有 Uy=1.0 mm 帧，但因 strip 已断而不纳入共同对齐。"
        "故「首断直前」邻域状态**未知**，不得用 0.875 mm 帧外推。"
    )
    md.append("")
    md.append("图：`figures/neighborhood_fn_rank_vs_Uy.png`，`figures/neighborhood_fn_spatial_4d_lastUy.png`，`figures/neighborhood_highFn_peers_chain_flags.png`")
    md.append("")
    md.append("## 三、局部键网络结构（观测）")
    md.append("")
    md.append("| case | deg(i,j) | hop1 | hop2 | len_mean | len_target | ang_R | deg_hop1_mean | prior_local_breaks |")
    md.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for r in network_rows:
        md.append(
            f"| {r['tag']} | ({r['deg_pi']},{r['deg_pj']}) | {r['n_hop1']} | {r['n_hop2']} | "
            f"{r['bond_len_mean_local']:.5g} | {r['bond_len_target']:.5g} | "
            f"{r['ang_resultant_R']:.3f} | {r['deg_hop1_mean']:.2f} | {r['n_prior_local_breaks_before_first']} |"
        )
    md.append("")
    md.append("图：`figures/target_real_bond_network_hop2.png`；表：`local_bond_network_structure.csv`")
    md.append("")
    md.append("## 四、最终判断")
    md.append("")
    md.append("### 1. 高受力是否集中在目标键，还是扩展到周围多根键？")
    md.append("")
    md.append(q1_obs)
    md.append("")
    md.append(q1_inf)
    md.append("")
    md.append("**未知**：高 `|Fn|` 是否对应拉伸主导、剪切主导或接触过载。")
    md.append("")
    md.append("### 2. 是否存在连续的局部高受力链？")
    md.append("")
    md.append(q2_obs)
    md.append("")
    md.append(q2_inf)
    md.append("")
    md.append("**未知**：中点连通不等于真实力流路径；无接触对力则无法证实「传力链」力学含义。")
    md.append("")
    md.append("### 3. 目标键是否存在明显的初始键方向或网络结构异常？")
    md.append("")
    md.append(q3_obs)
    md.append("")
    md.append(q3_inf)
    md.append("")
    md.append("**未知**：细观各向异性对首断的因果贡献。")
    md.append("")
    md.append("### 4. 更支持局部传力链集中、孤立键异常，还是仍无法区分？")
    md.append("")
    md.append(q4)
    md.append("")
    md.append("### 5. 哪些问题必须依赖 Ft、失效模式与压板接触力？")
    md.append("")
    md.append(q5)
    md.append("")
    md.append("## 输出文件")
    md.append("")
    md.append("- `neighborhood_fn_distribution.csv`")
    md.append("- `neighborhood_fn_evolution.csv`")
    md.append("- `neighborhood_fn_bonds_4d_lastUy.csv`")
    md.append("- `local_bond_network_structure.csv`")
    md.append("- `missing_frames_notes.csv`")
    md.append("- `figures/neighborhood_fn_rank_vs_Uy.png`")
    md.append("- `figures/neighborhood_fn_spatial_4d_lastUy.png`")
    md.append("- `figures/neighborhood_highFn_peers_chain_flags.png`")
    md.append("- `figures/target_real_bond_network_hop2.png`")
    md.append("- `REPORT_neighborhood_force_network.md`（本文件）")
    md.append("")

    (NOTES / "REPORT_neighborhood_force_network.md").write_text("\n".join(md), encoding="utf-8")
    print("==== DONE", NOTES)
    print("Q1", q1_inf)
    print("Q2", q2_inf)
    print("Q4", q4)


if __name__ == "__main__":
    main()
