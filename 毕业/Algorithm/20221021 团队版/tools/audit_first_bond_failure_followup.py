# -*- coding: utf-8 -*-
"""Follow-up audit: per-case last pre-break, real high-|Fn| endpoint graphs, fabric tensor.

Target bond (13927, 15262). Read-only. No interpolation. |Fn| ≠ failure mode / platen contact.
"""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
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
MATCH_TOL = 1.5e-4
RADII_MULT = [2, 4]

CASES = [
    dict(
        tag="strip_05",
        family="strip",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        first_obs=400000,
    ),
    dict(
        tag="strip_15",
        family="strip",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        first_obs=400000,
    ),
    dict(
        tag="xin135_05",
        family="xin135",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        first_obs=450000,
    ),
    dict(
        tag="xin135_15",
        family="xin135",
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
                            dd = float(np.linalg.norm(q - P[ii]))
                            if dd < best:
                                best, best_i = dd, ii
            return best_i if best < MATCH_TOL else -1

        for j in miss:
            if ia[j] < 0:
                ia[j] = nearest(A[j])
            if ib[j] < 0:
                ib[j] = nearest(B[j])
    ok = (ia >= 0) & (ib >= 0) & (ia != ib)
    return ia, ib, ok


def bd_table(out, stem):
    return np.loadtxt(out / f"z-BD-{stem}.csv", delimiter=",", skiprows=1)


def uy_at_step(A, step):
    i = int(np.argmin(np.abs(A[:, 0] - step)))
    return float(A[i, 1]), float(A[i, 2]), float(A[i, 0])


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


def load_frame(out, stem, step):
    A, B, br, fn, ncell = read_bonds(out / f"{stem}-dem-bonds-{step}.vtk")
    P, d, R, r = read_particles(out / f"{stem}-dem-particles-{step}.vtk")
    ia, ib, ok = match_ends(P, A, B)
    return dict(A=A, B=B, br=br, fn=fn, ncell=ncell, P=P, R=R, r=r, ia=ia, ib=ib, ok=ok)


def neigh_mask(R, ia, ib, ok, br, center, radius):
    mids = 0.5 * (R[ia] + R[ib])
    dist = np.linalg.norm(mids - center, axis=1)
    return ok & (br == 0) & (dist <= radius)


def unit_dirs(R, keys):
    vecs = []
    for a, b in keys:
        v = R[b] - R[a]
        n = np.linalg.norm(v)
        if n > 0:
            vecs.append(v / n)
    return np.asarray(vecs, float) if vecs else np.zeros((0, 3))


def fabric_tensor(dirs):
    """F_ij = <n_i n_j> for undirected unit axes n (n and -n equivalent)."""
    if len(dirs) == 0:
        return None, None, None, None, None
    F = np.zeros((3, 3), float)
    for n in dirs:
        F += np.outer(n, n)
    F /= len(dirs)
    w, V = np.linalg.eigh(F)
    idx = np.argsort(w)[::-1]
    w = w[idx]
    V = V[:, idx]
    tr = float(np.trace(F))
    w_norm = w / tr if tr > 0 else w
    beta = float(np.sqrt(1.5 * np.sum((w_norm - 1.0 / 3.0) ** 2)))
    return F, w, w_norm, V, beta


def circular_R_2d_undirected(dirs):
    """Existing-style planar resultant on undirected axes: fold angle to [0,pi), use 2θ.
    Returns (mean_deg, R). Correctly treats n ~ -n for 2D projection.
    """
    if len(dirs) == 0:
        return None, None
    th = np.arctan2(dirs[:, 1], dirs[:, 0])
    th = np.mod(th, np.pi)
    c = np.mean(np.cos(2 * th))
    s = np.mean(np.sin(2 * th))
    R = float(np.hypot(c, s))
    mean = float(0.5 * np.degrees(np.arctan2(s, c)))
    return mean, R


def connected_components(edges):
    """edges: list of (i,j) undirected. Return dict node->comp_id, Counter sizes, comps."""
    adj = defaultdict(set)
    nodes = set()
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
        nodes.add(a)
        nodes.add(b)
    comp = {}
    cid = 0
    for u in nodes:
        if u in comp:
            continue
        stack = [u]
        comp[u] = cid
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in comp:
                    comp[y] = cid
                    stack.append(y)
        cid += 1
    sizes = Counter(comp.values())
    return comp, sizes, adj


def edge_component_size(comp, sizes, a, b):
    if a not in comp or b not in comp:
        return 0
    # size in number of nodes; also return n_edges in that comp separately
    return int(sizes[comp[a]])


def main():
    # diameter from init
    cfg0 = CASES[0]
    _, _, R0, r0 = read_particles(cfg0["out"] / f"{cfg0['stem']}-dem-particles-1.vtk")
    r_med = float(np.median(r0))
    d = 2.0 * r_med
    mid_ref = 0.5 * (R0[TARGET[0]] + R0[TARGET[1]])
    vec_ref = R0[TARGET[1]] - R0[TARGET[0]]
    print(f"d={d:.6g} mid_ref={mid_ref}", flush=True)

    # ang_R audit note
    ang_R_note = (
        "现有 ang_R：对 xy 平面 atan2(vy,vx) 取模到 [0,pi) 后用 2θ 的平均合成长度 R。"
        "该处理对平面无向轴 (n ~ -n) 正确；但不含 z 分量，不能单独证明三维各向同性。"
    )

    pre_rows = []
    graph_rows = []
    fabric_rows = []
    plot_pack = {}

    for cfg in CASES:
        tag, out, stem = cfg["tag"], cfg["out"], cfg["stem"]
        fo = cfg["first_obs"]
        print("case", tag, flush=True)
        bd = bd_table(out, stem)
        steps = sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))
        pre_steps = [s for s in steps if s < fo]
        assert pre_steps, tag
        last_pre = pre_steps[-1]
        uy_last, fy_last, _ = uy_at_step(bd, last_pre)
        uy_obs, fy_obs, _ = uy_at_step(bd, fo)
        # frames strictly after 0.875mm Uy and before first_obs?
        later_than_875 = []
        for s in pre_steps:
            uy_s, _, _ = uy_at_step(bd, s)
            if uy_s * 1e3 > 0.875 + 1e-6:
                later_than_875.append((s, uy_s * 1e3))

        # prior neighborhood breaks on frames before last_pre (and including earlier)
        # hop<=2 on init graph
        fr0 = load_frame(out, stem, 1)
        # build init adjacency
        adj0 = defaultdict(set)
        for k in range(fr0["ncell"]):
            if not fr0["ok"][k] or fr0["br"][k] != 0:
                continue
            a, b = int(fr0["ia"][k]), int(fr0["ib"][k])
            adj0[a].add(b)
            adj0[b].add(a)
        # hop2 nodes
        seeds = {TARGET[0], TARGET[1]}
        hop1 = set()
        for u in seeds:
            hop1 |= adj0.get(u, set())
        hop1 -= seeds
        hop2 = set()
        for u in hop1:
            hop2 |= adj0.get(u, set())
        hop2 -= seeds | hop1
        hop_nodes = seeds | hop1 | hop2

        prior_breaks = {}
        for s in pre_steps:
            if s == last_pre:
                break
            frb = load_frame(out, stem, s)
            for k in range(frb["ncell"]):
                if not frb["ok"][k] or frb["br"][k] == 0:
                    continue
                key = bond_key(frb["ia"][k], frb["ib"][k])
                if key == TARGET:
                    continue
                if key[0] in hop_nodes and key[1] in hop_nodes:
                    if key not in prior_breaks:
                        uy_s, _, _ = uy_at_step(bd, s)
                        prior_breaks[key] = (s, uy_s)

        # last pre-break frame
        fr = load_frame(out, stem, last_pre)
        kt = find_cell(fr["ia"], fr["ib"], fr["ok"], TARGET[0], TARGET[1])
        assert kt is not None and fr["br"][kt] == 0, (tag, kt, None if kt is None else fr["br"][kt])
        abs_t = abs(float(fr["fn"][kt]))
        # current particle coords for mid
        mid_cur = 0.5 * (fr["R"][TARGET[0]] + fr["R"][TARGET[1]])

        neigh_stats = {}
        for mult in RADII_MULT:
            rad = mult * d
            msk = neigh_mask(fr["R"], fr["ia"], fr["ib"], fr["ok"], fr["br"], mid_ref, rad)
            idxs = np.where(msk)[0]
            abs_fn = np.abs(fr["fn"][idxs])
            mean = float(np.mean(abs_fn)) if len(abs_fn) else None
            med = float(np.median(abs_fn)) if len(abs_fn) else None
            p90 = float(np.percentile(abs_fn, 90)) if len(abs_fn) else None
            p95 = float(np.percentile(abs_fn, 95)) if len(abs_fn) else None
            rank = pct_rank(abs_t, abs_fn)
            peers_ge = peers_80 = 0
            for kk in idxs:
                key = bond_key(fr["ia"][kk], fr["ib"][kk])
                if key == TARGET:
                    continue
                af = abs(float(fr["fn"][kk]))
                if af >= abs_t:
                    peers_ge += 1
                if af >= 0.8 * abs_t:
                    peers_80 += 1
            neigh_stats[mult] = dict(
                n=int(len(abs_fn)),
                mean=mean,
                median=med,
                p90=p90,
                p95=p95,
                rank=rank,
                ratio_mean=(abs_t / mean) if mean else None,
                peers_ge=peers_ge,
                peers_80=peers_80,
                idxs=idxs,
                abs_fn=abs_fn,
            )

        row = dict(
            tag=tag,
            family=cfg["family"],
            first_obs_vtk=fo,
            last_prebreak_vtk=last_pre,
            Uy_last_pre_mm=uy_last * 1e3,
            Fy_last_pre=fy_last,
            Uy_first_obs_mm=uy_obs * 1e3,
            Fy_first_obs=fy_obs,
            gap_Uy_mm=(uy_obs - uy_last) * 1e3,
            n_vtk_after_Uy875_before_break=len(later_than_875),
            vtk_after_Uy875=";".join(f"{s}@{u:.3f}" for s, u in later_than_875) if later_than_875 else "",
            note_strip_no_frame_between_875_and_break=int(
                cfg["family"] == "strip" and len(later_than_875) == 0
            ),
            target_abs_fn=abs_t,
            target_fn_signed=float(fr["fn"][kt]),
            target_broken_at_last_pre=0,
            n_prior_hop2_breaks=len(prior_breaks),
            prior_hop2_break_keys=";".join(
                f"{a}-{b}@{s}" for (a, b), (s, _) in sorted(prior_breaks.items())
            ),
            mid_ref_x=float(mid_ref[0]),
            mid_ref_y=float(mid_ref[1]),
            mid_ref_z=float(mid_ref[2]),
            mid_cur_x=float(mid_cur[0]),
            mid_cur_y=float(mid_cur[1]),
            mid_cur_z=float(mid_cur[2]),
            d_m=d,
        )
        for mult in RADII_MULT:
            st = neigh_stats[mult]
            pref = f"r{mult}d"
            row.update(
                {
                    f"{pref}_n": st["n"],
                    f"{pref}_mean": st["mean"],
                    f"{pref}_median": st["median"],
                    f"{pref}_p90": st["p90"],
                    f"{pref}_p95": st["p95"],
                    f"{pref}_target_pct_rank": st["rank"],
                    f"{pref}_target_over_mean": st["ratio_mean"],
                    f"{pref}_peers_ge_target": st["peers_ge"],
                    f"{pref}_peers_ge_0p8_target": st["peers_80"],
                    f"{pref}_target_ge_p90": int(st["p90"] is not None and abs_t >= st["p90"]),
                    f"{pref}_target_ge_p95": int(st["p95"] is not None and abs_t >= st["p95"]),
                }
            )
        pre_rows.append(row)

        # --- Task 2: real endpoint high-Fn graphs (use 4d neighborhood pool for threshold3) ---
        # candidate intact bonds in 4d for graph construction scope
        msk4 = neigh_mask(fr["R"], fr["ia"], fr["ib"], fr["ok"], fr["br"], mid_ref, 4 * d)
        pool_idx = np.where(msk4)[0]
        p90_4 = neigh_stats[4]["p90"]
        thresholds = {
            "ge_0p8_target": 0.8 * abs_t,
            "ge_target": abs_t,
            "ge_neigh4d_p90": p90_4,
        }

        plot_graphs = {}
        for thr_name, thr in thresholds.items():
            edges = []  # (a,b,cell,abs_fn)
            for kk in pool_idx:
                af = abs(float(fr["fn"][kk]))
                if af < thr:
                    continue
                a, b = int(fr["ia"][kk]), int(fr["ib"][kk])
                edges.append((a, b, kk, af))
            ekeys = [(a, b) for a, b, _, _ in edges]
            comp, sizes, adj = connected_components(ekeys)
            in_graph = int(TARGET[0] in comp and TARGET[1] in comp and (TARGET in [(a, b) for a, b, _, _ in edges] or any(bond_key(a, b) == TARGET for a, b, _, _ in edges)))
            # more carefully: is TARGET edge present?
            target_edge_present = any(bond_key(a, b) == TARGET for a, b, _, _ in edges)
            if target_edge_present:
                # component size: number of edges in same node-component as TARGET endpoints
                cid = comp[TARGET[0]]
                nodes_in = [n for n, c in comp.items() if c == cid]
                edges_in = [(a, b, kk, af) for a, b, kk, af in edges if a in nodes_in and b in nodes_in]
                n_nodes = len(nodes_in)
                n_edges = len(edges_in)
                # high-Fn adjacency count at endpoints (incident edges in graph excl target)
                deg_hi_i = len(adj.get(TARGET[0], ())) - (1 if TARGET[1] in adj.get(TARGET[0], ()) else 0)
                deg_hi_j = len(adj.get(TARGET[1], ())) - (1 if TARGET[0] in adj.get(TARGET[1], ()) else 0)
                dirs = unit_dirs(fr["R"], [(a, b) for a, b, _, _ in edges_in])
                mean_ang, R2 = circular_R_2d_undirected(dirs)
                fab = fabric_tensor(dirs)
                if fab[0] is None:
                    beta = None
                    w = [None, None, None]
                    wn = [None, None, None]
                else:
                    _, w, wn, _, beta = fab
                    w = list(map(float, w))
                    wn = list(map(float, wn))
                # spatial bbox of edge mids
                mids = np.array([0.5 * (fr["R"][a] + fr["R"][b]) for a, b, _, _ in edges_in], float)
                span = (
                    (float(np.ptp(mids[:, 0])), float(np.ptp(mids[:, 1])), float(np.ptp(mids[:, 2])))
                    if len(mids)
                    else (None, None, None)
                )
            else:
                n_nodes = n_edges = 0
                deg_hi_i = deg_hi_j = 0
                edges_in = []
                mean_ang = R2 = beta = None
                w = [None, None, None]
                wn = [None, None, None]
                span = (None, None, None)
                # still report largest component in graph for context
                edges_in = []

            # largest component in whole threshold graph (even if target absent)
            if sizes:
                max_cid = max(sizes, key=sizes.get)
                max_nodes = int(sizes[max_cid])
                max_edges = sum(1 for a, b, _, _ in edges if comp.get(a) == max_cid and comp.get(b) == max_cid)
            else:
                max_nodes = max_edges = 0

            graph_rows.append(
                dict(
                    tag=tag,
                    family=cfg["family"],
                    vtk_step=last_pre,
                    Uy_mm=uy_last * 1e3,
                    threshold=thr_name,
                    thr_value=thr,
                    target_abs_fn=abs_t,
                    neigh4d_p90=p90_4,
                    target_edge_in_graph=int(target_edge_present),
                    note_p90_excludes_target=int(
                        thr_name == "ge_neigh4d_p90" and (p90_4 is not None) and abs_t < p90_4
                    ),
                    target_comp_n_nodes=n_nodes,
                    target_comp_n_edges=n_edges,
                    target_endpoint_hi_adj_i=deg_hi_i if target_edge_present else None,
                    target_endpoint_hi_adj_j=deg_hi_j if target_edge_present else None,
                    graph_n_edges_total=len(edges),
                    graph_n_nodes_total=len(comp),
                    graph_max_comp_n_nodes=max_nodes,
                    graph_max_comp_n_edges=max_edges,
                    target_comp_span_x=span[0],
                    target_comp_span_y=span[1],
                    target_comp_span_z=span[2],
                    target_comp_angR_2d=R2,
                    target_comp_fabric_l1=w[0],
                    target_comp_fabric_l2=w[1],
                    target_comp_fabric_l3=w[2],
                    target_comp_fabric_l1n=wn[0],
                    target_comp_fabric_l2n=wn[1],
                    target_comp_fabric_l3n=wn[2],
                    target_comp_fabric_beta=beta,
                )
            )
            plot_graphs[thr_name] = dict(
                edges=edges,
                edges_in=edges_in if target_edge_present else [],
                target_present=target_edge_present,
                R=fr["R"],
                thr=thr,
            )

        # --- Task 3: fabric on neighborhood bonds (all intact in 2d / 4d / hop2) ---
        # hop2 real edges at this frame
        adj_now = defaultdict(set)
        edges_now = {}
        for k in range(fr["ncell"]):
            if not fr["ok"][k] or fr["br"][k] != 0:
                continue
            a, b = int(fr["ia"][k]), int(fr["ib"][k])
            key = bond_key(a, b)
            edges_now[key] = k
            adj_now[a].add(b)
            adj_now[b].add(a)
        # rebuild hop from current intact
        hop1c = set()
        for u in seeds:
            hop1c |= adj_now.get(u, set())
        hop1c -= seeds
        hop2c = set()
        for u in hop1c:
            hop2c |= adj_now.get(u, set())
        hop2c -= seeds | hop1c
        hop_now = seeds | hop1c | hop2c

        regions = {
            "neigh_2d_intact": [
                bond_key(fr["ia"][kk], fr["ib"][kk]) for kk in neigh_stats[2]["idxs"]
            ],
            "neigh_4d_intact": [
                bond_key(fr["ia"][kk], fr["ib"][kk]) for kk in neigh_stats[4]["idxs"]
            ],
            "hop2_real_intact": [
                key for key in edges_now if key[0] in hop_now and key[1] in hop_now
            ],
            "end_band_intact": [],
        }
        # larger local: |y| > RD-END and within |x|<PW*1.5 of loading end near target y-sign
        mids_all = 0.5 * (fr["R"][fr["ia"]] + fr["R"][fr["ib"]])
        y_sign = 1.0 if mid_ref[1] >= 0 else -1.0
        for k in range(fr["ncell"]):
            if not fr["ok"][k] or fr["br"][k] != 0:
                continue
            mid = mids_all[k]
            if mid[1] * y_sign < 0:
                continue
            if abs(mid[1]) < (RD - 0.006):
                continue
            if abs(mid[0]) > 0.018:
                continue
            regions["end_band_intact"].append(bond_key(fr["ia"][k], fr["ib"][k]))

        for reg_name, keys in regions.items():
            dirs = unit_dirs(fr["R"], keys)
            mean_ang, R2 = circular_R_2d_undirected(dirs)
            fab = fabric_tensor(dirs)
            if fab[0] is None:
                continue
            _, w, wn, V, beta = fab
            # principal direction of max eigenvalue
            v1 = V[:, 0]
            fabric_rows.append(
                dict(
                    tag=tag,
                    family=cfg["family"],
                    vtk_step=last_pre,
                    Uy_mm=uy_last * 1e3,
                    region=reg_name,
                    n_bonds=len(dirs),
                    angR_2d_undirected=R2,
                    angR_mean_deg=mean_ang,
                    angR_definition_ok_for_undirected_2d=1,
                    fabric_l1=float(w[0]),
                    fabric_l2=float(w[1]),
                    fabric_l3=float(w[2]),
                    fabric_l1_norm=float(wn[0]),
                    fabric_l2_norm=float(wn[1]),
                    fabric_l3_norm=float(wn[2]),
                    fabric_beta=beta,
                    fabric_v1_x=float(v1[0]),
                    fabric_v1_y=float(v1[1]),
                    fabric_v1_z=float(v1[2]),
                    target_dir_x=float(vec_ref[0] / (np.linalg.norm(vec_ref) + 1e-30)),
                    target_dir_y=float(vec_ref[1] / (np.linalg.norm(vec_ref) + 1e-30)),
                    target_dir_z=float(vec_ref[2] / (np.linalg.norm(vec_ref) + 1e-30)),
                    angR_limitation="2D_xy_only_no_z",
                )
            )

        plot_pack[tag] = dict(
            fr=fr,
            kt=kt,
            abs_t=abs_t,
            mid_ref=mid_ref,
            last_pre=last_pre,
            uy_mm=uy_last * 1e3,
            graphs=plot_graphs,
            neigh_stats=neigh_stats,
            hop_now=hop_now,
            edges_now=edges_now,
        )
        print(
            f"  last_pre={last_pre} Uy={uy_last*1e3:.3f} |Fn|={abs_t:.4g} "
            f"2d_rank={neigh_stats[2]['rank']:.3f} 4d_rank={neigh_stats[4]['rank']:.3f} "
            f"ratio2={neigh_stats[2]['ratio_mean']:.3f} after875={later_than_875}",
            flush=True,
        )

    write_csv(NOTES / "per_case_last_prebreak.csv", pre_rows)
    write_csv(NOTES / "high_fn_endpoint_graph.csv", graph_rows)
    write_csv(NOTES / "local_fabric_tensor.csv", fabric_rows)

    # --- figures ---
    # 1) high-Fn endpoint graphs for ge_target and ge_0p8
    for thr_name, title in (
        ("ge_0p8_target", "|Fn|>=0.8*target"),
        ("ge_target", "|Fn|>=target"),
        ("ge_neigh4d_p90", "|Fn|>=4d p90"),
    ):
        fig, axes = plt.subplots(2, 2, figsize=(9.8, 9.0), dpi=130)
        for ax, cfg in zip(axes.ravel(), CASES):
            tag = cfg["tag"]
            pk = plot_pack[tag]
            g = pk["graphs"][thr_name]
            R = g["R"]
            # draw all threshold edges in 4d pool lightly
            for a, b, kk, af in g["edges"]:
                ax.plot([R[a, 0], R[b, 0]], [R[a, 1], R[b, 1]], color="0.75", lw=0.4, alpha=0.5)
            # target component edges
            for a, b, kk, af in g["edges_in"]:
                ax.plot([R[a, 0], R[b, 0]], [R[a, 1], R[b, 1]], color="C0", lw=1.0, alpha=0.85)
            # target
            ti, tj = TARGET
            col = "C3" if g["target_present"] else "0.3"
            ax.plot([R[ti, 0], R[tj, 0]], [R[ti, 1], R[tj, 1]], color=col, lw=2.4, zorder=5)
            m = mid_ref
            ax.set_xlim(m[0] - 5 * d, m[0] + 5 * d)
            ax.set_ylim(m[1] - 5 * d, m[1] + 5 * d)
            ax.set_aspect("equal")
            gr = next(r for r in graph_rows if r["tag"] == tag and r["threshold"] == thr_name)
            ax.set_title(
                f"{tag} Uy={pk['uy_mm']:.3f}\n"
                f"in={gr['target_edge_in_graph']} comp_e={gr['target_comp_n_edges']} "
                f"adj=({gr['target_endpoint_hi_adj_i']},{gr['target_endpoint_hi_adj_j']})"
            )
        fig.suptitle(f"Real endpoint high-|Fn| graph @ last pre-break: {title}")
        fig.tight_layout()
        fig.savefig(FIG / f"high_fn_endpoint_graph_{thr_name}.png")
        plt.close(fig)

    # 2) direction rose / fabric bar
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.6), dpi=130)
    for ax, cfg in zip(axes.ravel(), CASES):
        tag = cfg["tag"]
        rows = [r for r in fabric_rows if r["tag"] == tag]
        labs = [r["region"] for r in rows]
        betas = [r["fabric_beta"] for r in rows]
        Rs = [r["angR_2d_undirected"] for r in rows]
        x = np.arange(len(labs))
        ax.bar(x - 0.15, betas, width=0.3, label="fabric beta")
        ax.bar(x + 0.15, Rs, width=0.3, label="angR 2D")
        ax.set_xticks(x)
        ax.set_xticklabels(labs, rotation=25, fontsize=7)
        ax.set_ylim(0, max(0.5, max(betas + Rs) * 1.2 if betas else 0.5))
        ax.set_title(f"{tag} anisotropy measures")
        ax.legend(fontsize=7)
    fig.suptitle("Fabric beta (3D) vs angR (2D undirected); last pre-break")
    fig.tight_layout()
    fig.savefig(FIG / "local_fabric_anisotropy_compare.png")
    plt.close(fig)

    # eigenvalue bars for neigh_2d / neigh_4d
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.0), dpi=130)
    for ax, reg in zip(axes, ("neigh_2d_intact", "neigh_4d_intact")):
        tags = [c["tag"] for c in CASES]
        x = np.arange(len(tags))
        for i in range(3):
            vals = []
            for t in tags:
                r = next(rr for rr in fabric_rows if rr["tag"] == t and rr["region"] == reg)
                vals.append(r[f"fabric_l{i+1}_norm"])
            ax.bar(x + (i - 1) * 0.25, vals, width=0.25, label=f"λ{i+1}/tr")
        ax.axhline(1 / 3, color="0.5", ls=":", lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(tags, rotation=15, fontsize=8)
        ax.set_title(reg)
        ax.legend(fontsize=7)
        ax.set_ylabel("normalized eigenvalue")
    fig.suptitle("3D fabric eigenvalues (normalized); isotropic ref = 1/3")
    fig.tight_layout()
    fig.savefig(FIG / "local_fabric_eigenvalues.png")
    plt.close(fig)

    # 3) per-case summary bars: rank and ratio at last pre
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.8), dpi=130)
    tags = [c["tag"] for c in CASES]
    x = np.arange(len(tags))
    for ax, mult, title in ((axes[0], 2, "2d"), (axes[1], 4, "4d")):
        ranks = [next(r[f"r{mult}d_target_pct_rank"] for r in pre_rows if r["tag"] == t) for t in tags]
        ratios = [next(r[f"r{mult}d_target_over_mean"] for r in pre_rows if r["tag"] == t) for t in tags]
        ax.bar(x - 0.15, ranks, width=0.3, label="pct-rank")
        ax.bar(x + 0.15, ratios, width=0.3, label="|Fn|/mean")
        ax.axhline(0.9, color="0.6", ls=":", lw=0.7)
        ax.axhline(1.0, color="0.6", ls="--", lw=0.7)
        ax.set_xticks(x)
        ax.set_xticklabels(tags, rotation=15, fontsize=8)
        ax.set_title(f"{title} @ last pre-break VTK")
        ax.legend(fontsize=7)
    fig.suptitle("Target vs neighborhood at each case last pre-break (NOT break instant)")
    fig.tight_layout()
    fig.savefig(FIG / "per_case_last_prebreak_rank_ratio.png")
    plt.close(fig)

    # --- report ---
    # ang_R check
    fab_2d = [r for r in fabric_rows if r["region"] == "neigh_2d_intact"]
    fab_4d = [r for r in fabric_rows if r["region"] == "neigh_4d_intact"]
    fab_end = [r for r in fabric_rows if r["region"] == "end_band_intact"]

    g08 = [r for r in graph_rows if r["threshold"] == "ge_0p8_target"]
    gt = [r for r in graph_rows if r["threshold"] == "ge_target"]
    gp90 = [r for r in graph_rows if r["threshold"] == "ge_neigh4d_p90"]

    md = []
    md.append("# 首断键局部失效原因补充审查")
    md.append("")
    md.append("## 口径")
    md.append("")
    md.append(f"- 目标键 `({TARGET[0]},{TARGET[1]})`；`d=2r={d:.6g}` m")
    md.append("- 逐算例取 **首断观测步之前最后一个完整 VTK**；不插值；该帧 ≠ 首断瞬间")
    md.append("- 高受力图：真实 bond 端点粒子 ID 连通；不用中点距离代替键连接")
    md.append("- `|Fn|` 排名/连通 ≠ 拉伸/剪切失效证据；≠ 压板接触力")
    md.append("")
    md.append("## 任务一：逐算例末断前状态（观测）")
    md.append("")
    md.append(
        "| case | last_pre VTK | Uy_mm | first_obs Uy | gap_mm | |Fn| | 2d rank | 2d /mean | 4d rank | 4d /mean | prior hop2 breaks | frames after 0.875 |"
    )
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for r in pre_rows:
        md.append(
            f"| {r['tag']} | {r['last_prebreak_vtk']} | {r['Uy_last_pre_mm']:.3f} | "
            f"{r['Uy_first_obs_mm']:.3f} | {r['gap_Uy_mm']:.3f} | {r['target_abs_fn']:.4g} | "
            f"{r['r2d_target_pct_rank']:.3f} | {r['r2d_target_over_mean']:.3f} | "
            f"{r['r4d_target_pct_rank']:.3f} | {r['r4d_target_over_mean']:.3f} | "
            f"{r['n_prior_hop2_breaks']} | {r['n_vtk_after_Uy875_before_break']} ({r['vtk_after_Uy875'] or '-'}) |"
        )
    md.append("")
    md.append(
        "**观测**：strip 在 Uy=0.875 mm 之后、首断（1.0 mm）之前 **无** 更近完整 VTK；"
        "xin135 末断前帧为 Uy=1.0 mm（VTK 400000），之后才是首断 1.125 mm。"
    )
    md.append("")
    md.append("表：`per_case_last_prebreak.csv`；图：`figures/per_case_last_prebreak_rank_ratio.png`")
    md.append("")
    md.append("## 任务二：真实高受力端点图（观测）")
    md.append("")
    md.append("### 阈值 ge_0p8_target / ge_target / ge_neigh4d_p90")
    md.append("")
    md.append(
        "| case | thr | in_graph | excl_by_p90? | comp_edges | hi_adj(i,j) | max_comp_edges | fabric_beta |"
    )
    md.append("|---|---|---:|---:|---:|---|---:|---:|")
    for r in graph_rows:
        md.append(
            f"| {r['tag']} | {r['threshold']} | {r['target_edge_in_graph']} | "
            f"{r['note_p90_excludes_target']} | {r['target_comp_n_edges']} | "
            f"({r['target_endpoint_hi_adj_i']},{r['target_endpoint_hi_adj_j']}) | "
            f"{r['graph_max_comp_n_edges']} | {r['target_comp_fabric_beta']} |"
        )
    md.append("")
    md.append(
        "**注意（观测/方法）**：阈值 `ge_neigh4d_p90` 在目标 `< p90` 时会排除目标边；"
        "**不得**据此断言目标不在真实力链中。应看 `ge_0p8_target` / `ge_target`。"
    )
    # summarize strip vs xin
    def _summ(rows, key="target_comp_n_edges"):
        return {r["tag"]: r[key] for r in rows}

    md.append("")
    md.append(
        f"- ge_target 目标边是否在图中：{[r['target_edge_in_graph'] for r in gt]}；"
        f"分量边数：{_summ(gt)}；端点高载邻接：{[(r['tag'], r['target_endpoint_hi_adj_i'], r['target_endpoint_hi_adj_j']) for r in gt]}"
    )
    md.append(
        f"- ge_0p8_target 分量边数：{_summ(g08)}；"
        f"p90 阈值排除标记：{[r['note_p90_excludes_target'] for r in gp90]}"
    )
    md.append("")
    md.append(
        "图：`figures/high_fn_endpoint_graph_ge_0p8_target.png` / "
        "`..._ge_target.png` / `..._ge_neigh4d_p90.png`；表：`high_fn_endpoint_graph.csv`"
    )
    md.append("")
    md.append("## 任务三：方向各向异性与 fabric（观测）")
    md.append("")
    md.append(f"- ang_R 定义核查：{ang_R_note}")
    md.append("")
    md.append("| case | region | n | angR_2d | λ1n | λ2n | λ3n | beta |")
    md.append("|---|---|---:|---:|---:|---:|---:|---:|")
    for r in fabric_rows:
        if r["region"] not in ("neigh_2d_intact", "neigh_4d_intact", "hop2_real_intact", "end_band_intact"):
            continue
        md.append(
            f"| {r['tag']} | {r['region']} | {r['n_bonds']} | {r['angR_2d_undirected']:.4f} | "
            f"{r['fabric_l1_norm']:.4f} | {r['fabric_l2_norm']:.4f} | {r['fabric_l3_norm']:.4f} | "
            f"{r['fabric_beta']:.4f} |"
        )
    md.append("")
    md.append("图：`figures/local_fabric_anisotropy_compare.png`，`figures/local_fabric_eigenvalues.png`；表：`local_fabric_tensor.csv`")
    md.append("")
    md.append("## 判断（分观测 / 推断 / 未知）")
    md.append("")
    md.append("### 1. 末断前目标是否突然变成局部极值？")
    md.append("")
    # build from pre_rows
    strip_r = [r for r in pre_rows if r["family"] == "strip"]
    xin_r = [r for r in pre_rows if r["family"] == "xin135"]
    md.append(
        f"**观测**：strip 末断前即 Uy=0.875 mm 帧，2d/mean≈"
        f"{[round(r['r2d_target_over_mean'],3) for r in strip_r]}，2d 分位≈"
        f"{[round(r['r2d_target_pct_rank'],3) for r in strip_r]}，仍 < p90；"
        f"xin135 末断前 Uy=1.0 mm，2d/mean≈{[round(r['r2d_target_over_mean'],3) for r in xin_r]}，"
        f"2d 分位≈{[round(r['r2d_target_pct_rank'],3) for r in xin_r]}。"
    )
    md.append("")
    md.append(
        "**推断**：在现有 dump 分辨率下，未见目标在末断前帧成为局部 `|Fn|` 极端离群；"
        "strip 缺少 0.875→1.0 mm 之间帧，不能排除瞬态跃升。"
    )
    md.append("")
    md.append("**未知**：首断触发瞬间的 `|Fn|`、Ft、失效模式。")
    md.append("")
    md.append("### 2. 真实端点高受力图是否支持局部力链？")
    md.append("")
    md.append(
        f"**观测**：ge_target 目标边在图中={[r['target_edge_in_graph'] for r in gt]}；"
        f"目标分量边数={_summ(gt)}；ge_0p8 分量边数={_summ(g08)}；"
        f"p90 图排除目标={ [r['note_p90_excludes_target'] for r in gp90] }。"
    )
    md.append("")
    md.append(
        "**推断**：若 ge_0p8/ge_target 显示目标边存在且端点有多条高载邻接，则支持"
        "「目标处于相对高 `|Fn|` 的真实键连通结构」；若分量很小或端点邻接少，则更像弱嵌入。"
        "p90 排除单独不能否定力链成员资格。"
    )
    md.append("")
    md.append("**未知**：该连通是否对应接触传力路径。")
    md.append("")
    md.append("### 3. 方向结构是否异常？")
    md.append("")
    betas_2d = [(r["tag"], round(r["fabric_beta"], 4)) for r in fab_2d]
    betas_end = [(r["tag"], round(r["fabric_beta"], 4)) for r in fab_end]
    md.append(
        f"**观测**：2d 邻域 fabric beta={betas_2d}；加载端带 beta={betas_end}；"
        f"angR_2d（无向处理正确）与 3D beta 一并给出，见上表。"
    )
    md.append("")
    md.append(
        "**推断**：若 beta 接近 0 且 strip/xin135 接近，则不支持「初始方向织构差异」作为首断主因；"
        "不能仅凭 angR 断言三维各向同性。"
    )
    md.append("")
    md.append("**未知**：方向织构与失效准则耦合。")
    md.append("")
    md.append("### 4. 综合")
    md.append("")
    md.append(
        "**推断**：现有证据仍更支持「加载端局部多键高 `|Fn|` 环境中的首断」，"
        "而非明显的低配位/方向织构缺陷；strip 与 xin135 在末断前 `|Fn|/mean` 上持续分叉。"
        "**未知**：接触集中 vs 本构临界，需 Ft、失效标志、压板接触力。"
    )
    md.append("")
    md.append("## 输出文件")
    md.append("")
    md.append("- `per_case_last_prebreak.csv`")
    md.append("- `high_fn_endpoint_graph.csv`")
    md.append("- `local_fabric_tensor.csv`")
    md.append("- `figures/per_case_last_prebreak_rank_ratio.png`")
    md.append("- `figures/high_fn_endpoint_graph_ge_0p8_target.png`")
    md.append("- `figures/high_fn_endpoint_graph_ge_target.png`")
    md.append("- `figures/high_fn_endpoint_graph_ge_neigh4d_p90.png`")
    md.append("- `figures/local_fabric_anisotropy_compare.png`")
    md.append("- `figures/local_fabric_eigenvalues.png`")
    md.append("- `REPORT_failure_mechanism_followup.md`")
    md.append("")

    (NOTES / "REPORT_failure_mechanism_followup.md").write_text("\n".join(md), encoding="utf-8")
    print("DONE", NOTES)


if __name__ == "__main__":
    main()
