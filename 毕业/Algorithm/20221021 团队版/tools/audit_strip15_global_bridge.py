# -*- coding: utf-8 -*-
"""Explain strip_15 vs strip_05 global high-|Fn| component expansion at Uy=0.875.

Threshold: pooled_all_intact_p90 from four cases at common Uy (same as comparability report).
Real endpoint graph only. Midpoint distance used solely for 4d spatial tagging.
Writes REPORT_strip15_global_bridge.md only.
"""
from __future__ import annotations

from collections import defaultdict, deque
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
NOTES = (
    ROOT
    / "scans"
    / "four_new_femdem_compare"
    / "bond_fail_contact_audit"
    / "first_bond_13927_15262"
)

TARGET = (13927, 15262)
MATCH_TOL = 1.5e-4
UY_MM = 0.875

CASES = [
    dict(
        tag="strip_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
    ),
    dict(
        tag="strip_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
    ),
    dict(
        tag="xin135_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
    ),
    dict(
        tag="xin135_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
    ),
]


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
    return ia, ib, (ia >= 0) & (ib >= 0) & (ia != ib)


def find_step(out, stem, uy_mm, tol=0.02):
    steps = sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))
    bd = np.loadtxt(out / f"z-BD-{stem}.csv", delimiter=",", skiprows=1)
    best, best_du = None, np.inf
    for s in steps:
        i = int(np.argmin(np.abs(bd[:, 0] - s)))
        uy = float(bd[i, 1])
        du = abs(uy * 1e3 - uy_mm)
        if du < best_du:
            best_du, best = du, (s, uy, float(bd[i, 2]))
    if best is None or best_du > tol:
        return None
    return best


def load(out, stem, step):
    A, B, br, fn, ncell = read_bonds(out / f"{stem}-dem-bonds-{step}.vtk")
    P, d, R, r = read_particles(out / f"{stem}-dem-particles-{step}.vtk")
    ia, ib, ok = match_ends(P, A, B)
    return dict(br=br, fn=fn, ncell=ncell, R=R, r=r, ia=ia, ib=ib, ok=ok)


def build_high_edges(fr, thr, mid_ref, rad4):
    """Return list of dict edges above thr among intact bonds."""
    edges = []
    for k in range(fr["ncell"]):
        if not fr["ok"][k] or fr["br"][k] != 0:
            continue
        af = abs(float(fr["fn"][k]))
        if af < thr:
            continue
        a, b = int(fr["ia"][k]), int(fr["ib"][k])
        mid = 0.5 * (fr["R"][a] + fr["R"][b])
        dist = float(np.linalg.norm(mid - mid_ref))
        edges.append(
            dict(
                a=a,
                b=b,
                key=bond_key(a, b),
                abs_fn=af,
                mid=mid,
                dist=dist,
                in_4d=dist <= rad4,
            )
        )
    return edges


def component_from_target(edges, target=TARGET):
    adj = defaultdict(list)  # node -> list of edge indices
    for i, e in enumerate(edges):
        adj[e["a"]].append(i)
        adj[e["b"]].append(i)
    # BFS from target endpoints over real endpoints
    if not any(e["key"] == target for e in edges):
        return set(), set(), []
    seen_n = {target[0], target[1]}
    seen_e = set()
    q = deque([target[0], target[1]])
    while q:
        u = q.popleft()
        for ei in adj.get(u, ()):
            if ei in seen_e:
                continue
            seen_e.add(ei)
            e = edges[ei]
            for v in (e["a"], e["b"]):
                if v not in seen_n:
                    seen_n.add(v)
                    q.append(v)
    comp_edges = [edges[i] for i in sorted(seen_e)]
    return seen_n, seen_e, comp_edges


def bridge_edges(comp_edges):
    """Edges in target global component with midpoint outside 4d."""
    return [e for e in comp_edges if not e["in_4d"]]


def local_edges(comp_edges):
    return [e for e in comp_edges if e["in_4d"]]


def cut_bridges(comp_edges):
    """Bridge edges that touch at least one node also incident to a local-4d edge in the component.
    These are the immediate exits from the local cluster.
    """
    local_nodes = set()
    for e in comp_edges:
        if e["in_4d"]:
            local_nodes.add(e["a"])
            local_nodes.add(e["b"])
    cuts = []
    for e in comp_edges:
        if e["in_4d"]:
            continue
        if e["a"] in local_nodes or e["b"] in local_nodes:
            cuts.append(e)
    return cuts, local_nodes


def remove_edges_and_recompute(edges, drop_keys, target=TARGET):
    kept = [e for e in edges if e["key"] not in drop_keys]
    _, _, comp = component_from_target(kept, target)
    return len(comp), kept


def main():
    cfg0 = CASES[0]
    _, _, R0, r0 = read_particles(cfg0["out"] / f"{cfg0['stem']}-dem-particles-1.vtk")
    d = 2.0 * float(np.median(r0))
    rad4 = 4 * d
    mid_ref = 0.5 * (R0[TARGET[0]] + R0[TARGET[1]])

    # pooled thr from all 4 at Uy=0.875
    pooled = []
    frames = {}
    for cfg in CASES:
        hit = find_step(cfg["out"], cfg["stem"], UY_MM)
        assert hit, cfg["tag"]
        step, uy, fy = hit
        fr = load(cfg["out"], cfg["stem"], step)
        intact = fr["ok"] & (fr["br"] == 0)
        pooled.append(np.abs(fr["fn"][intact]))
        frames[cfg["tag"]] = dict(cfg=cfg, step=step, uy=uy, fy=fy, fr=fr)
        print(cfg["tag"], step, uy * 1e3, flush=True)
    thr = float(np.percentile(np.concatenate(pooled), 90))
    print(f"pooled_all_intact_p90={thr:.6g} d={d:.6g}", flush=True)

    results = {}
    for tag in ("strip_05", "strip_15"):
        fr = frames[tag]["fr"]
        edges = build_high_edges(fr, thr, mid_ref, rad4)
        nodes, eids, comp = component_from_target(edges)
        loc = local_edges(comp)
        out = bridge_edges(comp)
        cuts, local_nodes = cut_bridges(comp)
        # how many outside edges needed to shrink? try removing cut bridges
        drop = {e["key"] for e in cuts}
        n_after_cut, _ = remove_edges_and_recompute(edges, drop)
        # also: only local-4d subgraph component size
        _, _, loc_only_comp = component_from_target([e for e in edges if e["in_4d"]])
        # distance stats of outside edges
        dists = [e["dist"] for e in out]
        fns = [e["abs_fn"] for e in out]
        cut_fns = [e["abs_fn"] for e in cuts]
        cut_dists = [e["dist"] for e in cuts]

        results[tag] = dict(
            n_global_high=len(edges),
            n_comp=len(comp),
            n_local_in_comp=len(loc),
            n_outside_in_comp=len(out),
            n_cut_bridges=len(cuts),
            n_comp_after_remove_cuts=n_after_cut,
            n_local4d_only_target_comp=len(loc_only_comp),
            local_nodes=len(local_nodes),
            outside_dist_min=min(dists) if dists else None,
            outside_dist_med=float(np.median(dists)) if dists else None,
            outside_dist_max=max(dists) if dists else None,
            outside_fn_min=min(fns) if fns else None,
            outside_fn_med=float(np.median(fns)) if fns else None,
            cut_fn_min=min(cut_fns) if cut_fns else None,
            cut_fn_med=float(np.median(cut_fns)) if cut_fns else None,
            cut_dist_min=min(cut_dists) if cut_dists else None,
            cut_dist_max=max(cut_dists) if cut_dists else None,
            cuts=cuts,
            outside=out,
            comp=comp,
            edges=edges,
        )
        print(
            tag,
            "comp",
            len(comp),
            "local",
            len(loc),
            "outside",
            len(out),
            "cuts",
            len(cuts),
            "after_cut",
            n_after_cut,
            "local_only",
            len(loc_only_comp),
            flush=True,
        )

    # compare cut bridge keys between strip_05 and strip_15
    cuts05 = {e["key"]: e for e in results["strip_05"]["cuts"]}
    cuts15 = {e["key"]: e for e in results["strip_15"]["cuts"]}
    only15 = sorted(set(cuts15) - set(cuts05))
    only05 = sorted(set(cuts05) - set(cuts15))
    both = sorted(set(cuts05) & set(cuts15))

    # Also: edges in strip_15 target comp but not in strip_05 high-edge set at all
    keys05 = {e["key"] for e in results["strip_05"]["edges"]}
    keys15_comp = {e["key"] for e in results["strip_15"]["comp"]}
    keys05_comp = {e["key"] for e in results["strip_05"]["comp"]}
    in15_comp_not_high05 = sorted(keys15_comp - keys05)  # above thr in 15, below thr or absent matching in 05 high set
    # better: compare |Fn| of same endpoint keys at both
    map05 = {e["key"]: e for e in results["strip_05"]["edges"]}
    map15 = {e["key"]: e for e in results["strip_15"]["edges"]}
    # bridge keys unique to 15 component (outside 4d) that are NOT high in 05
    out15_keys = {e["key"] for e in results["strip_15"]["outside"]}
    out05_keys = {e["key"] for e in results["strip_05"]["outside"]}
    out_only15 = sorted(out15_keys - out05_keys)
    out_only05 = sorted(out05_keys - out15_keys)

    # For cut bridges only in 15: are they just below thr in 05?
    near_miss = []
    fr05 = frames["strip_05"]["fr"]
    # build all intact abs_fn by key for 05
    all05 = {}
    for k in range(fr05["ncell"]):
        if not fr05["ok"][k] or fr05["br"][k] != 0:
            continue
        key = bond_key(int(fr05["ia"][k]), int(fr05["ib"][k]))
        all05[key] = abs(float(fr05["fn"][k]))
    for key in only15:
        e15 = cuts15[key]
        fn05 = all05.get(key)
        near_miss.append(
            dict(
                key=key,
                fn15=e15["abs_fn"],
                fn05=fn05,
                below_thr_05=None if fn05 is None else fn05 < thr,
                gap_to_thr_05=None if fn05 is None else thr - fn05,
                dist=e15["dist"],
                mid=e15["mid"],
            )
        )
    near_miss.sort(key=lambda x: (x["gap_to_thr_05"] is None, x["gap_to_thr_05"] if x["gap_to_thr_05"] is not None else 1e9))

    # progressive removal: how many highest-|Fn| cut bridges needed to disconnect large component?
    # Actually: remove cut bridges one by one (lowest |Fn| first = marginal) and watch component size
    r15 = results["strip_15"]
    ordered_cuts = sorted(r15["cuts"], key=lambda e: e["abs_fn"])  # weakest first
    shrink_curve = []
    drop = set()
    base_edges = r15["edges"]
    for e in ordered_cuts:
        drop.add(e["key"])
        ncomp, _ = remove_edges_and_recompute(base_edges, drop)
        shrink_curve.append((len(drop), e["key"], e["abs_fn"], ncomp))
        if ncomp <= r15["n_local4d_only_target_comp"] + 5:
            break
        if len(drop) >= 30:
            break

    # also try removing just the single lowest-|Fn| cut bridges until collapse
    # report first k where ncomp drops below 200
    k_collapse = None
    for k, key, af, ncomp in shrink_curve:
        if ncomp < 200:
            k_collapse = (k, key, af, ncomp)
            break

    md = []
    md.append("# strip_15 全域高载分量扩展检查")
    md.append("")
    md.append("## 口径")
    md.append("")
    md.append(f"- 共同 Uy = {UY_MM} mm；阈值 = 四组合并完整键 `|Fn|` 的 p90 = **{thr:.6g}**")
    md.append(f"- 目标键 `({TARGET[0]},{TARGET[1]})`；`d={d:.6g}`；局部标签：中点到 mid_ref 距离 ≤ 4d={rad4:.6g}")
    md.append("- 图连通：真实端点 ID；中点距离只用于标记边是否在 4d 内，不代替连接")
    md.append("- 只读现有 VTK；不插值；不把分量边数解释为更强物理传力链")
    md.append("")
    md.append("## 观测：目标连通分量构成")
    md.append("")
    md.append(
        "| case | 全域高载边总数 | 目标全域分量边数 | 分量内 4d 边 | 分量内 4d 外边 | "
        "局部簇切出桥接边 | 去掉全部切出桥后分量 | 仅 4d 子图目标分量 |"
    )
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for tag in ("strip_05", "strip_15"):
        r = results[tag]
        md.append(
            f"| {tag} | {r['n_global_high']} | {r['n_comp']} | {r['n_local_in_comp']} | "
            f"{r['n_outside_in_comp']} | {r['n_cut_bridges']} | {r['n_comp_after_remove_cuts']} | "
            f"{r['n_local4d_only_target_comp']} |"
        )
    md.append("")
    md.append(
        f"**观测**：两例局部 4d 内目标分量接近"
        f"（{results['strip_05']['n_local4d_only_target_comp']} vs "
        f"{results['strip_15']['n_local4d_only_target_comp']}），"
        f"与此前局部统计一致；差异来自分量中 4d 之外的边"
        f"（{results['strip_05']['n_outside_in_comp']} vs {results['strip_15']['n_outside_in_comp']}）。"
    )
    md.append("")
    md.append("## 切出桥接边（连接 4d 局部节点与外部的真实键）")
    md.append("")
    md.append(
        f"- strip_05 切出桥数 = {results['strip_05']['n_cut_bridges']}；"
        f"strip_15 = {results['strip_15']['n_cut_bridges']}"
    )
    md.append(f"- 共有桥接键：{len(both)}；仅 strip_15：{len(only15)}；仅 strip_05：{len(only05)}")
    md.append(
        f"- 去掉 strip_15 全部切出桥后，目标分量边数 → "
        f"{results['strip_15']['n_comp_after_remove_cuts']} "
        f"（接近仅 4d 子图 {results['strip_15']['n_local4d_only_target_comp']}）"
    )
    md.append(
        f"- 去掉 strip_05 全部切出桥后 → {results['strip_05']['n_comp_after_remove_cuts']} "
        f"（仅 4d 子图 {results['strip_05']['n_local4d_only_target_comp']}）"
    )
    md.append("")
    md.append("### 仅 strip_15 拥有的切出桥（相对 strip_05 高载图）")
    md.append("")
    md.append("| pi | pj | |Fn|_15 | |Fn|_05 | 05是否低于阈值 | 距阈值缺口 | dist/d | mid_xyz |")
    md.append("|---:|---:|---:|---:|---|---:|---:|---|")
    for item in near_miss[:40]:
        a, b = item["key"]
        fn05 = item["fn05"]
        md.append(
            f"| {a} | {b} | {item['fn15']:.6g} | "
            f"{'NA' if fn05 is None else f'{fn05:.6g}'} | "
            f"{'NA' if item['below_thr_05'] is None else int(item['below_thr_05'])} | "
            f"{'NA' if item['gap_to_thr_05'] is None else f'{item['gap_to_thr_05']:.4g}'} | "
            f"{item['dist']/d:.3f} | "
            f"({item['mid'][0]:.5f},{item['mid'][1]:.5f},{item['mid'][2]:.5f}) |"
        )
    if len(near_miss) > 40:
        md.append(f"| ... | 其余 {len(near_miss)-40} 条省略 | | | | | | |")
    md.append("")

    # how many of only15 are near-threshold in 05?
    n_near = sum(
        1
        for x in near_miss
        if x["gap_to_thr_05"] is not None and 0 < x["gap_to_thr_05"] <= 0.05 * thr
    )
    n_below = sum(1 for x in near_miss if x["below_thr_05"] is True)
    n_missing = sum(1 for x in near_miss if x["fn05"] is None)

    md.append("### 阈值敏感性（观测）")
    md.append("")
    md.append(
        f"- 仅 strip_15 切出桥中，在 strip_05 仍完整但 `|Fn|<阈值` 的条数：{n_below}；"
        f"其中缺口 ≤5%·阈值 的近门槛条数：{n_near}；05 中未匹配到完整键：{n_missing}"
    )
    md.append("")
    md.append("按 `|Fn|` 从弱到强逐个去掉 strip_15 切出桥后的目标分量规模：")
    md.append("")
    md.append("| 去掉桥数 | 最后去掉键 | |Fn| | 剩余目标分量边数 |")
    md.append("|---:|---|---:|---:|")
    for k, key, af, ncomp in shrink_curve[:20]:
        md.append(f"| {k} | {key[0]}-{key[1]} | {af:.6g} | {ncomp} |")
    if k_collapse:
        md.append("")
        md.append(
            f"**观测**：去掉 {k_collapse[0]} 条最弱切出桥后，分量降至 {k_collapse[3]} "
            f"（首条使分量 <200 的桥 `{k_collapse[1][0]}-{k_collapse[1][1]}`，|Fn|={k_collapse[2]:.6g}）。"
        )
    md.append("")
    md.append("## 判断")
    md.append("")
    # decide
    few_bridges = results["strip_15"]["n_cut_bridges"] <= 20 or (
        k_collapse is not None and k_collapse[0] <= 10
    )
    mostly_near = n_below > 0 and n_near >= max(1, n_below // 3)

    md.append("### 观测摘要")
    md.append("")
    md.append(
        f"- 局部 4d 目标分量：strip_05={results['strip_05']['n_local4d_only_target_comp']}，"
        f"strip_15={results['strip_15']['n_local4d_only_target_comp']}（相近）。"
    )
    md.append(
        f"- 全域目标分量：strip_05={results['strip_05']['n_comp']}，"
        f"strip_15={results['strip_15']['n_comp']}；"
        f"差来自 4d 外边 {results['strip_05']['n_outside_in_comp']} vs "
        f"{results['strip_15']['n_outside_in_comp']}。"
    )
    md.append(
        f"- strip_15 切出桥 {results['strip_15']['n_cut_bridges']} 条；"
        f"全部去掉后分量回到 {results['strip_15']['n_comp_after_remove_cuts']}。"
    )
    md.append("")
    md.append("### 推断")
    md.append("")
    if few_bridges or results["strip_15"]["n_cut_bridges"] < 50:
        md.append(
            "- 更支持「**少数真实端点桥接边**使局部高载簇并入更大全域分量」，"
            "而不是局部 4d 内本身存在大范围额外高载结构。"
        )
    else:
        md.append(
            "- 切出桥数量较多，可能同时存在桥接并网与更广的外部高载连接；"
            "但局部 4d 子图规模仍与 strip_05 接近，故**局部**结构差异仍有限。"
        )
    if mostly_near or n_below > 0:
        md.append(
            "- 部分 strip_15 独有桥接边在 strip_05 中完整但略低于同一阈值，"
            "说明全域分量规模对阈值附近敏感；**不宜**把 2000+ 边分量直接当作更强传力链证据。"
        )
    md.append(
        "- 因此后续论文/机制讨论应优先使用**局部 4d 真实端点图**；"
        "全域分量规模仅作辅助，且需注明连通性阈值敏感性。"
    )
    md.append("")
    md.append("### 未知")
    md.append("")
    md.append("- 这些桥接边是否对应真实接触加载路径：现有 `|Fn|` 无法证明。")
    md.append("- 首断机制仍依赖 Ft、失效模式与判据利用率日志。")
    md.append("")
    md.append("## 收束")
    md.append("")
    md.append(
        "本检查为计划中的最后一项普通 VTK 网络补充。"
        "之后主线转为向软件侧申请失效事件日志（Fn/Ft、失效模式、判据分量/利用率、"
        "断裂 Step/Uy、端点 ID、压板–DEM/FEM 接触对力）。"
    )
    md.append("")

    outp = NOTES / "REPORT_strip15_global_bridge.md"
    outp.write_text("\n".join(md), encoding="utf-8")
    print("WROTE", outp)


if __name__ == "__main__":
    main()
