# -*- coding: utf-8 -*-
"""Cross-case comparability of real high-|Fn| endpoint graphs at common Uy=0.875 mm.

Read-only. Writes only REPORT_endpoint_graph_comparability.md.
"""
from __future__ import annotations

from collections import Counter, defaultdict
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
UY_COMMON_MM = 0.875

CASES = [
    dict(
        tag="strip_05",
        family="strip",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
    ),
    dict(
        tag="strip_15",
        family="strip",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
    ),
    dict(
        tag="xin135_05",
        family="xin135",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
    ),
    dict(
        tag="xin135_15",
        family="xin135",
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
    ok = (ia >= 0) & (ib >= 0) & (ia != ib)
    return ia, ib, ok


def bd_uy(out, stem, step):
    A = np.loadtxt(out / f"z-BD-{stem}.csv", delimiter=",", skiprows=1)
    i = int(np.argmin(np.abs(A[:, 0] - step)))
    return float(A[i, 1]), float(A[i, 2]), float(A[i, 0])


def find_step_for_uy(out, stem, uy_mm, tol_mm=0.02):
    steps = sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))
    A = np.loadtxt(out / f"z-BD-{stem}.csv", delimiter=",", skiprows=1)
    best = None
    best_du = np.inf
    for s in steps:
        uy, fy, _ = bd_uy(out, stem, s)
        du = abs(uy * 1e3 - uy_mm)
        if du < best_du:
            best_du = du
            best = (s, uy, fy)
    if best is None or best_du > tol_mm:
        return None
    return best


def load_frame(out, stem, step):
    A, B, br, fn, ncell = read_bonds(out / f"{stem}-dem-bonds-{step}.vtk")
    P, d, R, r = read_particles(out / f"{stem}-dem-particles-{step}.vtk")
    ia, ib, ok = match_ends(P, A, B)
    return dict(br=br, fn=fn, ncell=ncell, P=P, R=R, r=r, ia=ia, ib=ib, ok=ok)


def find_cell(ia, ib, ok, a, b):
    for k in range(len(ia)):
        if ok[k] and bond_key(ia[k], ib[k]) == (a, b):
            return k
    return None


def connected_components(edges):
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


def graph_stats(edge_list, target=TARGET):
    """edge_list: list of (a,b,abs_fn). Real endpoint graph."""
    ekeys = [(a, b) for a, b, _ in edge_list]
    target_in = any(bond_key(a, b) == target for a, b, _ in edge_list)
    if not ekeys:
        return dict(
            n_edges=0,
            n_nodes=0,
            target_in=0,
            target_comp_n_edges=0,
            adj_i=None,
            adj_j=None,
            max_comp_n_edges=0,
        )
    comp, sizes, adj = connected_components(ekeys)
    max_cid = max(sizes, key=sizes.get)
    max_edges = sum(1 for a, b in ekeys if comp.get(a) == max_cid and comp.get(b) == max_cid)
    if target_in:
        cid = comp[target[0]]
        nodes_in = {n for n, c in comp.items() if c == cid}
        n_comp_e = sum(1 for a, b in ekeys if a in nodes_in and b in nodes_in)
        deg_i = len(adj.get(target[0], ())) - (1 if target[1] in adj.get(target[0], ()) else 0)
        deg_j = len(adj.get(target[1], ())) - (1 if target[0] in adj.get(target[1], ()) else 0)
    else:
        n_comp_e = 0
        deg_i = deg_j = None
    return dict(
        n_edges=len(edge_list),
        n_nodes=len(comp),
        target_in=int(target_in),
        target_comp_n_edges=n_comp_e,
        adj_i=deg_i,
        adj_j=deg_j,
        max_comp_n_edges=max_edges,
    )


def main():
    # diameter + mid_ref from init
    cfg0 = CASES[0]
    _, _, R0, r0 = read_particles(cfg0["out"] / f"{cfg0['stem']}-dem-particles-1.vtk")
    d = 2.0 * float(np.median(r0))
    mid_ref = 0.5 * (R0[TARGET[0]] + R0[TARGET[1]])
    print(f"d={d:.6g} mid_ref={mid_ref}", flush=True)

    frames = {}
    for cfg in CASES:
        hit = find_step_for_uy(cfg["out"], cfg["stem"], UY_COMMON_MM, tol_mm=0.02)
        if hit is None:
            raise RuntimeError(f"{cfg['tag']}: no VTK near Uy={UY_COMMON_MM} mm")
        step, uy, fy = hit
        print(f"load {cfg['tag']} step={step} Uy={uy*1e3:.4f}", flush=True)
        fr = load_frame(cfg["out"], cfg["stem"], step)
        kt = find_cell(fr["ia"], fr["ib"], fr["ok"], TARGET[0], TARGET[1])
        if kt is None or fr["br"][kt] != 0:
            raise RuntimeError(f"{cfg['tag']}: target missing/broken at common Uy")
        abs_t = abs(float(fr["fn"][kt]))
        intact = fr["ok"] & (fr["br"] == 0)
        mids = 0.5 * (fr["R"][fr["ia"]] + fr["R"][fr["ib"]])
        dist = np.linalg.norm(mids - mid_ref, axis=1)
        local4 = intact & (dist <= 4 * d)
        frames[cfg["tag"]] = dict(
            cfg=cfg,
            step=step,
            uy_mm=uy * 1e3,
            fy=fy,
            fr=fr,
            kt=kt,
            abs_t=abs_t,
            intact=intact,
            local4=local4,
            abs_fn_all=np.abs(fr["fn"][intact]),
            abs_fn_4d=np.abs(fr["fn"][local4]),
        )

    # pooled intact |Fn| across 4 cases
    pooled = np.concatenate([frames[t]["abs_fn_all"] for t in frames])
    pooled_4d = np.concatenate([frames[t]["abs_fn_4d"] for t in frames])
    target_abs = {t: frames[t]["abs_t"] for t in frames}
    thr_abs_median_target = float(np.median(list(target_abs.values())))
    thr_abs_mean_target = float(np.mean(list(target_abs.values())))
    thr_pool_p90 = float(np.percentile(pooled, 90))
    thr_pool_p95 = float(np.percentile(pooled, 95))
    thr_pool4_p90 = float(np.percentile(pooled_4d, 90))
    thr_pool4_p95 = float(np.percentile(pooled_4d, 95))

    print(
        f"targets={target_abs}\n"
        f"common_abs median_target={thr_abs_median_target:.6g} mean_target={thr_abs_mean_target:.6g}\n"
        f"pooled_all p90={thr_pool_p90:.6g} p95={thr_pool_p95:.6g} n={len(pooled)}\n"
        f"pooled_4d p90={thr_pool4_p90:.6g} p95={thr_pool4_p95:.6g} n={len(pooled_4d)}",
        flush=True,
    )

    # threshold catalog
    # class1: common absolute (same number for all cases)
    # class2: pooled percentile (same absolute from pooled)
    # class3: target-relative (per case)
    thr_defs = [
        ("common_abs_median_of_4_targets", "common_absolute", None, thr_abs_median_target),
        ("common_abs_mean_of_4_targets", "common_absolute", None, thr_abs_mean_target),
        ("pooled_all_intact_p90", "pooled_percentile", None, thr_pool_p90),
        ("pooled_all_intact_p95", "pooled_percentile", None, thr_pool_p95),
        ("pooled_4d_intact_p90", "pooled_percentile", None, thr_pool4_p90),
        ("pooled_4d_intact_p95", "pooled_percentile", None, thr_pool4_p95),
        ("target_rel_1p0", "target_relative", 1.0, None),
        ("target_rel_0p8", "target_relative", 0.8, None),
    ]

    rows = []
    for tag, fd in frames.items():
        fr = fd["fr"]
        for thr_name, thr_class, rel, abs_thr in thr_defs:
            if thr_class == "target_relative":
                thr = rel * fd["abs_t"]
            else:
                thr = abs_thr

            def collect(mask):
                edges = []
                for k in np.where(mask)[0]:
                    af = abs(float(fr["fn"][k]))
                    if af < thr:
                        continue
                    a, b = int(fr["ia"][k]), int(fr["ib"][k])
                    edges.append((a, b, af))
                return edges

            # global: all intact
            g_glob = graph_stats(collect(fd["intact"]))
            # local 4d: spatial filter by mid_ref distance, connectivity still real endpoints
            g_loc = graph_stats(collect(fd["local4"]))
            for scope, g in (("global_intact", g_glob), ("local_4d_midref", g_loc)):
                rows.append(
                    dict(
                        tag=tag,
                        family=fd["cfg"]["family"],
                        uy_mm=fd["uy_mm"],
                        vtk_step=fd["step"],
                        target_abs_fn=fd["abs_t"],
                        thr_name=thr_name,
                        thr_class=thr_class,
                        thr_value=thr,
                        scope=scope,
                        **g,
                    )
                )

    # fabric methodology from code audit (no recompute required beyond stating)
    fabric_note = {
        "direction_source": (
            "local_fabric_tensor.csv 中键方向来自该 VTK 帧粒子参考坐标 "
            "R = current_points - displacement（即 ref 构型），"
            "不是当前变形后坐标 P。目标键对照方向 target_dir_* 来自 init 帧 R0。"
        ),
        "formula": "F_ij = (1/N) sum_{b=1..N} n_i^{(b)} n_j^{(b)}，n 为单位方向",
        "normalization": "λ_k_norm = λ_k / tr(F)；对单位 n 有 tr(F)=1，故 λ_norm = λ",
        "beta": "beta = sqrt(1.5 * sum_k (λ_k_norm - 1/3)^2)",
        "undirected": (
            "外积 n⊗n = (-n)⊗(-n)，故 F 对 n↔-n 自然不变；"
            "代码未显式折叠符号，但数学上已等价处理无向键轴。"
        ),
    }

    # build markdown
    def fmt_row(r):
        return (
            f"| {r['tag']} | {r['thr_name']} | {r['thr_value']:.4g} | {r['scope']} | "
            f"{r['target_in']} | {r['target_comp_n_edges']} | "
            f"({r['adj_i']},{r['adj_j']}) | {r['max_comp_n_edges']} | {r['n_edges']} |"
        )

    md = []
    md.append("# 真实高法向力端点图跨算例口径复核")
    md.append("")
    md.append("## 口径与限制")
    md.append("")
    md.append(f"- 目标键：`({TARGET[0]},{TARGET[1]})`")
    md.append(f"- 共同位移：Uy = {UY_COMMON_MM} mm（按 BD 实际 Uy 选 VTK，容差 0.02 mm；**不插值**）")
    md.append(f"- `d=2r={d:.6g}` m；局部范围：键中点到 **init mid_ref** 距离 ≤ 4d")
    md.append("- **空间筛选**用中点距离；**图连通**只用真实 bond 端点粒子 ID，中点距离不代替键连接")
    md.append("- 仅完整键 `broken==0`；`|Fn|` ≠ 失效模式 / 压板接触力")
    md.append("- 本报告只追加本文件；未改输入、未重算")
    md.append("")
    md.append("### 各算例共同 Uy 帧（观测）")
    md.append("")
    md.append("| case | vtk_step | Uy_mm | Fy | target_|Fn| |")
    md.append("|---|---:|---:|---:|---:|")
    for tag, fd in frames.items():
        md.append(
            f"| {tag} | {fd['step']} | {fd['uy_mm']:.4f} | {fd['fy']:.4g} | {fd['abs_t']:.6g} |"
        )
    md.append("")
    md.append("## 任务一：阈值定义（观测）")
    md.append("")
    md.append("### 1. 全域共同绝对阈值")
    md.append("")
    md.append(
        f"- `common_abs_median_of_4_targets` = median(四组目标 `|Fn|`) = **{thr_abs_median_target:.6g}**"
    )
    md.append(
        f"- `common_abs_mean_of_4_targets` = mean(四组目标 `|Fn|`) = **{thr_abs_mean_target:.6g}**"
    )
    md.append("")
    md.append("说明：这是跨组可直接比的**同一绝对力阈值**；不是物理本征临界值。")
    md.append("")
    md.append("### 2. 四组合并 pooled percentile 阈值")
    md.append("")
    md.append(
        f"- 合并对象：四组在 Uy={UY_COMMON_MM} mm 的全部完整键 `|Fn|`，N={len(pooled)}"
    )
    md.append(f"- `pooled_all_intact_p90` = **{thr_pool_p90:.6g}**")
    md.append(f"- `pooled_all_intact_p95` = **{thr_pool_p95:.6g}**")
    md.append(
        f"- 另给局部池（四组 4d 完整键合并，N={len(pooled_4d)}）："
        f"p90=**{thr_pool4_p90:.6g}**，p95=**{thr_pool4_p95:.6g}**"
    )
    md.append("")
    md.append("### 3. 各组 target-relative（原口径复核）")
    md.append("")
    md.append("| case | target_|Fn| | 1.0·target | 0.8·target |")
    md.append("|---|---:|---:|---:|")
    for tag, fd in frames.items():
        md.append(
            f"| {tag} | {fd['abs_t']:.6g} | {fd['abs_t']:.6g} | {0.8*fd['abs_t']:.6g} |"
        )
    md.append("")
    md.append(
        "**观测**：target-relative 阈值随各组目标 `|Fn|` 变化，"
        "因此此前 strip（分量 289–321）与 xin135（12）的 `ge_0p8` 规模**不可直接比**。"
    )
    md.append("")

    md.append("## 任务二：全域 vs 局部 4d 端点图（观测）")
    md.append("")
    md.append(
        "| case | thr | thr_value | scope | target_in | target_comp_edges | hi_adj(i,j) | max_comp_edges | n_edges |"
    )
    md.append("|---|---|---:|---|---:|---:|---|---:|---:|")
    # order for readability
    order_thr = [t[0] for t in thr_defs]
    for thr_name in order_thr:
        for scope in ("global_intact", "local_4d_midref"):
            for tag in [c["tag"] for c in CASES]:
                r = next(
                    x
                    for x in rows
                    if x["tag"] == tag and x["thr_name"] == thr_name and x["scope"] == scope
                )
                md.append(fmt_row(r))
        md.append("")

    # focused comparison tables
    md.append("### 共同绝对阈值下 strip vs xin135（局部 4d）")
    md.append("")
    md.append("| thr | strip_05 comp/in/adj | strip_15 | xin135_05 | xin135_15 |")
    md.append("|---|---|---|---|---|")
    for thr_name in (
        "common_abs_median_of_4_targets",
        "common_abs_mean_of_4_targets",
        "pooled_all_intact_p90",
        "pooled_all_intact_p95",
        "pooled_4d_intact_p90",
        "pooled_4d_intact_p95",
    ):
        cells = []
        for tag in [c["tag"] for c in CASES]:
            r = next(
                x
                for x in rows
                if x["tag"] == tag and x["thr_name"] == thr_name and x["scope"] == "local_4d_midref"
            )
            cells.append(
                f"in={r['target_in']} e={r['target_comp_n_edges']} "
                f"adj=({r['adj_i']},{r['adj_j']}) max={r['max_comp_n_edges']}"
            )
        md.append(f"| {thr_name} | " + " | ".join(cells) + " |")
    md.append("")
    md.append("### target-relative 复核（局部 4d）")
    md.append("")
    md.append("| case | thr | thr_value | in | comp_e | adj | max_e |")
    md.append("|---|---|---:|---:|---:|---|---:|")
    for thr_name in ("target_rel_1p0", "target_rel_0p8"):
        for tag in [c["tag"] for c in CASES]:
            r = next(
                x
                for x in rows
                if x["tag"] == tag and x["thr_name"] == thr_name and x["scope"] == "local_4d_midref"
            )
            md.append(
                f"| {tag} | {thr_name} | {r['thr_value']:.4g} | {r['target_in']} | "
                f"{r['target_comp_n_edges']} | ({r['adj_i']},{r['adj_j']}) | {r['max_comp_n_edges']} |"
            )
    md.append("")

    # inference from numbers
    # pick pooled_all_p90 local for strip vs xin comparison
    def get(tag, thr, scope="local_4d_midref"):
        return next(x for x in rows if x["tag"] == tag and x["thr_name"] == thr and x["scope"] == scope)

    s05 = get("strip_05", "pooled_all_intact_p90")
    x05 = get("xin135_05", "pooled_all_intact_p90")
    s05a = get("strip_05", "common_abs_median_of_4_targets")
    x05a = get("xin135_05", "common_abs_median_of_4_targets")
    s05t = get("strip_05", "target_rel_0p8")
    x05t = get("xin135_05", "target_rel_0p8")

    md.append("## 跨组可比性结论")
    md.append("")
    md.append("### 观测")
    md.append("")
    md.append(
        f"- 共同 Uy={UY_COMMON_MM} mm 下四组目标 `|Fn|`："
        f"strip≈{frames['strip_05']['abs_t']:.4g}/{frames['strip_15']['abs_t']:.4g}，"
        f"xin135≈{frames['xin135_05']['abs_t']:.4g}/{frames['xin135_15']['abs_t']:.4g} "
        f"（xin135 目标力显著低于 strip）。"
    )
    md.append(
        f"- `target_rel_0p8` 局部 4d：strip_05 分量边数={s05t['target_comp_n_edges']}，"
        f"xin135_05={x05t['target_comp_n_edges']} —— 与先前末断前口径同类不可比膨胀。"
    )
    md.append(
        f"- `common_abs_median_of_4_targets`（{thr_abs_median_target:.4g}）局部 4d："
        f"strip_05 in={s05a['target_in']} comp_e={s05a['target_comp_n_edges']}；"
        f"xin135_05 in={x05a['target_in']} comp_e={x05a['target_comp_n_edges']}。"
    )
    md.append(
        f"- `pooled_all_intact_p90`（{thr_pool_p90:.4g}）局部 4d："
        f"strip_05 in={s05['target_in']} comp_e={s05['target_comp_n_edges']} "
        f"adj=({s05['adj_i']},{s05['adj_j']})；"
        f"xin135_05 in={x05['target_in']} comp_e={x05['target_comp_n_edges']} "
        f"adj=({x05['adj_i']},{x05['adj_j']})。"
    )
    md.append("")
    md.append("### 推断")
    md.append("")
    md.append(
        "- 先前 strip `ge_0p8` 远大于 xin135，主因是 **阈值随目标 `|Fn|` 缩放**："
        "共同 Uy 时 xin135 目标 `|Fn|` 更低 → 0.8·target 更严 → 入选边更少。"
    )
    md.append(
        "- 在**同一绝对/pooled 分位阈值**下，才可比较连通分量规模；"
        "若此时 strip/xin135 分量接近或关系反转，则原“strip 力链远更大”不能直接外推为结构差异。"
    )
    md.append(
        "- 即便共同阈值下目标入图且有端点邻接，仍只说明 `|Fn|` 端点连通，"
        "不能证明接触传力路径或拉伸/剪切失效。"
    )
    md.append("")
    md.append("### 未知 / 数据缺口")
    md.append("")
    md.append(
        "- strip 首断在 Uy=1.0 mm，共同比较停在 0.875 mm；"
        "xin135 末断前 1.0 mm 不在本共同口径内，**不得**与 strip 的 0.875 mm 图混比作“同等断前”。"
    )
    md.append("- 无 Ft、失效标志、压板接触力；本复核不补齐。")
    md.append("")

    md.append("## 任务三：fabric 口径复核（观测）")
    md.append("")
    md.append(f"- **方向来源**：{fabric_note['direction_source']}")
    md.append(f"- **公式**：`{fabric_note['formula']}`")
    md.append(f"- **特征值归一化**：{fabric_note['normalization']}")
    md.append(f"- **beta**：`{fabric_note['beta']}`")
    md.append(f"- **无向键轴**：{fabric_note['undirected']}")
    md.append("")
    md.append(
        "**观测**：`local_fabric_tensor.csv` 使用的是参考构型键方向（R=P−disp），"
        "不是当前构型方向；`target_dir_*` 列为 init 参考方向对照，不参与 F 的求和。"
    )
    md.append("")
    md.append(
        "**推断**：在位移尚小的预断阶段，ref 与 current 方向差异通常有限，"
        "但严格说该表未给出 current-orientation fabric；若需变形后织构，要用当前坐标重算（现有报告未做）。"
    )
    md.append("")
    md.append("## 输出")
    md.append("")
    md.append("- 本文件：`REPORT_endpoint_graph_comparability.md`")
    md.append("- 未新增 CSV/图（按任务“仅追加新报告”）")
    md.append("")

    outp = NOTES / "REPORT_endpoint_graph_comparability.md"
    outp.write_text("\n".join(md), encoding="utf-8")
    print("WROTE", outp)

    # print quick comparable summary
    print("\n=== local_4d comparable thresholds ===")
    for thr_name in (
        "common_abs_median_of_4_targets",
        "pooled_all_intact_p90",
        "pooled_4d_intact_p90",
        "target_rel_0p8",
        "target_rel_1p0",
    ):
        print(thr_name)
        for tag in [c["tag"] for c in CASES]:
            r = get(tag, thr_name)
            print(
                f"  {tag}: thr={r['thr_value']:.4g} in={r['target_in']} "
                f"comp={r['target_comp_n_edges']} adj=({r['adj_i']},{r['adj_j']}) "
                f"max={r['max_comp_n_edges']}"
            )


if __name__ == "__main__":
    main()
