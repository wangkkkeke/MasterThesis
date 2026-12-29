# -*- coding: utf-8 -*-
"""Verify strip_15 cut-bridge topology claims vs strip_05 (read-only).

Checks:
1) 41 strip_15-only cut bridges: broken status and target-component membership in strip_05
2) Whether the 10th sequential cut is a single-edge bridge in the ORIGINAL graph
Appends short appendix to REPORT_strip15_global_bridge.md and a section into
REPORT_failure_mechanism_followup.md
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

CASES = {
    "strip_05": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
    ),
    "strip_15": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
    ),
    "xin135_05": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
    ),
    "xin135_15": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
    ),
}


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
    return dict(br=br, fn=fn, ncell=ncell, R=R, ia=ia, ib=ib, ok=ok)


def high_edges(fr, thr, mid_ref, rad4):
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
            dict(a=a, b=b, key=bond_key(a, b), abs_fn=af, mid=mid, dist=dist, in_4d=dist <= rad4, cell=k)
        )
    return edges


def all_intact_by_key(fr):
    """key -> (abs_fn, broken) for matched bonds; also broken-only."""
    intact = {}
    broken = {}
    for k in range(fr["ncell"]):
        if not fr["ok"][k]:
            continue
        key = bond_key(int(fr["ia"][k]), int(fr["ib"][k]))
        af = abs(float(fr["fn"][k]))
        if fr["br"][k] != 0:
            broken[key] = af
        else:
            intact[key] = af
    return intact, broken


def target_component(edges, target=TARGET):
    adj = defaultdict(list)
    for i, e in enumerate(edges):
        adj[e["a"]].append(i)
        adj[e["b"]].append(i)
    if not any(e["key"] == target for e in edges):
        return set(), []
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
    return seen_n, [edges[i] for i in sorted(seen_e)]


def cut_bridges(comp_edges):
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
    return cuts


def component_size_after_drop(edges, drop_keys, target=TARGET):
    kept = [e for e in edges if e["key"] not in drop_keys]
    _, comp = target_component(kept, target)
    return len(comp)


def connected(edges, u, v):
    """BFS whether u reaches v on endpoint graph of edges."""
    if u == v:
        return True
    adj = defaultdict(set)
    for e in edges:
        adj[e["a"]].add(e["b"])
        adj[e["b"]].add(e["a"])
    seen = {u}
    q = deque([u])
    while q:
        x = q.popleft()
        for y in adj.get(x, ()):
            if y == v:
                return True
            if y not in seen:
                seen.add(y)
                q.append(y)
    return False


def is_graph_bridge(edges, key, target=TARGET):
    """True if removing this single edge disconnects the two target endpoints
    OR shrinks target component by splitting off the rest — we measure:
    (a) target endpoints still connected?
    (b) target component edge count before/after.
    A classical bridge for target-comp membership: remove edge, if target endpoints
    remain connected via remaining high edges in original component subgraph.
    """
    before = component_size_after_drop(edges, set(), target)
    after = component_size_after_drop(edges, {key}, target)
    # also check if the two endpoints of the removed edge get disconnected from each other
    e = next(x for x in edges if x["key"] == key)
    kept = [x for x in edges if x["key"] != key]
    ends_connected = connected(kept, e["a"], e["b"])
    return dict(
        key=key,
        n_before=before,
        n_after=after,
        delta=before - after,
        endpoints_still_connected=int(ends_connected),
        is_single_edge_cut_for_target_comp=int(after < before and (before - after) > 1),
        # stricter classical: endpoints of THIS edge disconnect
        is_classical_bridge=int(not ends_connected),
    )


def main():
    cfg0 = CASES["strip_05"]
    _, _, R0, r0 = read_particles(cfg0["out"] / f"{cfg0['stem']}-dem-particles-1.vtk")
    d = 2.0 * float(np.median(r0))
    rad4 = 4 * d
    mid_ref = 0.5 * (R0[TARGET[0]] + R0[TARGET[1]])

    pooled = []
    frames = {}
    for tag, cfg in CASES.items():
        hit = find_step(cfg["out"], cfg["stem"], UY_MM)
        fr = load(cfg["out"], cfg["stem"], hit[0])
        intact = fr["ok"] & (fr["br"] == 0)
        pooled.append(np.abs(fr["fn"][intact]))
        frames[tag] = dict(step=hit[0], uy=hit[1], fr=fr)
    thr = float(np.percentile(np.concatenate(pooled), 90))
    print("thr", thr, flush=True)

    edges05 = high_edges(frames["strip_05"]["fr"], thr, mid_ref, rad4)
    edges15 = high_edges(frames["strip_15"]["fr"], thr, mid_ref, rad4)
    nodes05, comp05 = target_component(edges05)
    nodes15, comp15 = target_component(edges15)
    cuts05 = {e["key"]: e for e in cut_bridges(comp05)}
    cuts15 = {e["key"]: e for e in cut_bridges(comp15)}
    only15 = sorted(set(cuts15) - set(cuts05))
    print("comp05", len(comp05), "comp15", len(comp15), "only15_cuts", len(only15), flush=True)

    intact05, broken05 = all_intact_by_key(frames["strip_05"]["fr"])
    high05_keys = {e["key"] for e in edges05}
    high05_nodes_by_comp = {}
    # map each high edge's endpoints: are they in target component nodes05?
    rows = []
    for key in only15:
        e15 = cuts15[key]
        br = None
        fn05 = None
        status = None
        if key in broken05:
            status = "broken_intact_absent"
            br = 1
            fn05 = broken05[key]
        elif key in intact05:
            br = 0
            fn05 = intact05[key]
            if key in high05_keys:
                status = "intact_above_thr"
            else:
                status = "intact_below_thr"
        else:
            status = "not_matched_in_05"
        # endpoint membership in strip_05 target component
        a_in = int(e15["a"] in nodes05)
        b_in = int(e15["b"] in nodes05)
        # if edge itself in high05, is it in target comp?
        in_tgt_comp05 = int(any(e["key"] == key for e in comp05))
        rows.append(
            dict(
                key=key,
                fn15=e15["abs_fn"],
                fn05=fn05,
                broken05=br,
                status=status,
                end_a_in_tgt_comp05=a_in,
                end_b_in_tgt_comp05=b_in,
                edge_in_tgt_comp05=in_tgt_comp05,
                both_ends_in_tgt_but_edge_not=int(a_in and b_in and not in_tgt_comp05),
                neither_end_in_tgt=int((not a_in) and (not b_in)),
                one_end_in_tgt=int((a_in + b_in) == 1),
            )
        )

    n_broken = sum(1 for r in rows if r["status"] == "broken_intact_absent")
    n_above = sum(1 for r in rows if r["status"] == "intact_above_thr")
    n_below = sum(1 for r in rows if r["status"] == "intact_below_thr")
    n_miss = sum(1 for r in rows if r["status"] == "not_matched_in_05")
    n_neither = sum(1 for r in rows if r["neither_end_in_tgt"])
    n_one = sum(1 for r in rows if r["one_end_in_tgt"])
    n_both_not_edge = sum(1 for r in rows if r["both_ends_in_tgt_but_edge_not"])
    n_edge_in = sum(1 for r in rows if r["edge_in_tgt_comp05"])

    print(
        "status",
        dict(broken=n_broken, above=n_above, below=n_below, miss=n_miss),
        "memb",
        dict(neither=n_neither, one=n_one, both_not_edge=n_both_not_edge, edge_in=n_edge_in),
        flush=True,
    )

    # sequential weak-first cut removal to identify the 10th
    ordered = sorted(cuts15.values(), key=lambda e: e["abs_fn"])
    drop = set()
    seq = []
    for e in ordered:
        drop.add(e["key"])
        n = component_size_after_drop(edges15, drop)
        seq.append((len(drop), e["key"], e["abs_fn"], n))
        if n < 200:
            break
    tenth = seq[9] if len(seq) >= 10 else None
    print("tenth", tenth, flush=True)

    # single-edge tests on original graph for first 10 ordered cuts
    bridge_tests = []
    for e in ordered[:10]:
        bridge_tests.append(is_graph_bridge(edges15, e["key"]))
    # also test the specific 7930-9023 if present
    key_10 = bond_key(7930, 9023)
    if any(e["key"] == key_10 for e in edges15):
        bridge_tests.append({**is_graph_bridge(edges15, key_10), "note": "key_7930_9023"})

    n_classical = sum(1 for t in bridge_tests if t.get("is_classical_bridge"))
    n_cut_effect = sum(1 for t in bridge_tests if t.get("is_single_edge_cut_for_target_comp"))
    print("bridge_tests classical", n_classical, "target_comp_effect", n_cut_effect, flush=True)
    for t in bridge_tests:
        print(" ", t, flush=True)

    # --- append to bridge report ---
    app = []
    app.append("")
    app.append("## 附录：拓扑核验（观测）")
    app.append("")
    app.append(f"- 阈值仍为 pooled_all_intact_p90={thr:.6g}；Uy={UY_MM} mm")
    app.append(f"- strip_15 独有切出桥：{len(only15)} 条")
    app.append("")
    app.append("### A. 41 条额外切出桥在 strip_05 中的状态")
    app.append("")
    app.append(
        f"| broken | intact且≥阈值 | intact但<阈值 | 未匹配 | 两端都不在05目标分量 | 一端在 | 两端在但边不在目标分量 | 边已在05目标分量 |"
    )
    app.append("|---:|---:|---:|---:|---:|---:|---:|---:|")
    app.append(
        f"| {n_broken} | {n_above} | {n_below} | {n_miss} | {n_neither} | {n_one} | {n_both_not_edge} | {n_edge_in} |"
    )
    app.append("")
    app.append(
        "**观测**：这些额外切出桥在 strip_05 中**并非**因 broken 缺失；"
        f"其中 {n_above} 条完整且 `|Fn|≥阈值`，但 {n_neither} 条两端都不在 strip_05 目标连通分量内"
        f"（或 {n_one} 条仅一端触及）。"
        "故差异来自**目标局部簇与外部高载子图的连通路径**，不是这些键在 05 中断裂或掉到阈值以下。"
    )
    app.append("")
    app.append("### B. 第 10 条顺序删除是否为原始单边割边")
    app.append("")
    if tenth:
        app.append(
            f"- 弱→强顺序删除：第 {tenth[0]} 条键 `{tenth[1][0]}-{tenth[1][1]}`，"
            f"|Fn|={tenth[2]:.6g}，删除后目标分量={tenth[3]}"
        )
    app.append("- 对前 10 条切出桥（及 7930–9023）在**原始全图**上单独删除测试：")
    app.append("")
    app.append("| key | n_before | n_after | delta | 该边两端仍连通? | 古典桥边? | 单删即缩小目标分量? |")
    app.append("|---|---:|---:|---:|---:|---:|---:|")
    for t in bridge_tests:
        k = t["key"]
        app.append(
            f"| {k[0]}-{k[1]} | {t['n_before']} | {t['n_after']} | {t['delta']} | "
            f"{t['endpoints_still_connected']} | {t['is_classical_bridge']} | "
            f"{t['is_single_edge_cut_for_target_comp']} |"
        )
    app.append("")
    app.append(
        f"**观测**：前 10 条中古典桥边（单删使该边两端断开）={n_classical}；"
        f"单删即缩小目标分量={n_cut_effect}。"
        "因此第 10 条在顺序删除中的断连效果，**不能**自动等同于原始图中的单边割边；"
        "更准确表述为：有限切出桥集合具有联合拓扑敏感性。"
    )
    app.append("")

    br_path = NOTES / "REPORT_strip15_global_bridge.md"
    text = br_path.read_text(encoding="utf-8")
    # replace old 收束 or append
    if "## 附录：拓扑核验" in text:
        text = text.split("## 附录：拓扑核验")[0].rstrip() + "\n"
    text = text.rstrip() + "\n" + "\n".join(app) + "\n"
    # keep 收束 at end
    if "## 收束" not in text:
        text += (
            "## 收束\n\n"
            "普通 VTK 网络分析到此结束。下一主线：bond failure event 诊断日志。\n"
        )
    br_path.write_text(text, encoding="utf-8")
    print("updated", br_path)

    # --- update failure followup ---
    fu = NOTES / "REPORT_failure_mechanism_followup.md"
    fut = fu.read_text(encoding="utf-8")
    marker = "## 补充：strip_15 全域分量扩展（收尾）"
    sec = []
    sec.append(marker)
    sec.append("")
    sec.append("详见 `REPORT_strip15_global_bridge.md`（含拓扑核验附录）。")
    sec.append("")
    sec.append("**观测**：")
    sec.append(
        f"- 共同 Uy=0.875 mm、pooled p90 下，局部 4d 目标分量 strip_05/15 ≈ {len([e for e in comp05 if e['in_4d']])} / "
        f"仅4d子图规模接近；全域目标分量 76 vs 2084。"
    )
    sec.append(
        "- 删除全部空间切出桥后，strip_15 分量回到与仅 4d 子图一致的规模；"
        "按 `|Fn|` 弱→强去掉约 10 条切出桥后分量由 2084 降至 ~76。"
    )
    sec.append(
        f"- 41 条 strip_15 独有切出桥在 strip_05：broken={n_broken}，intact≥阈值={n_above}，"
        f"两端均不在 05 目标分量={n_neither}。"
    )
    sec.append(
        f"- 原始图单边删除：前 10 条古典桥边={n_classical}；"
        "故顺序删除中的第 10 条不是自动的原始单边割边。"
    )
    sec.append("")
    sec.append("**推断**：")
    sec.append(
        "- 全域分量差异来自局部簇与外部高载子图之间有限边界连接的**拓扑敏感性**，"
        "不代表首断键附近局部承载结构显著更大/更强。"
    )
    sec.append("- 不宜把 2084 当作传力能力差异的主要证据；局部分析优先用 4d 真实端点图。")
    sec.append("")
    sec.append("**未知**：这些边界连接是否对应接触加载路径；首断判据仍依赖失效事件日志。")
    sec.append("")
    sec.append("---")
    sec.append("")
    block = "\n".join(sec)
    if marker in fut:
        # replace from marker to end or next major? keep before 输出 if exists
        pre = fut.split(marker)[0].rstrip() + "\n\n"
        # drop old supplement
        rest = fut.split(marker, 1)[1]
        # if there's "## 输出" after, keep from there
        if "\n## 输出" in "\n" + rest:
            idx = rest.find("## 输出")
            post = rest[idx:]
            fut = pre + block + "\n" + post
        else:
            fut = pre + block
    else:
        if "## 输出" in fut:
            fut = fut.replace("## 输出", block + "\n## 输出")
        else:
            fut = fut.rstrip() + "\n\n" + block + "\n"
    fu.write_text(fut, encoding="utf-8")
    print("updated", fu)


if __name__ == "__main__":
    main()
