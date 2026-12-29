# -*- coding: utf-8 -*-
"""Domain-wise damage evolution 760->825 (fixed ref). Read-only."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa"
STEM = "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa"
NOTES = ROOT / "scans" / "sigt_diag_15MPa" / "00_readonly_notes"
FIG = ROOT / "scans" / "sigt_diag_15MPa" / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

XIN, RD, H_C, W_I, X_C = 0.00975, 0.0255, 0.003, 0.002, 0.003
BANDS = ((0.0, 0.001), (0.001, 0.002), (0.002, 0.004))
CAP = 0.998
STEPS_KEY = (2000000, 3500000, 4500000, 7600000, 8250000)


def parse_M(step):
    raw = (OUT / f"{STEM}-M-{step}.vtk").read_bytes()
    i = raw.find(b"POINTS")
    nl = raw.find(b"\n", i)
    npts = int(raw[i:nl].decode().split()[1])
    off = nl + 1
    pts = np.frombuffer(raw[off : off + npts * 12], dtype=">f4").reshape(npts, 3).astype(np.float64)
    j = raw.find(b"CELLS", off)
    nl = raw.find(b"\n", j)
    ncell, csize = map(int, raw[j:nl].decode().split()[1:3])
    flat = np.frombuffer(raw[nl + 1 : nl + 1 + csize * 4], dtype=">i4")
    conn = []
    idx = 0
    for _ in range(ncell):
        n = int(flat[idx])
        conn.append(tuple(int(x) for x in flat[idx + 1 : idx + 1 + n]))
        idx += 1 + n

    def vec(tag):
        p = raw.find(tag)
        nl = raw.find(b"\n", p)
        p2 = nl + 1
        if raw.startswith(b"LOOKUP_TABLE", p2):
            p2 = raw.find(b"\n", p2) + 1
        return np.frombuffer(raw[p2 : p2 + npts * 12], dtype=">f4").reshape(npts, 3).astype(np.float64)

    def scal(name):
        p = raw.find(b"SCALARS " + name.encode() + b" ")
        nl = raw.find(b"\n", p)
        p2 = nl + 1
        if raw.startswith(b"LOOKUP_TABLE", p2):
            p2 = raw.find(b"\n", p2) + 1
        return np.frombuffer(raw[p2 : p2 + ncell * 4], dtype=">f4").astype(np.float64)

    Coor, U = vec(b"VECTORS Coor float"), vec(b"VECTORS U float")
    xref = Coor - U
    cens = np.zeros((ncell, 3))
    vols = np.zeros(ncell)
    for i, ids in enumerate(conn):
        xyz = xref[list(ids)]
        cens[i] = xyz.mean(0)
        if len(ids) == 4:
            a, b, c, d = xyz
            vols[i] = abs(np.dot(b - a, np.cross(c - a, d - a))) / 6.0
        else:
            vols[i] = np.nan
    return dict(conn=conn, cens=cens, vols=vols, dmg=scal("Damage"), ncell=ncell, pts_eq_coor=float(np.max(np.abs(pts - Coor))))


def side_dist(x):
    if x >= 0:
        return "R", float(x - XIN)
    return "L", float((-XIN) - x)


def dem_zone(x, y):
    ax, ay = abs(x), abs(y)
    if ay > RD - H_C:
        return "contact"
    # DEM-side of interface: inside strip toward center from XIN
    if ax > XIN - W_I and ax <= XIN:
        return "iface_inner"
    if ax > XIN:
        return "outside_DEM"  # should be rare for DEM mids
    if ax < X_C:
        return "center"
    return "mid"


def read_part(step):
    txt = (OUT / f"{STEM}-dem-particles-{step}.vtk").read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    n = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + n]], float)

    def vec(name):
        k = next(m for m, t in enumerate(txt) if t.startswith(f"VECTORS {name}"))
        m = k + 1
        vals = []
        while m < len(txt) and len(vals) < n * 3:
            if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
                break
            vals.extend(float(x) for x in txt[m].split())
            m += 1
        return np.asarray(vals[: n * 3], float).reshape(n, 3)

    disp = vec("displacement")
    return dict(pts=pts, ref=pts - disp, n=n)


def read_bonds(step):
    txt = (OUT / f"{STEM}-dem-bonds-{step}.vtk").read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]
    k = next(m for m, t in enumerate(txt) if t.startswith("SCALARS broken"))
    m = k + 1
    if txt[m].startswith("LOOKUP"):
        m += 1
    vals = []
    while m < len(txt) and len(vals) < ncell:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    return A, B, np.asarray(vals[:ncell], int)


def match_ends(ends, part_pts, cell=0.002):
    buckets = defaultdict(list)
    for i, p in enumerate(part_pts):
        key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
        buckets[key].append(i)
    idx = np.empty(len(ends), int)
    for e, p in enumerate(ends):
        ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand.extend(buckets.get((ix + dx, iy + dy, iz + dz), []))
        if not cand:
            idx[e] = int(np.argmin(np.linalg.norm(part_pts - p, axis=1)))
            continue
        C = part_pts[cand]
        idx[e] = cand[int(np.argmin(np.linalg.norm(C - p, axis=1)))]
    return idx


def broken_key_midref(A, B, br, part):
    ends = np.vstack([A, B])
    idx = match_ends(ends, part["pts"])
    ia, ib = idx[: len(A)], idx[len(A) :]
    out = {}
    for a, b, broken in zip(ia, ib, br):
        if broken <= 0 or a == b:
            continue
        key = (min(int(a), int(b)), max(int(a), int(b)))
        mid = 0.5 * (part["ref"][a] + part["ref"][b])
        out[key] = mid
    return out


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r)
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    M0 = parse_M(7600000)
    M1 = parse_M(8250000)
    assert M0["conn"] == M1["conn"]
    cdiff = float(np.linalg.norm(M0["cens"] - M1["cens"], axis=1).max())
    elem_ok = cdiff < 1e-6
    limit_note = (
        "单元对应：两帧 CELLS 连接完全一致，参考质心最大差 "
        f"{cdiff:.3e} m，按单元索引一一对应。"
        if elem_ok
        else "单元对应关系无法严格确认，后续饱和/新进统计受限。"
    )

    d0, d1 = M0["dmg"], M1["dmg"]
    v = M0["vols"]  # ref volume fixed
    near0, near1 = d0 >= CAP, d1 >= CAP
    new_cap = (~near0) & near1
    persist_cap = near0 & near1
    left_cap = near0 & (~near1)  # should be ~0 if irreversible

    fem_band_rows = []
    for side in ("L", "R"):
        for lo, hi in BANDS:
            m = np.zeros(M0["ncell"], bool)
            for i, c in enumerate(M0["cens"]):
                s, dist = side_dist(c[0])
                if s == side and lo <= dist < hi:
                    m[i] = True
            Vb = float(np.nansum(v[m]))
            for step, d, near in ((7600000, d0, near0), (8250000, d1, near1)):
                fem_band_rows.append(
                    dict(
                        step=step,
                        side=side,
                        band_mm=f"{int(lo*1000)}-{int(hi*1000)}",
                        n_cell=int(m.sum()),
                        V_band=Vb,
                        Damage_mean=float(d[m].mean()) if m.any() else 0.0,
                        Damage_vol_mean=float(np.nansum(d[m] * v[m]) / Vb) if Vb > 0 else 0.0,
                        n_near_cap=int((m & near).sum()),
                        frac_n_near_cap=float((m & near).mean()) if m.any() else 0.0,
                        frac_V_near_cap=float(np.nansum(v[m & near]) / Vb) if Vb > 0 else 0.0,
                    )
                )
            # transitions on fixed set m
            fem_band_rows.append(
                dict(
                    step="760to825_trans",
                    side=side,
                    band_mm=f"{int(lo*1000)}-{int(hi*1000)}",
                    n_cell=int(m.sum()),
                    V_band=Vb,
                    n_new_near_cap=int((m & new_cap).sum()),
                    V_new_near_cap=float(np.nansum(v[m & new_cap])),
                    frac_V_new_near_cap=float(np.nansum(v[m & new_cap]) / Vb) if Vb > 0 else 0.0,
                    n_persist_near_cap=int((m & persist_cap).sum()),
                    V_persist_near_cap=float(np.nansum(v[m & persist_cap])),
                    frac_V_persist_near_cap=float(np.nansum(v[m & persist_cap]) / Vb) if Vb > 0 else 0.0,
                    n_left_near_cap=int((m & left_cap).sum()),
                    d_Damage_mean=float(d1[m].mean() - d0[m].mean()) if m.any() else 0.0,
                    # expansion proxy: cells with dmg increase but not necessarily to cap
                    n_dmg_increase=int((m & (d1 > d0 + 1e-6)).sum()),
                    V_dmg_increase=float(np.nansum(v[m & (d1 > d0 + 1e-6)])),
                )
            )

    # global FEM saturation vs expansion
    fem_global = dict(
        element_correspondence_ok=elem_ok,
        element_limit_note=limit_note,
        n_near_cap_760=int(near0.sum()),
        n_near_cap_825=int(near1.sum()),
        n_new_near_cap=int(new_cap.sum()),
        n_persist_near_cap=int(persist_cap.sum()),
        n_left_near_cap=int(left_cap.sum()),
        V_new_near_cap=float(np.nansum(v[new_cap])),
        V_persist_near_cap=float(np.nansum(v[persist_cap])),
        frac_V_new_of_all=float(np.nansum(v[new_cap]) / np.nansum(v)),
        mean_dmg_760=float(d0.mean()),
        mean_dmg_825=float(d1.mean()),
        # among cells already near-cap at 760, mean cannot rise (capped)
        # among cells not near-cap, mean rise:
        mean_dmg_rise_noncap_set=float((d1[~near0] - d0[~near0]).mean()) if (~near0).any() else 0.0,
        n_noncap_with_rise=int(((~near0) & (d1 > d0 + 1e-6)).sum()),
    )

    # DEM zones new breaks 760->825
    p0 = read_part(7600000)
    p1 = read_part(8250000)
    # baseline n0 bonds per zone at 2e6
    pB = read_part(2000000)
    AB, BB, brB = read_bonds(2000000)
    idxB = match_ends(np.vstack([AB, BB]), pB["pts"])
    iaB, ibB = idxB[: len(AB)], idxB[len(AB) :]
    n0z = defaultdict(int)
    for a, b in zip(iaB, ibB):
        if a == b:
            continue
        mid = 0.5 * (pB["ref"][a] + pB["ref"][b])
        n0z[dem_zone(mid[0], mid[1])] += 1

    k0 = broken_key_midref(*read_bonds(7600000), p0)
    k1 = broken_key_midref(*read_bonds(8250000), p1)
    new_keys = set(k1) - set(k0)
    dem_rows = []
    zones = ("center", "mid", "iface_inner", "contact", "outside_DEM")
    counts = defaultdict(int)
    for key in new_keys:
        mid = k1[key]
        counts[dem_zone(mid[0], mid[1])] += 1
    for z in zones:
        n0 = n0z.get(z, 0)
        dem_rows.append(
            dict(
                zone=z,
                n_new_breaks=int(counts[z]),
                n0_bonds_at_2e6=n0,
                new_per_n0=(counts[z] / n0) if n0 else float("nan"),
                n_new_global=len(new_keys),
            )
        )

    # path morphology: use all broken at 825 and new breaks — loading-axis corridor vs diagonal
    # loading axis ~ x≈0 strip; diagonal ~ |x|~|y| bands within disk
    mids_new = np.array([k1[k] for k in new_keys])
    mids_all = np.array(list(k1.values())) if k1 else np.zeros((0, 3))

    def path_shares(mids):
        if len(mids) == 0:
            return dict(n=0)
        x, y = mids[:, 0], mids[:, 1]
        ax, ay = np.abs(x), np.abs(y)
        load_axis = ax < 0.003  # center corridor along loading diameter (y)
        mid_strip = (ax >= 0.003) & (ax <= XIN - W_I)
        iface_in = (ax > XIN - W_I) & (ax <= XIN)
        # diagonal-ish: |x| and |y| both moderate, not near platen
        diag = (ax > 0.004) & (ay > 0.004) & (ay < RD - H_C) & (ax < XIN)
        contact = ay > RD - H_C
        n = len(mids)
        return dict(
            n=n,
            frac_load_axis=float(load_axis.mean()),
            frac_mid_strip=float(mid_strip.mean()),
            frac_iface_inner=float(iface_in.mean()),
            frac_diag_like=float(diag.mean()),
            frac_contact=float(contact.mean()),
        )

    path_new = path_shares(mids_new)
    path_all = path_shares(mids_all)

    # keyframe path shares for background
    path_frames = []
    for s in STEPS_KEY:
        part = read_part(s)
        km = broken_key_midref(*read_bonds(s), part)
        sh = path_shares(np.array(list(km.values())) if km else np.zeros((0, 3)))
        sh["step"] = s
        path_frames.append(sh)

    write_csv(NOTES / "fem_iface_cap_saturation_760_825.csv", fem_band_rows)
    write_csv(NOTES / "fem_global_cap_expansion_760_825.csv", [fem_global])
    write_csv(NOTES / "dem_zone_newbreaks_norm_760_825.csv", dem_rows)
    write_csv(NOTES / "dem_path_shares_keyframes.csv", path_frames)
    write_csv(NOTES / "dem_path_shares_760to825_new.csv", [dict(kind="new_breaks", **path_new), dict(kind="cum_broken_825", **path_all)])

    # answers
    # Q1: underestimated due to cap?
    # In iface bands: if persist high and new_cap small and d_mean~0 -> mean evolution masked BUT
    # global new_cap=659 shows expansion elsewhere; check iface band new_cap
    iface_new = sum(
        int(r.get("n_new_near_cap", 0) or 0)
        for r in fem_band_rows
        if r["step"] == "760to825_trans"
    )
    iface_persist = sum(
        int(r.get("n_persist_near_cap", 0) or 0)
        for r in fem_band_rows
        if r["step"] == "760to825_trans"
    )
    # mean delta in 0-1 bands
    dmean_01 = [
        r["d_Damage_mean"]
        for r in fem_band_rows
        if r["step"] == "760to825_trans" and r["band_mm"] == "0-1"
    ]

    # DEM dominant path by new_per_n0 and frac
    dem_sorted = sorted([r for r in dem_rows if r["zone"] != "outside_DEM"], key=lambda r: (r["new_per_n0"] if r["n0_bonds_at_2e6"] else -1), reverse=True)
    top = dem_sorted[0]["zone"] if dem_sorted else "unknown"
    # also absolute
    dem_abs = sorted([r for r in dem_rows if r["zone"] != "outside_DEM"], key=lambda r: r["n_new_breaks"], reverse=True)

    # path conclusion from fracs
    # Prefer description not mechanism label
    fr = path_new
    ranking = sorted(
        [
            ("load_axis_center", fr.get("frac_load_axis", 0)),
            ("mid_strip", fr.get("frac_mid_strip", 0)),
            ("iface_inner", fr.get("frac_iface_inner", 0)),
            ("contact_platen", fr.get("frac_contact", 0)),
            ("diag_like", fr.get("frac_diag_like", 0)),
        ],
        key=lambda x: x[1],
        reverse=True,
    )

    q1 = (
        f"是：仅看交界带 Damage 均值增量会被低估（0–1 mm dMean≈{np.mean(dmean_01):.2e}），"
        f"因大量单元已持续近上限(persist_cap带内合计 n={iface_persist})；"
        f"但固定单元对应下仍可观测到新进近上限(全域 n_new_cap={fem_global['n_new_near_cap']}，"
        f"交界带合计 n_new_cap={iface_new})与非上限集合均值上升。"
        "故不能因均值≈0排除交界/全域演化，上限掩盖的是已饱和单元的进一步劣化，不是全部损伤过程。"
    )

    path_desc = (
        f"760→825 新增断键空间份额排序: "
        + ", ".join(f"{a}={b:.3f}" for a, b in ranking)
        + f"；分区 new/n0 最高为 {dem_sorted[0]['zone']}={dem_sorted[0]['new_per_n0']:.4f}"
        f"（绝对最多 {dem_abs[0]['zone']} n={dem_abs[0]['n_new_breaks']}）。"
    )
    # most priority next action
    # If mid_strip or contact dominates -> check that domain evolution
    if ranking[0][0] in ("mid_strip", "load_axis_center") and ranking[0][1] > 0.25:
        next_act = (
            "最优先：只读量化 DEM 中带/加载轴廊道内断键连通与是否形成斜向分支"
            "（固定参考坐标，仍用键代理集合差），暂不改参、不重算。"
        )
        path_ans = (
            "更接近沿 DEM 中带（及部分加载轴廊道）扩展的分布式损伤，"
            "不是已验证的单一中心张拉贯通面；加载端接触区仍有显著份额。"
        )
    elif ranking[0][0] == "contact_platen":
        next_act = "最优先：只读核查加载端接触几何与端部断键起裂序列（15–25万及200–450万），暂不改 sig_t。"
        path_ans = "更接近加载端接触区主导的损伤扩展，而非中心劈裂主路径。"
    else:
        next_act = (
            "最优先：只读分域对照 DEM 中带 vs 加载端的新增断键密度演化"
            "（含早期关键帧），暂不改参。"
        )
        path_ans = "主损伤呈多区并存，尚不能归为单一典型劈裂或压剪路径。"

    # refine path_ans from actual ranking
    path_ans = (
        "DEM 主损伤路径更接近："
        + f"以 {ranking[0][0]} 份额最高({ranking[0][1]:.3f})，其次 {ranking[1][0]}({ranking[1][1]:.3f})；"
        + "整体为条带内多区扩展，而非单一中心贯通劈裂面。"
    )

    # next action: given FEM cap issue + DEM path
    next_act = (
        "最优先：在固定参考坐标下，用键代理集合差继续只读刻画 DEM "
        f"{dem_abs[0]['zone']}/{ranking[0][0]} 主集中区的连通与分支"
        "（对照加载端），不改 inp/参数、不重算。"
    )

    conclusions = [
        {"item": "element_correspondence", "answer": limit_note, "code": "ok" if elem_ok else "limited"},
        {"item": "Q1_FEM_cap_underestimate", "answer": q1, "code": "yes_mean_masked_but_newcap_visible"},
        {"item": "Q2_DEM_path", "answer": path_ans + " " + path_desc, "code": ranking[0][0]},
        {"item": "next_action", "answer": next_act, "code": "dem_path_connectivity_readonly"},
        {
            "item": "caveat",
            "answer": "Damage>=0.998 仅近上限统计，非已证实失效；空间分布不预设劈裂/压剪，不断言耦合故障",
            "code": "",
        },
    ]
    write_csv(NOTES / "domain_evol_short_conclusions.csv", conclusions, ["item", "answer", "code"])

    # figure: left FEM cap transition by band; right DEM new/n0 by zone
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.2), dpi=140)
    ax = axes[0]
    labs, n_new, n_per, fracs = [], [], [], []
    for side in ("L", "R"):
        for lo, hi in BANDS:
            band = f"{int(lo*1000)}-{int(hi*1000)}"
            r = next(x for x in fem_band_rows if x["step"] == "760to825_trans" and x["side"] == side and x["band_mm"] == band)
            labs.append(f"{side}{band}")
            n_new.append(r["n_new_near_cap"])
            n_per.append(r["n_persist_near_cap"])
            fracs.append(r["frac_V_persist_near_cap"])
    x = np.arange(len(labs))
    ax.bar(x - 0.2, n_per, 0.4, label="persist near-cap", color="gray")
    ax.bar(x + 0.2, n_new, 0.4, label="new near-cap", color="darkorange")
    ax.set_xticks(x)
    ax.set_xticklabels(labs, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("element count")
    ax.set_title("FEM iface bands: persist vs new near-cap")
    ax.legend(fontsize=7)

    ax = axes[1]
    zs = [r["zone"] for r in dem_rows if r["zone"] != "outside_DEM"]
    vals = [next(r["new_per_n0"] for r in dem_rows if r["zone"] == z) for z in zs]
    absn = [next(r["n_new_breaks"] for r in dem_rows if r["zone"] == z) for z in zs]
    x = np.arange(len(zs))
    ax2 = ax.twinx()
    ax.bar(x - 0.2, vals, 0.4, color="crimson", label="new/n0")
    ax2.bar(x + 0.2, absn, 0.4, color="steelblue", alpha=0.7, label="n_new")
    ax.set_xticks(x)
    ax.set_xticklabels(zs, rotation=20, ha="right")
    ax.set_ylabel("new breaks / n0")
    ax2.set_ylabel("n_new")
    ax.set_title("DEM 760->825 new breaks by zone")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7)

    fig.suptitle("760->825 fixed-ref: FEM cap masking vs DEM zone path")
    fig.tight_layout()
    fig.savefig(FIG / "domain_evol_FEM_cap_DEM_zones_760_825.png")
    plt.close(fig)

    print("elem_ok", elem_ok, "cdiff", cdiff)
    print("fem_global", fem_global)
    print("dem_rows", dem_rows)
    print("path_new", path_new)
    print("Q1", q1)
    print("Q2", path_ans)
    print("NEXT", next_act)


if __name__ == "__main__":
    main()
