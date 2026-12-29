# -*- coding: utf-8 -*-
"""DEM mid-strip & iface-inner broken-bond connectivity (15 MPa, read-only).

Networks: cum@760, new 760->825, cum@825.
Connectivity: (1) endpoint particle write-index graph
              (2) midpoint NN with reviewed Lmed/Lref x fac sensitivity.
Does NOT claim physical through-crack from any single metric.
"""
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
H_SPEC = 2.0 * RD
POLE = RD - H_C - 0.0015
LMED_FAC = (1.0, 1.5, 2.0, 2.5, 3.0)
ZONES = ("center", "mid", "iface_inner", "contact")
EXPECT_NEW = 1583


class UF:
    def __init__(self):
        self.p = {}

    def find(self, a):
        self.p.setdefault(a, a)
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def dem_zone(x, y):
    ax, ay = abs(x), abs(y)
    if ay > RD - H_C:
        return "contact"
    if ax > XIN - W_I and ax <= XIN:
        return "iface_inner"
    if ax > XIN:
        return "outside"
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
    dist = np.empty(len(ends), float)
    for e, p in enumerate(ends):
        ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand.extend(buckets.get((ix + dx, iy + dy, iz + dz), []))
        if not cand:
            d = np.linalg.norm(part_pts - p, axis=1)
            j = int(np.argmin(d))
            idx[e], dist[e] = j, d[j]
            continue
        C = part_pts[cand]
        d = np.linalg.norm(C - p, axis=1)
        jloc = int(np.argmin(d))
        idx[e], dist[e] = cand[jloc], d[jloc]
    return idx, dist


def bond_records(A, B, br, part):
    """key -> dict with ia,ib, mid_ref, dir_ref, zone, len."""
    ends = np.vstack([A, B])
    idx, dist = match_ends(ends, part["pts"])
    ia, ib = idx[: len(A)], idx[len(A) :]
    out = {}
    for a, b, broken, Aa, Bb in zip(ia, ib, br, A, B):
        if broken <= 0 or a == b:
            continue
        key = (min(int(a), int(b)), max(int(a), int(b)))
        ra, rb = part["ref"][a], part["ref"][b]
        mid = 0.5 * (ra + rb)
        vec = rb - ra
        L = float(np.linalg.norm(vec))
        out[key] = dict(
            ia=int(a),
            ib=int(b),
            mid=mid,
            vec=vec,
            length=L,
            zone=dem_zone(mid[0], mid[1]),
            # current endpoints for optional plot
            A_cur=Aa,
            B_cur=Bb,
        )
    return out, float(dist.max()), float(np.median(dist))


def n0_by_zone(part, A, B):
    ends = np.vstack([A, B])
    idx, _ = match_ends(ends, part["pts"])
    ia, ib = idx[: len(A)], idx[len(A) :]
    n0 = defaultdict(int)
    for a, b in zip(ia, ib):
        if a == b:
            continue
        mid = 0.5 * (part["ref"][a] + part["ref"][b])
        z = dem_zone(mid[0], mid[1])
        if z in ZONES:
            n0[z] += 1
    return dict(n0)


def endpoint_clusters(recs):
    """Bond-bond connectivity via shared particle write-index."""
    if not recs:
        return dict(n_bonds=0, n_comp=0, n_lc=0, span_y=0.0, span_x=0.0, poles=False, sizes=[], labels={})
    keys = list(recs.keys())
    # particle -> bond indices
    p2b = defaultdict(list)
    for i, k in enumerate(keys):
        r = recs[k]
        p2b[r["ia"]].append(i)
        p2b[r["ib"]].append(i)
    uf = UF()
    for i in range(len(keys)):
        uf.find(i)
    for bonds in p2b.values():
        for j in range(1, len(bonds)):
            uf.union(bonds[0], bonds[j])
    groups = defaultdict(list)
    for i in range(len(keys)):
        groups[uf.find(i)].append(i)
    sizes = sorted((len(g) for g in groups.values()), reverse=True)
    root = max(groups, key=lambda r: len(groups[r]))
    lc_idx = groups[root]
    mids = np.array([recs[keys[i]]["mid"] for i in lc_idx])
    span_y = float(mids[:, 1].max() - mids[:, 1].min()) if len(mids) else 0.0
    span_x = float(mids[:, 0].max() - mids[:, 0].min()) if len(mids) else 0.0
    poles = bool(len(mids) and mids[:, 1].max() >= POLE and mids[:, 1].min() <= -POLE)
    # label each bond with component size rank
    rank = {r: i for i, r in enumerate(sorted(groups, key=lambda r: -len(groups[r])))}
    labels = {keys[i]: rank[uf.find(i)] for i in range(len(keys))}
    return dict(
        n_bonds=len(keys),
        n_comp=len(groups),
        n_lc=len(lc_idx),
        span_y=span_y,
        span_x=span_x,
        span_y_pct=100 * span_y / H_SPEC,
        poles=poles,
        sizes=sizes[:10],
        labels=labels,
        frac_lc=len(lc_idx) / len(keys) if keys else 0.0,
    )


def midpoint_nn_clusters(recs, thresh):
    if not recs:
        return dict(n_bonds=0, n_comp=0, n_lc=0, span_y=0.0, span_x=0.0, poles=False, sizes=[], labels={})
    keys = list(recs.keys())
    mids = np.array([recs[k]["mid"] for k in keys])
    n = len(keys)
    uf = UF()
    cell = max(thresh, 1e-6)
    buckets = defaultdict(list)
    for i, p in enumerate(mids):
        buckets[(int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)))].append(i)
    thr2 = thresh * thresh
    for (ix, iy), ids in list(buckets.items()):
        neigh = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                neigh.extend(buckets.get((ix + dx, iy + dy), []))
        for a in ids:
            for b in neigh:
                if b <= a:
                    continue
                d = mids[a] - mids[b]
                if d[0] * d[0] + d[1] * d[1] < thr2:
                    uf.union(a, b)
    groups = defaultdict(list)
    for i in range(n):
        groups[uf.find(i)].append(i)
    sizes = sorted((len(g) for g in groups.values()), reverse=True)
    root = max(groups, key=lambda r: len(groups[r]))
    lc = mids[np.asarray(groups[root])]
    span_y = float(lc[:, 1].max() - lc[:, 1].min())
    span_x = float(lc[:, 0].max() - lc[:, 0].min())
    poles = bool(lc[:, 1].max() >= POLE and lc[:, 1].min() <= -POLE)
    rank = {r: i for i, r in enumerate(sorted(groups, key=lambda r: -len(groups[r])))}
    labels = {keys[i]: rank[uf.find(i)] for i in range(n)}
    return dict(
        n_bonds=n,
        n_comp=len(groups),
        n_lc=len(groups[root]),
        span_y=span_y,
        span_x=span_x,
        span_y_pct=100 * span_y / H_SPEC,
        poles=poles,
        sizes=sizes[:10],
        labels=labels,
        frac_lc=len(groups[root]) / n if n else 0.0,
    )


def orientation_stats(recs):
    if not recs:
        return dict(n=0)
    angs = []
    for r in recs.values():
        v = r["vec"]
        # angle of bond axis in XY, 0=along +x, 90=along +y (loading)
        ang = abs(np.degrees(np.arctan2(abs(v[1]), abs(v[0]) + 1e-30)))  # 0..90
        angs.append(ang)
    angs = np.asarray(angs)
    # "vertical-ish" bonds (axis ~ loading dir) vs horizontal
    return dict(
        n=len(angs),
        ang_median_deg=float(np.median(angs)),
        frac_axis_gt60=float((angs > 60).mean()),  # more vertical bond axis
        frac_axis_lt30=float((angs < 30).mean()),  # more horizontal bond axis
    )


def morph_label(ep, nn_fac15):
    """Descriptive only — not crack claim."""
    n = ep["n_bonds"]
    if n < 10:
        return "too_few"
    if ep["frac_lc"] >= 0.5 and ep["n_comp"] <= max(3, 0.05 * n) and ep["span_y_pct"] >= 40:
        return "single_dominant_band_candidate"
    if ep["n_comp"] >= max(5, 0.2 * n) and ep["frac_lc"] < 0.25:
        return "dispersed_many_local_clusters"
    if ep["n_comp"] >= 3 and ep["frac_lc"] < 0.45:
        return "multiple_local_clusters"
    if ep["span_x"] > ep["span_y"] * 0.8 and ep["span_y_pct"] < 40:
        return "lateral_or_strip_parallel"
    return "mixed_partial_clusters"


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


def filter_zone(recs, zone):
    return {k: v for k, v in recs.items() if v["zone"] == zone}


def main():
    p200 = read_part(2000000)
    A200, B200, _ = read_bonds(2000000)
    n0z = n0_by_zone(p200, A200, B200)

    p760 = read_part(7600000)
    p825 = read_part(8250000)
    rec760, dmax0, dmed0 = bond_records(*read_bonds(7600000), p760)
    rec825, dmax1, dmed1 = bond_records(*read_bonds(8250000), p825)
    keys760, keys825 = set(rec760), set(rec825)
    new_keys = keys825 - keys760
    healed = keys760 - keys825
    assert len(new_keys) == EXPECT_NEW, f"new={len(new_keys)} expected {EXPECT_NEW}"
    rec_new = {k: rec825[k] for k in new_keys}

    # L_ref from 760 broken bonds in |x|<6mm (reviewed practice)
    lens = [
        r["length"]
        for r in rec760.values()
        if abs(r["mid"][0]) < 0.006 and r["length"] > 0
    ]
    L_ref = float(np.median(lens)) if lens else 0.001
    # also per-network Lmed for new / zone

    net_rows = []
    sens_rows = []
    zone_summary = []

    networks = {
        "cum760": rec760,
        "new760to825": rec_new,
        "cum825": rec825,
    }

    for net_name, recs in networks.items():
        for zone in ZONES:
            zr = filter_zone(recs, zone)
            # Lmed of this set
            Ls = [r["length"] for r in zr.values() if r["length"] > 0]
            Lmed = float(np.median(Ls)) if Ls else L_ref
            ep = endpoint_clusters(zr)
            # NN sensitivity
            nn_results = []
            for Lmode, Lbase in (("per_set_Lmed", Lmed), ("fixed_Lref", L_ref)):
                for fac in LMED_FAC:
                    nn = midpoint_nn_clusters(zr, fac * Lbase)
                    nn_results.append((Lmode, fac, Lbase, nn))
                    sens_rows.append(
                        dict(
                            network=net_name,
                            zone=zone,
                            L_mode=Lmode,
                            fac=fac,
                            Lbase_mm=Lbase * 1e3,
                            n_bonds=nn["n_bonds"],
                            n_comp=nn["n_comp"],
                            n_lc=nn["n_lc"],
                            frac_lc=round(nn["frac_lc"], 4),
                            span_y_pct=round(nn["span_y_pct"], 2),
                            span_x_mm=round(nn["span_x"] * 1e3, 2),
                            poles=nn["poles"],
                        )
                    )
            # representative NN at fac=1.5 fixed Lref (mid of reviewed set)
            nn15 = midpoint_nn_clusters(zr, 1.5 * L_ref)
            ori = orientation_stats(zr)
            morph = morph_label(ep, nn15)
            # robust NN: frac_lc range across sensitivity
            fracs = [nn["frac_lc"] for *_, nn in nn_results]
            spans = [nn["span_y_pct"] for *_, nn in nn_results]
            n_new = len(zr) if net_name == "new760to825" else ""
            n0 = n0z.get(zone, 0)
            row = dict(
                network=net_name,
                zone=zone,
                n0_bonds=n0,
                n_bonds=ep["n_bonds"],
                n_new=n_new if n_new != "" else ep["n_bonds"],
                new_per_n0=(len(zr) / n0) if (net_name == "new760to825" and n0) else "",
                ep_n_comp=ep["n_comp"],
                ep_n_lc=ep["n_lc"],
                ep_frac_lc=round(ep["frac_lc"], 4),
                ep_span_y_pct=round(ep["span_y_pct"], 2),
                ep_span_x_mm=round(ep["span_x"] * 1e3, 2),
                ep_poles=ep["poles"],
                ep_top_sizes=";".join(map(str, ep["sizes"][:5])),
                nn15_n_lc=nn15["n_lc"],
                nn15_frac_lc=round(nn15["frac_lc"], 4),
                nn15_span_y_pct=round(nn15["span_y_pct"], 2),
                nn15_span_x_mm=round(nn15["span_x"] * 1e3, 2),
                nn15_poles=nn15["poles"],
                nn_frac_lc_min=round(min(fracs), 4) if fracs else 0,
                nn_frac_lc_max=round(max(fracs), 4) if fracs else 0,
                nn_span_y_pct_min=round(min(spans), 2) if spans else 0,
                nn_span_y_pct_max=round(max(spans), 2) if spans else 0,
                Lmed_mm=Lmed * 1e3,
                L_ref_mm=L_ref * 1e3,
                morph=morph,
                ori_ang_median=ori.get("ang_median_deg", ""),
                ori_frac_vertish=ori.get("frac_axis_gt60", ""),
                ori_frac_horizish=ori.get("frac_axis_lt30", ""),
            )
            net_rows.append(row)
            if net_name == "new760to825":
                zone_summary.append(row)

    write_csv(NOTES / "dem_conn_zone_networks.csv", net_rows)
    write_csv(NOTES / "dem_conn_nn_sensitivity.csv", sens_rows)
    write_csv(
        NOTES / "dem_conn_global_check.csv",
        [
            dict(
                n_broken_760=len(keys760),
                n_broken_825=len(keys825),
                n_new_global=len(new_keys),
                n_healed=len(healed),
                expect_new=EXPECT_NEW,
                match_ok=len(new_keys) == EXPECT_NEW,
                match_dist_med_760=dmed0,
                match_dist_med_825=dmed1,
                L_ref_mm=L_ref * 1e3,
            )
        ],
    )

    # answers from new760to825 mid & iface_inner
    mid = next(r for r in zone_summary if r["zone"] == "mid")
    iface = next(r for r in zone_summary if r["zone"] == "iface_inner")
    center = next(r for r in zone_summary if r["zone"] == "center")
    contact = next(r for r in zone_summary if r["zone"] == "contact")

    # Q1 mid dominant cluster?
    mid_dom = mid["ep_frac_lc"] >= 0.45 and mid["ep_n_lc"] >= 50
    # also check sensitivity: if nn frac_lc max still < 0.45 -> not robust dominant
    mid_nn_robust_dom = mid["nn_frac_lc_min"] >= 0.35
    q1 = (
        f"中带新增 {mid['n_bonds']}（new/n0={mid['new_per_n0']:.4f}）："
        f"端点图最大簇 {mid['ep_n_lc']}/{mid['n_bonds']}={mid['ep_frac_lc']:.2f}，"
        f"跨度Y {mid['ep_span_y_pct']:.1f}%H，组分 {mid['ep_n_comp']}；"
        f"NN(fac×L) frac_lc 范围 [{mid['nn_frac_lc_min']},{mid['nn_frac_lc_max']}]。"
        + (
            "形成相对主导连通簇，但未达稳健贯通判据、不作裂纹贯通认定。"
            if mid_dom
            else "未形成明显单一主导连通簇，更偏多簇/分散。"
        )
    )

    # Q2 iface continuous branch?
    iface_cont = iface["ep_frac_lc"] >= 0.4 and iface["ep_span_y_pct"] >= 30 and iface["nn_frac_lc_min"] >= 0.25
    q2 = (
        f"交界内侧新增率最高 new/n0={iface['new_per_n0']:.4f}（n={iface['n_bonds']}），"
        f"端点最大簇占比 {iface['ep_frac_lc']:.2f}、Y跨度 {iface['ep_span_y_pct']:.1f}%H、"
        f"组分 {iface['ep_n_comp']}；NN frac_lc∈[{iface['nn_frac_lc_min']},{iface['nn_frac_lc_max']}]。"
        + (
            "有一定连续分支迹象，但需敏感区间共同支持，不作贯通认定。"
            if iface_cont
            else "高新增率未转化为稳健连续分支，更偏局部簇沿交界分散。"
        )
    )

    # Q3 overall pattern
    # compare morph + orientation + zone shares
    total_new = len(new_keys)
    shares = {
        "center": center["n_bonds"] / total_new,
        "mid": mid["n_bonds"] / total_new,
        "iface_inner": iface["n_bonds"] / total_new,
        "contact": contact["n_bonds"] / total_new,
    }
    if mid["morph"].startswith("single") or (mid_dom and mid["ep_span_y_pct"] >= 50 and mid["ep_poles"]):
        pattern = "slant_or_side_extension_candidate"
        q3 = "证据更偏斜向/侧向条带扩展候选，但仍不足以认定为中心劈裂贯通。"
    elif mid["morph"] == "dispersed_many_local_clusters" and iface["morph"] in (
        "dispersed_many_local_clusters",
        "multiple_local_clusters",
        "mixed_partial_clusters",
    ):
        pattern = "dispersed_damage"
        q3 = "证据更支持分散损伤（多局部簇），而非中心劈裂或单一斜向主导带。"
    elif shares["mid"] + shares["iface_inner"] > 0.7 and not mid_dom:
        pattern = "strip_dispersed_extension"
        q3 = "证据更支持沿中带—交界内侧的分散扩展，而非中心劈裂主导；斜向特征未稳健成立。"
    else:
        pattern = "mixed"
        q3 = "证据混合：未支持中心劈裂；介于侧向扩展与分散损伤之间，需看簇形态细节。"

    # refine with actual morph strings
    q3 = (
        f"新增分区份额 mid={shares['mid']:.2f}, iface_inner={shares['iface_inner']:.2f}, "
        f"center={shares['center']:.2f}, contact={shares['contact']:.2f}；"
        f"中带morph={mid['morph']}，交界内侧morph={iface['morph']}；"
        f"中带取向 median∠={mid['ori_ang_median']}°。"
    )
    if not mid_dom and not iface_cont:
        pattern = "dispersed_damage"
        q3 += "综合更支持分散损伤/多局部簇，不支持中心劈裂，也不足以稳健支持单一斜向主导连通带。"
    elif mid_dom and mid["ep_span_x_mm"] > 3:
        pattern = "lateral_or_strip_extension"
        q3 += "综合更支持沿条带方向的侧向/条带扩展，而非中心劈裂。"
    else:
        pattern = "mixed_strip_clusters"
        q3 += "综合为条带内多簇扩展，非中心劈裂。"

    next_act = (
        "最优先：只读核验加载端接触几何与 15–25 万/200–450 万端部起裂序列，"
        "解释为何峰后损伤以中带—交界分散扩展为主而非中心贯通；暂不改 sig_t、不重算。"
        if pattern.startswith("dispersed") or pattern.startswith("mixed")
        else "最优先：只读追踪中带主导簇在峰值前关键帧的生长方向（固定参考坐标），暂不改参。"
    )

    conclusions = [
        {"item": "global_new_check", "answer": f"n_new={len(new_keys)} (expect 1583) healed={len(healed)}", "code": "ok"},
        {"item": "Q1_mid_dominant_cluster", "answer": q1, "code": "yes" if mid_dom else "no"},
        {"item": "Q2_iface_continuous_branch", "answer": q2, "code": "yes_weak" if iface_cont else "no"},
        {"item": "Q3_pattern", "answer": q3, "code": pattern},
        {"item": "next_action", "answer": next_act, "code": "contact_geometry_and_early_end_breaks"},
        {
            "item": "caveat",
            "answer": "单一连通指标不作真实裂纹贯通认定；NN 结果已给 Lmed/Lref×fac 敏感区间",
            "code": "",
        },
    ]
    write_csv(NOTES / "dem_conn_short_conclusions.csv", conclusions, ["item", "answer", "code"])

    # figure: new breaks mid & iface colored by endpoint cluster id (top 8)
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), dpi=140)
    for ax, zone, title in (
        (axes[0], "mid", "new breaks: mid"),
        (axes[1], "iface_inner", "new breaks: iface_inner"),
    ):
        zr = filter_zone(rec_new, zone)
        ep = endpoint_clusters(zr)
        labs = ep["labels"]
        # plot segments in ref mid as points + short ticks along bond
        for k, r in zr.items():
            cid = labs.get(k, 99)
            col = plt.cm.tab10(cid % 10) if cid < 8 else (0.7, 0.7, 0.7, 0.5)
            a, b = r["mid"] - 0.3 * r["vec"], r["mid"] + 0.3 * r["vec"]
            # use ref endpoints
            ra = p825["ref"][r["ia"]]
            rb = p825["ref"][r["ib"]]
            ax.plot([ra[0], rb[0]], [ra[1], rb[1]], color=col, lw=0.7, alpha=0.85)
        ax.axvline(-(XIN - W_I), color="cyan", ls="--", lw=0.6)
        ax.axvline(XIN - W_I, color="cyan", ls="--", lw=0.6)
        ax.axvline(-X_C, color="orange", ls=":", lw=0.6)
        ax.axvline(X_C, color="orange", ls=":", lw=0.6)
        ax.set_xlim(-0.012, 0.012)
        ax.set_ylim(-0.028, 0.028)
        ax.set_aspect("equal")
        ax.set_title(
            f"{title}\nn={ep['n_bonds']} ep_lc={ep['n_lc']}({ep['frac_lc']:.2f}) comps={ep['n_comp']}"
        )
    fig.suptitle("760->825 new broken bonds (ref coords), color=endpoint-cluster rank")
    fig.tight_layout()
    fig.savefig(FIG / "dem_conn_new_mid_iface_clusters.png")
    plt.close(fig)

    # second necessary? user said 必要图 - one panel is enough; maybe add bar of zone metrics
    fig, ax = plt.subplots(figsize=(7.0, 3.8), dpi=140)
    zs = list(ZONES)
    x = np.arange(len(zs))
    ep_frac = [next(r["ep_frac_lc"] for r in zone_summary if r["zone"] == z) for z in zs]
    new_n0 = [next(r["new_per_n0"] for r in zone_summary if r["zone"] == z) for z in zs]
    ax2 = ax.twinx()
    ax.bar(x - 0.2, ep_frac, 0.4, color="steelblue", label="ep frac largest cluster")
    ax2.bar(x + 0.2, new_n0, 0.4, color="crimson", alpha=0.8, label="new/n0")
    ax.set_xticks(x)
    ax.set_xticklabels(zs)
    ax.set_ylabel("largest cluster fraction (endpoint graph)")
    ax2.set_ylabel("new breaks / n0")
    ax.set_title("760->825 zone: cluster dominance vs normalized new rate")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "dem_conn_zone_cluster_vs_rate.png")
    plt.close(fig)

    print("NEW", len(new_keys), "L_ref_mm", L_ref * 1e3)
    for r in zone_summary:
        print(r["zone"], "n", r["n_bonds"], "ep_frac", r["ep_frac_lc"], "comps", r["ep_n_comp"], "morph", r["morph"], "nn", r["nn_frac_lc_min"], r["nn_frac_lc_max"])
    print("Q1", q1)
    print("Q2", q2)
    print("Q3", q3)
    print("NEXT", next_act)


if __name__ == "__main__":
    main()
