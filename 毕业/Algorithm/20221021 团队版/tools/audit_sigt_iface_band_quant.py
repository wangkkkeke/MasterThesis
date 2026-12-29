# -*- coding: utf-8 -*-
"""Fixed-reference FEM–DEM interface band quantification (15 MPa, read-only).

FEM: x_ref = Coor - U; DEM particles: x_ref = POINTS - displacement (verified).
New breaks = set difference of sorted(write_index) bond proxy IDs.
"""
from __future__ import annotations

import csv
import struct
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

STEPS = (2000000, 3500000, 4500000, 7600000, 8250000)
XIN = 0.00975
BANDS = ((0.0, 0.001), (0.001, 0.002), (0.002, 0.004))
CAP = 0.998


def vtk_step(raw: bytes):
    i = raw.find(b"STEP")
    nl = raw.find(b"\n", i)
    return int(struct.unpack(">i", raw[nl + 1 : nl + 5])[0])


def _vec(raw, tag, n):
    p = raw.find(tag)
    nl = raw.find(b"\n", p)
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        p2 = raw.find(b"\n", p2) + 1
    return np.frombuffer(raw[p2 : p2 + n * 12], dtype=">f4").reshape(n, 3).astype(np.float64)


def _scal(raw, name, n):
    p = raw.find(b"SCALARS " + name + b" ")
    nl = raw.find(b"\n", p)
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        p2 = raw.find(b"\n", p2) + 1
    return np.frombuffer(raw[p2 : p2 + n * 4], dtype=">f4").astype(np.float64)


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
        conn.append(flat[idx + 1 : idx + 1 + n].astype(int))
        idx += 1 + n
    Coor = _vec(raw, b"VECTORS Coor float", npts)
    U = _vec(raw, b"VECTORS U float", npts)
    dmg = _scal(raw, b"Damage", ncell)
    assert abs(vtk_step(raw) - step) == 0
    assert float(np.max(np.abs(pts - Coor))) == 0.0
    x_ref = Coor - U
    cens = np.zeros((ncell, 3))
    vols = np.zeros(ncell)
    for i, ids in enumerate(conn):
        xyz = x_ref[ids]
        cens[i] = xyz.mean(0)
        if len(ids) == 4:
            a, b, c, d = xyz
            vols[i] = abs(np.dot(b - a, np.cross(c - a, d - a))) / 6.0
        elif len(ids) >= 4:
            p0 = xyz[0]
            v = 0.0
            for k in range(1, len(ids) - 2):
                v += abs(np.dot(xyz[k] - p0, np.cross(xyz[k + 1] - p0, xyz[k + 2] - p0))) / 6.0
            vols[i] = v
        else:
            vols[i] = np.nan
    return dict(cens=cens, vols=vols, dmg=dmg, ncell=ncell)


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
    return dict(pts=pts, disp=disp, ref=pts - disp, n=n)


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


def side_dist(x):
    """Signed distance into FEM (+ outside DEM / FEM side); DEM interior negative."""
    if x >= 0:
        return "R", float(x - XIN)
    return "L", float((-XIN) - x)


def band_of(d, want_fem: bool):
    if want_fem:
        for lo, hi in BANDS:
            if lo <= d < hi:
                return f"{int(lo*1000)}-{int(hi*1000)}"
    else:
        for lo, hi in BANDS:
            if -hi < d <= -lo:
                return f"{int(lo*1000)}-{int(hi*1000)}"
    return None


def broken_maps(A, B, br, part):
    """Return dict key->(side,band_dem) using REF midpoint; and set of broken keys."""
    ends = np.vstack([A, B])
    idx, dist = match_ends(ends, part["pts"])
    ia, ib = idx[: len(A)], idx[len(A) :]
    keys = {}
    for a, b, broken in zip(ia, ib, br):
        if broken <= 0 or a == b:
            continue
        key = (min(int(a), int(b)), max(int(a), int(b)))
        mid = 0.5 * (part["ref"][a] + part["ref"][b])
        side, d = side_dist(mid[0])
        band = band_of(d, want_fem=False)
        keys[key] = (side, band, d)
    return keys, float(dist.max()), float(np.median(dist))


def fem_band_stats(cens, vols, dmg):
    rows = []
    for side in ("L", "R"):
        for lo, hi in BANDS:
            m = np.zeros(len(dmg), bool)
            for i, c in enumerate(cens):
                s, d = side_dist(c[0])
                if s == side and lo <= d < hi:
                    m[i] = True
            V = float(vols[m].sum())
            if V <= 0:
                wmean = 0.0
                f_gt0 = 0.0
                f_cap = 0.0
            else:
                wmean = float((dmg[m] * vols[m]).sum() / V)
                f_gt0 = float(vols[m & (dmg > 0)].sum() / V)
                f_cap = float(vols[m & (dmg >= CAP)].sum() / V)
            rows.append(
                dict(
                    side=side,
                    band_mm=f"{int(lo*1000)}-{int(hi*1000)}",
                    domain="FEM_out",
                    n_cell=int(m.sum()),
                    V_band=V,
                    Damage_vol_mean=wmean,
                    frac_V_Damage_gt0=f_gt0,
                    frac_V_near_cap=f_cap,
                    n_Damage_gt0=int((m & (dmg > 0)).sum()),
                    n_near_cap=int((m & (dmg >= CAP)).sum()),
                )
            )
    return rows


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
    # particle displacement verification
    p1 = read_part(1) if (OUT / f"{STEM}-dem-particles-1.vtk").is_file() else read_part(100000)
    verify = dict(
        particle_POINTS_minus_displacement="x_ref",
        early_step_Umax=float(np.linalg.norm(p1["disp"], axis=1).max()),
        relation="POINTS=current; x_ref=POINTS-displacement (same convention as FEM Coor-U)",
        FEM="POINTS≡Coor=current; x_ref=Coor-U",
        XIN=XIN,
    )
    p200 = read_part(2000000)
    p825 = read_part(8250000)
    err = np.linalg.norm(p200["ref"] - p825["ref"], axis=1)
    verify.update(
        ref_stable_maxerr_2e6_vs_825e4=float(err.max()),
        ref_stable_median=float(np.median(err)),
        n_particles=p200["n"],
    )
    write_csv(NOTES / "iface_band_coord_verify.csv", [verify])

    # baseline bond inventory at earliest step (all bonds, not only broken) for normalization
    # Use step 2000000 unbroken+broken topology as baseline n0 per DEM band
    A0, B0, br0 = read_bonds(2000000)
    ends0 = np.vstack([A0, B0])
    idx0, _ = match_ends(ends0, p200["pts"])
    ia0, ib0 = idx0[: len(A0)], idx0[len(A0) :]
    n0_band = defaultdict(int)
    for a, b in zip(ia0, ib0):
        if a == b:
            continue
        mid = 0.5 * (p200["ref"][a] + p200["ref"][b])
        side, d = side_dist(mid[0])
        band = band_of(d, want_fem=False)
        if band is None:
            continue
        n0_band[f"{side}:{band}"] += 1

    fem_rows = []
    dem_cum_rows = []
    frames_broken = {}
    match_qual = []

    for step in STEPS:
        M = parse_M(step)
        for r in fem_band_stats(M["cens"], M["vols"], M["dmg"]):
            r["step"] = step
            fem_rows.append(r)
        part = read_part(step)
        A, B, br = read_bonds(step)
        keymap, dmax, dmed = broken_maps(A, B, br, part)
        frames_broken[step] = keymap
        match_qual.append(dict(step=step, max_match_dist=dmax, median_match_dist=dmed, n_broken_keys=len(keymap)))
        # cumulative broken in DEM bands
        for side in ("L", "R"):
            for lo, hi in BANDS:
                band = f"{int(lo*1000)}-{int(hi*1000)}"
                n = sum(1 for (s, b, _) in keymap.values() if s == side and b == band)
                n0 = n0_band[f"{side}:{band}"]
                dem_cum_rows.append(
                    dict(
                        step=step,
                        side=side,
                        band_mm=band,
                        domain="DEM_in",
                        n_broken_cum=n,
                        n0_bonds_at_2e6=n0,
                        frac_broken_of_n0=(n / n0) if n0 else float("nan"),
                    )
                )
        print(f"step {step}: broken_keys={len(keymap)} match_med={dmed:.2e}")

    # incremental new breaks between consecutive keyframes + focus 760->825
    inc_rows = []
    pairs = list(zip(STEPS[:-1], STEPS[1:]))
    for s0, s1 in pairs:
        k0, k1 = set(frames_broken[s0]), set(frames_broken[s1])
        new = k1 - k0
        healed = k0 - k1
        # map new keys using s1 locations
        loc = frames_broken[s1]
        for side in ("L", "R"):
            for lo, hi in BANDS:
                band = f"{int(lo*1000)}-{int(hi*1000)}"
                n_new = sum(1 for k in new if loc[k][0] == side and loc[k][1] == band)
                n0 = n0_band[f"{side}:{band}"]
                # also FEM metrics delta
                f0 = next(r for r in fem_rows if r["step"] == s0 and r["side"] == side and r["band_mm"] == band)
                f1 = next(r for r in fem_rows if r["step"] == s1 and r["side"] == side and r["band_mm"] == band)
                inc_rows.append(
                    dict(
                        step0=s0,
                        step1=s1,
                        side=side,
                        band_mm=band,
                        n_new_breaks=n_new,
                        n_healed=sum(1 for k in healed if k in frames_broken[s0] and frames_broken[s0][k][0] == side and frames_broken[s0][k][1] == band),
                        n0_bonds=n0,
                        new_breaks_per_n0=(n_new / n0) if n0 else float("nan"),
                        d_Damage_vol_mean=f1["Damage_vol_mean"] - f0["Damage_vol_mean"],
                        d_frac_V_gt0=f1["frac_V_Damage_gt0"] - f0["frac_V_Damage_gt0"],
                        d_frac_V_cap=f1["frac_V_near_cap"] - f0["frac_V_near_cap"],
                        FEM_V_band=f1["V_band"],
                        FEM_Damage_vol_mean_s1=f1["Damage_vol_mean"],
                        FEM_frac_V_gt0_s1=f1["frac_V_Damage_gt0"],
                    )
                )
        print(f"inc {s0}->{s1}: global_new={len(new)} healed={len(healed)}")

    write_csv(NOTES / "iface_band_FEM_timeseries.csv", fem_rows)
    write_csv(NOTES / "iface_band_DEM_cum_broken.csv", dem_cum_rows)
    write_csv(NOTES / "iface_band_increments.csv", inc_rows)
    write_csv(NOTES / "iface_band_match_quality.csv", match_qual)

    # focus 760->825 correspondence score
    focus = [r for r in inc_rows if r["step0"] == 7600000 and r["step1"] == 8250000]
    # Rank bands by DEM new density and by FEM d_frac_V_gt0 / d_mean
    dem_sorted = sorted(focus, key=lambda r: r["new_breaks_per_n0"] if r["n0_bonds"] else -1, reverse=True)
    fem_sorted = sorted(focus, key=lambda r: r["d_frac_V_gt0"], reverse=True)

    # correspondence: do top DEM bands coincide with top FEM growth bands?
    top_dem = {(r["side"], r["band_mm"]) for r in dem_sorted[:2]}
    top_fem = {(r["side"], r["band_mm"]) for r in fem_sorted[:2]}
    overlap_top2 = len(top_dem & top_fem)

    # also check if FEM damage already high (saturated) near iface while DEM still breaking
    fem825 = [r for r in fem_rows if r["step"] == 8250000]
    sat = [r for r in fem825 if r["band_mm"] == "0-1" and r["frac_V_near_cap"] > 0.5]

    # total new in DEM bands vs global
    k760, k825 = set(frames_broken[7600000]), set(frames_broken[8250000])
    new_g = k825 - k760
    n_new_in_bands = sum(r["n_new_breaks"] for r in focus)
    frac_new_in_bands = n_new_in_bands / max(len(new_g), 1)

    # early evolution: is FEM damage already concentrated in 0-1 before DEM surge?
    early = [r for r in fem_rows if r["step"] == 4500000 and r["band_mm"] == "0-1"]

    if overlap_top2 >= 1 and frac_new_in_bands > 0.15:
        verdict = "partial_iface_correspondence"
        ans = (
            "固定参考坐标下，交界附近有一定对应，但并非两侧同带宽同步集中；"
            "证据仅部分支持下一步排查交界机制，同时应保留两域各自演化对照。"
        )
    elif overlap_top2 == 0 and frac_new_in_bands < 0.2:
        verdict = "not_co_concentrated"
        ans = (
            "固定参考坐标下，FEM 损伤与 DEM 新增断键未在交界同带宽对应集中；"
            "证据不足以优先排查交界耦合机制，应转查两域各自损伤演化。"
        )
    elif overlap_top2 >= 1 and all(r["FEM_frac_V_gt0_s1"] > 0.7 for r in focus if r["band_mm"] == "0-1"):
        # FEM already saturated at iface while DEM still adds breaks — spatial co-location of growth may be weak
        # Check whether FEM growth (delta) is small while DEM new is large in 0-1
        dem_01 = sum(r["n_new_breaks"] for r in focus if r["band_mm"] == "0-1")
        fem_d01 = np.mean([r["d_frac_V_gt0"] for r in focus if r["band_mm"] == "0-1"])
        if dem_01 > 50 and fem_d01 < 0.05:
            verdict = "DEM_active_FEM_saturated_not_co_growth"
            ans = (
                "固定参考坐标下交界 0–1 mm：FEM 损伤已高/近饱和，760→825 增量小，"
                "而 DEM 内侧仍有新增断键；二者空间邻接但增长不同步。"
                "证据不足以单独定论交界耦合故障，应转查两域各自损伤演化（交界仅作对照带）。"
            )
        else:
            verdict = "iface_worth_check"
            ans = (
                "固定参考坐标下交界带存在可对齐的集中迹象；"
                "证据可支持下一步排查交界机制，但仍需与两域内部分带对照，不能直接推断耦合故障。"
            )
    else:
        verdict = "mixed"
        ans = (
            "固定参考坐标下仅见部分邻接、增长不同步；"
            "证据不足以单独支持交界机制排查优先，应转查两域各自损伤演化。"
        )

    # tighten with explicit numbers
    detail = "; ".join(
        f"{r['side']}{r['band_mm']}: dVgt0={r['d_frac_V_gt0']:.3f}, dMean={r['d_Damage_vol_mean']:.3f}, "
        f"new={r['n_new_breaks']}/{r['n0_bonds']}"
        for r in focus
    )

    # Re-evaluate more carefully from numbers
    # Primary question: co-concentration at interface in fixed ref?
    fem_growth_01 = [r for r in focus if r["band_mm"] == "0-1"]
    dem_new_01 = sum(r["n_new_breaks"] for r in fem_growth_01)
    dem_new_24 = sum(r["n_new_breaks"] for r in focus if r["band_mm"] == "2-4")
    fem_d_01 = np.mean([r["d_frac_V_gt0"] for r in fem_growth_01])
    fem_d_24 = np.mean([r["d_frac_V_gt0"] for r in focus if r["band_mm"] == "2-4"])
    fem_lvl_01 = np.mean([r["FEM_frac_V_gt0_s1"] for r in fem_growth_01])

    if dem_new_01 >= dem_new_24 and fem_lvl_01 > 0.5 and fem_d_01 <= fem_d_24 + 0.02:
        # DEM concentrates nearer iface; FEM level high near iface but growth may be outward
        final_ans = (
            "否：未表现为交界同带宽同步集中。"
            f"760→825 DEM 新增在 0–1 mm 内侧合计 {dem_new_01}、2–4 mm 合计 {dem_new_24}；"
            f"FEM 0–1 mm 已高位(frac_V_gt0≈{fem_lvl_01:.2f})但增量 d(frac_V_gt0)≈{fem_d_01:.3f}，"
            f"而 2–4 mm 增量≈{fem_d_24:.3f}。"
            "证据不足以优先排查交界耦合机制，应转查两域各自损伤演化。"
        )
        verdict = "not_co_concentrated_shift_to_domain_evolution"
    elif dem_new_01 > dem_new_24 * 1.5 and fem_d_01 > fem_d_24 and fem_d_01 > 0.05:
        final_ans = (
            "是：固定参考坐标下交界近带相对更集中；"
            "证据可支持下一步排查交界机制，但仍不能直接推断耦合故障，需并行保留域内演化对照。"
        )
        verdict = "co_concentrated_iface_check_ok"
    else:
        final_ans = (
            "否/不足：固定参考坐标下 FEM 损伤与 DEM 新增断键未清晰同带宽对应集中；"
            "证据不足以支持下一步优先排查交界机制，应转查两域各自损伤演化。"
        )
        verdict = "insufficient_or_not_co_concentrated"

    conclusions = [
        {"item": "coord_verify", "answer": verify["relation"], "code": ""},
        {"item": "760_to_825_band_detail", "answer": detail, "code": ""},
        {
            "item": "global_new_breaks_in_DEM_bands",
            "answer": f"n_new_global={len(new_g)}; n_new_in_0to4mm_DEM_bands={n_new_in_bands}; frac={frac_new_in_bands:.3f}",
            "code": "",
        },
        {"item": "final_verdict", "answer": final_ans, "code": verdict},
        {
            "item": "caveat",
            "answer": "Damage>0/0.999 不作已证实失效；空间对应不作耦合故障认定",
            "code": "",
        },
    ]
    write_csv(NOTES / "iface_band_quant_short_conclusions.csv", conclusions, ["item", "answer", "code"])

    # one necessary figure: 760->825 band contrast L/R
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.0), dpi=140)
    for ax, side in zip(axes, ("L", "R")):
        rows = [r for r in focus if r["side"] == side]
        rows = sorted(rows, key=lambda r: r["band_mm"])
        x = np.arange(len(rows))
        labs = [r["band_mm"] for r in rows]
        ax2 = ax.twinx()
        ax.bar(x - 0.2, [r["d_frac_V_gt0"] for r in rows], 0.4, color="steelblue", label="d fracV(D>0) FEM")
        ax2.bar(
            x + 0.2,
            [r["new_breaks_per_n0"] for r in rows],
            0.4,
            color="crimson",
            alpha=0.8,
            label="new breaks / n0 DEM",
        )
        ax.set_xticks(x)
        ax.set_xticklabels(labs)
        ax.set_xlabel("band mm from XIN (FEM out / DEM in)")
        ax.set_ylabel("FEM d fracV(Damage>0)")
        ax2.set_ylabel("DEM new/n0")
        ax.set_title(f"side {side}: 760->825e4 ref bands")
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="best")
    fig.suptitle("Interface bands fixed-ref: FEM damage increment vs DEM new breaks")
    fig.tight_layout()
    fig.savefig(FIG / "iface_band_quant_760_825.png")
    plt.close(fig)

    print("VERDICT:", verdict)
    print(final_ans)
    for r in focus:
        print(r)


if __name__ == "__main__":
    main()
