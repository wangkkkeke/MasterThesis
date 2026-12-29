#!/usr/bin/env python3
"""Read-only CORE→MID radial near-miss distribution (Rbase/Rfine). No insert/sim."""
from __future__ import annotations

import math
import os
import sys
from collections import defaultdict
from statistics import mean, median

import importlib.util

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "topo", os.path.join(_HERE, "puredem_corridor_topo_stats.py")
)
_topo = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_topo)
parse_vtk = _topo.parse_vtk

RD = 0.05
BAND_HALF = 0.0125
CORE_Y = 0.30
POLAR_Y = 0.80
MOTION_FREE = 1
ALPHA = 1.01

TIERS = [
    ("Rbase", "Result/BR2_BPM_L3XBC_PUREDEM"),
    ("Rfine", "Result/BR2_BPM_L3XBC_PUREDEM_Rfine_s20260819u"),
]


def yreg(y: float) -> str:
    yf = abs(y) / RD
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = int(round((len(s) - 1) * p))
    return s[k]


def load(root: str):
    pts, _, ps, _ = parse_vtk(os.path.join(root, "vtk", "Particle_step_000000.vtk"))
    rad = [float(v) for v in ps["radius"]]
    mode = [int(v) for v in ps["motion_mode"]]
    return pts, rad, mode


def contact_graph(pts, rad, mode):
    free = [i for i in range(len(pts)) if mode[i] == MOTION_FREE]
    adj = defaultdict(list)
    for a, i in enumerate(free):
        for j in free[a + 1 :]:
            d = math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])
            if d <= ALPHA * (rad[i] + rad[j]):
                adj[i].append(j)
                adj[j].append(i)
    Z = {i: len(adj[i]) for i in free}
    return free, adj, Z


def nearest_mid(i, pts, rad, free, preg):
    best = None
    for j in free:
        if preg[j] != "mid":
            continue
        d = math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])
        sumR = rad[i] + rad[j]
        if sumR <= 0:
            continue
        ratio = d / sumR
        gap_rel = ratio - 1.0
        dx = pts[j][0] - pts[i][0]
        dy = pts[j][1] - pts[i][1]
        # angle from outward radial (+/- y same sign as core y, or +y if y~0)
        sy = 1.0 if pts[i][1] >= 0 else -1.0
        # atan2(|dx|, sy*dy): 0 = pure outward along y
        ang = abs(math.atan2(dx, sy * dy)) * 180.0 / math.pi
        if best is None or ratio < best["ratio"]:
            best = dict(
                j=j,
                d=d,
                ratio=ratio,
                gap_rel=gap_rel,
                ang=ang,
                mid_y=pts[j][1],
                mid_x=pts[j][0],
            )
    return best


def audit(tag: str, root: str):
    pts, rad, mode = load(root)
    free, adj, Z = contact_graph(pts, rad, mode)
    preg = [yreg(pts[i][1]) for i in range(len(pts))]
    cores = [i for i in free if preg[i] == "core"]
    iface = [i for i in cores if 0.2 <= abs(pts[i][1]) / RD < 0.3]
    deep = [i for i in cores if abs(pts[i][1]) / RD < 0.2]
    mids = [i for i in free if preg[i] == "mid"]
    Rmean = mean(rad[i] for i in free)

    def collect(ids, label):
        rows = []
        for i in ids:
            nm = nearest_mid(i, pts, rad, free, preg)
            if nm is None:
                continue
            j = nm["j"]
            rows.append(
                dict(
                    i=i,
                    gap=nm["gap_rel"],
                    ratio=nm["ratio"],
                    ang=nm["ang"],
                    contact=nm["ratio"] <= ALPHA,
                    Zmid=Z.get(j, 0),
                    mid_half="U" if pts[j][1] >= 0 else "L",
                    mid_side="R" if pts[j][0] >= 0 else "L",
                    core_half="U" if pts[i][1] >= 0 else "L",
                    core_side="R" if pts[i][0] >= 0 else "L",
                    core_yf=abs(pts[i][1]) / RD,
                    d_over_Rmean=nm["d"] / Rmean,
                )
            )
        gaps = [r["gap"] for r in rows]
        ratios = [r["ratio"] for r in rows]
        angs = [r["ang"] for r in rows]
        Zm = [r["Zmid"] for r in rows]
        n = len(rows)
        def frac(pred):
            return sum(1 for r in rows if pred(r)) / n if n else float("nan")

        print(f"--- {tag} / {label} (n={n}) Rmean={Rmean:.4e} ---")
        print(
            f"  gap_rel   p10={pct(gaps,0.1):.3f} p50={pct(gaps,0.5):.3f} "
            f"p90={pct(gaps,0.9):.3f} mean={mean(gaps):.3f}"
        )
        print(
            f"  d/(Ri+Rj) p10={pct(ratios,0.1):.3f} p50={pct(ratios,0.5):.3f} "
            f"p90={pct(ratios,0.9):.3f} mean={mean(ratios):.3f}"
        )
        print(
            f"  ang_from_outward_y deg  p50={pct(angs,0.5):.1f} p90={pct(angs,0.9):.1f} "
            f"frac<30deg={frac(lambda r: r['ang'] < 30):.2f}"
        )
        print(
            f"  contact(ratio<=1.01)={frac(lambda r: r['contact']):.2f}  "
            f"0<gap<0.2={frac(lambda r: 0 < r['gap'] < 0.2):.2f}  "
            f"0<gap<0.5={frac(lambda r: 0 < r['gap'] < 0.5):.2f}  "
            f"0<gap<1.0={frac(lambda r: 0 < r['gap'] < 1.0):.2f}  "
            f"gap>=1.0={frac(lambda r: r['gap'] >= 1.0):.2f}"
        )
        print(
            f"  nearestMID Z: p50={pct(Zm,0.5):.1f} mean={mean(Zm):.2f}  "
            f"d/Rmean p50={pct([r['d_over_Rmean'] for r in rows],0.5):.2f}"
        )
        # UL / LR splits on gap p50
        for key, name in (("core_half", "U/L"), ("core_side", "xR/xL")):
            parts = defaultdict(list)
            for r in rows:
                parts[r[key]].append(r["gap"])
            bits = " ".join(
                f"{k}:n={len(v)} p50={pct(v,0.5):.3f}" for k, v in sorted(parts.items())
            )
            print(f"  by {name}: {bits}")
        return rows

    print(f"=== {tag} FREE={len(free)} Ncore={len(cores)} Nmid={len(mids)} ===")
    all_rows = collect(cores, "ALL_CORE")
    iface_rows = collect(iface, "IFACE_CORE[0.2,0.3)")
    deep_rows = collect(deep, "DEEP_CORE|y|<0.2")

    # CM contact density vs scale proxies
    cm = 0
    for i in cores:
        for j in adj[i]:
            if preg[j] == "mid":
                cm += 1
    # undirected
    cm //= 1  # each edge counted once from core side only — already once
    # actually each CM counted once from core endpoint — good
    print(
        f"  CM_edges(from CORE)={cm}  CM/Ncore={cm / len(cores):.3f}  "
        f"CM/Nmid={cm / len(mids):.3f}  Ncore/Nmid={len(cores) / len(mids):.3f}"
    )
    return dict(
        tag=tag,
        Rmean=Rmean,
        Ncore=len(cores),
        Nmid=len(mids),
        FREE=len(free),
        all=all_rows,
        iface=iface_rows,
        deep=deep_rows,
        cm=cm,
    )


def compare(a, b):
    print("\n=== Rbase vs Rfine (why nearer MID gets farther) ===")
    for label, key in (
        ("ALL_CORE", "all"),
        ("IFACE", "iface"),
        ("DEEP", "deep"),
    ):
        ra, rb = a[key], b[key]
        ga = [r["gap"] for r in ra]
        gb = [r["gap"] for r in rb]
        da = [r["d_over_Rmean"] for r in ra]
        db = [r["d_over_Rmean"] for r in rb]
        print(
            f"{label}: gap_p50 {pct(ga,0.5):.3f}->{pct(gb,0.5):.3f}  "
            f"gap_mean {mean(ga):.3f}->{mean(gb):.3f}  "
            f"d/Rmean_p50 {pct(da,0.5):.2f}->{pct(db,0.5):.2f}  "
            f"contact_frac "
            f"{sum(r['contact'] for r in ra)/len(ra):.2f}->"
            f"{sum(r['contact'] for r in rb)/len(rb):.2f}"
        )
    print(
        f"scale: FREE {a['FREE']}->{b['FREE']} x{b['FREE']/a['FREE']:.2f}  "
        f"Ncore {a['Ncore']}->{b['Ncore']} x{b['Ncore']/a['Ncore']:.2f}  "
        f"Nmid {a['Nmid']}->{b['Nmid']} x{b['Nmid']/a['Nmid']:.2f}  "
        f"CM {a['cm']}->{b['cm']} x{b['cm']/a['cm']:.2f}  "
        f"CM/Ncore {a['cm']/a['Ncore']:.3f}->{b['cm']/b['Ncore']:.3f}  "
        f"Rmean {a['Rmean']:.4e}->{b['Rmean']:.4e} x{b['Rmean']/a['Rmean']:.2f}"
    )
    for tag, root, rec in (
        ("Rbase", TIERS[0][1], a),
        ("Rfine", TIERS[1][1], b),
    ):
        pts, rad, mode = load(root)
        free = [i for i in range(len(pts)) if mode[i] == MOTION_FREE]
        preg = [yreg(pts[i][1]) for i in range(len(pts))]
        deep = [i for i in free if preg[i] == "core" and abs(pts[i][1]) / RD < 0.2]
        Rmean = rec["Rmean"]
        dcut = [(0.3 * RD - abs(pts[i][1])) / Rmean for i in deep]
        print(
            f"  {tag} deep CORE dist_to_cut/Rmean: p50={pct(dcut, 0.5):.2f} "
            f"mean={mean(dcut):.2f}  (geometric cut |y|=0.3 Rd)"
        )


def main():
    os.chdir(os.path.dirname(_HERE))
    out = {}
    for tag, path in TIERS:
        if not os.path.isdir(path):
            print(f"MISSING {tag}: {path}", file=sys.stderr)
            continue
        out[tag] = audit(tag, path)
    if "Rbase" in out and "Rfine" in out:
        compare(out["Rbase"], out["Rfine"])


if __name__ == "__main__":
    main()
