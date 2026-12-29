#!/usr/bin/env python3
"""Read-only CORE→MID connectivity audit (Rbase/Rfine, step0 VTK). No sim runs."""
from __future__ import annotations

import math
import os
import sys
from collections import defaultdict
from statistics import mean

import importlib.util

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "topo", os.path.join(_HERE, "puredem_corridor_topo_stats.py")
)
_topo = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_topo)
parse_vtk = _topo.parse_vtk

RD = 0.05
CORE_Y = 0.30
POLAR_Y = 0.80
MOTION_FREE = 1
PAIR_FF = 2
GAP_TOL_REL = 0.01  # original FF candidate rule in bpm_n0_install_bonds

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


def load(root: str):
    pts, _, ps, _ = parse_vtk(os.path.join(root, "vtk", "Particle_step_000000.vtk"))
    _, cells, _, bs = parse_vtk(os.path.join(root, "vtk", "Bond_step_000000.vtk"))
    mode = [int(v) for v in ps["motion_mode"]]
    rad = [float(v) for v in ps["radius"]]
    pair = [int(v) for v in bs["bond_pair_type"]]
    free = [i for i in range(len(pts)) if mode[i] == MOTION_FREE]
    preg = [yreg(pts[i][1]) for i in range(len(pts))]
    ff = set()
    for ci, cell in enumerate(cells):
        if pair[ci] != PAIR_FF:
            continue
        a, b = cell
        if mode[a] != MOTION_FREE or mode[b] != MOTION_FREE:
            continue
        ff.add((min(a, b), max(a, b)))
    return pts, rad, free, preg, ff


def audit_tier(tag: str, root: str):
    pts, rad, free, preg, ff = load(root)
    cores = [i for i in free if preg[i] == "core"]
    mids = [i for i in free if preg[i] == "mid"]

    # global: original cand == act FF (LEGACY 1:1)
    cand = set()
    for ii, i in enumerate(free):
        for j in free[ii + 1 :]:
            d = math.dist(pts[i], pts[j])
            sumR = rad[i] + rad[j]
            if sumR > 0 and d <= sumR * (1.0 + GAP_TOL_REL):
                cand.add((min(i, j), max(i, j)))

    rows = []
    cm_cand = set()
    cm_ff = set()
    for i in cores:
        cands_j = []
        for j in mids:
            d = math.dist(pts[i], pts[j])
            sumR = rad[i] + rad[j]
            key = (min(i, j), max(i, j))
            if sumR > 0 and d <= sumR * (1.0 + GAP_TOL_REL):
                cands_j.append(j)
                cm_cand.add(key)
            if key in ff:
                cm_ff.add(key)
        best = None
        for j in mids:
            d = math.dist(pts[i], pts[j])
            sumR = rad[i] + rad[j]
            gr = (d - sumR) / sumR if sumR > 0 else 1e9
            if best is None or gr < best:
                best = gr
        nc = len(cands_j)
        nf = sum(1 for j in cands_j if (min(i, j), max(i, j)) in ff)
        nmid = sum(
            1
            for a, b in ff
            if (a == i and preg[b] == "mid") or (b == i and preg[a] == "mid")
        )
        rows.append(
            dict(nc=nc, nf=nf, miss=nc - nf, nmid=nmid, nearest_gap=best)
        )

    by = defaultdict(list)
    for r in rows:
        bk = "0" if r["nmid"] == 0 else ("1" if r["nmid"] == 1 else "ge2")
        by[bk].append(r)

    print(f"=== {tag} ===")
    print(
        f"FREE={len(free)} Ncore={len(cores)} Nmid={len(mids)} "
        f"global_candFF={len(cand)} actFF={len(ff)} "
        f"miss_pairs={len(cand - ff)} (expect 0 under LEGACY_1TO1)"
    )
    print(
        f"unique CORE-MID: cand={len(cm_cand)} ff={len(cm_ff)} "
        f"miss={len(cm_cand - cm_ff)}"
    )
    for bk in ("0", "1", "ge2"):
        rs = by[bk]
        n = len(rs)
        if n == 0:
            print(f"  Nmid={bk}: n=0")
            continue
        print(
            f"  Nmid={bk}: n={n} ({100.0 * n / len(rows):.1f}%) "
            f"mean_cand={mean(r['nc'] for r in rs):.2f} "
            f"mean_ff={mean(r['nf'] for r in rs):.2f} "
            f"mean_miss={mean(r['miss'] for r in rs):.2f} "
            f"frac_cand0={sum(1 for r in rs if r['nc'] == 0) / n:.2f}"
        )
    ng = sorted(r["nearest_gap"] for r in rows)
    def pct(p):
        return ng[int(round((len(ng) - 1) * p))]

    print(
        f"nearestMID gap_rel: p50={pct(0.5):.3f} p90={pct(0.9):.3f} "
        f"frac<=0.01={sum(1 for g in ng if g <= 0.01) / len(ng):.2f}"
    )


def main():
    root0 = os.path.dirname(_HERE)
    os.chdir(root0)
    for tag, path in TIERS:
        if not os.path.isdir(path):
            print(f"MISSING {tag}: {path}", file=sys.stderr)
            continue
        audit_tier(tag, path)


if __name__ == "__main__":
    main()
