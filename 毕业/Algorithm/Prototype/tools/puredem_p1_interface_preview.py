#!/usr/bin/env python3
"""P1 read-only geometric preview: virtual interface void fill (no sim/Builder)."""
from __future__ import annotations

import copy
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
BAND_HALF = 0.0125
CORE_Y = 0.30
POLAR_Y = 0.80
MOTION_FREE = 1
ALPHA = 1.01
CM_LO, CM_HI = 0.25, 0.35
MP_LO, MP_HI = 0.75, 0.85
R_RANGE = {
    "Rbase": (0.0016, 0.0024),
    "Rfine": (0.0012, 0.0018),
}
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
    mode = [int(v) for v in ps["motion_mode"]]
    rad = [float(v) for v in ps["radius"]]
    return [list(p) for p in pts], rad[:], mode[:]


def in_band(x: float) -> bool:
    return abs(x) <= BAND_HALF + 1e-12


def in_strip(y: float, lo: float, hi: float) -> bool:
    yf = abs(y) / RD
    return lo - 1e-15 <= yf < hi + 1e-15


def can_place(x, y, R, pts, rad) -> bool:
    if not in_band(x):
        return False
    if x * x + y * y > (RD - R) * (RD - R):
        return False
    for i, (px, py, _pz) in enumerate(pts):
        d = math.hypot(x - px, y - py)
        if d + 1e-12 < R + rad[i]:
            return False
    return True


def contact_edges(pts, rad, mode, alpha=ALPHA):
    free = [i for i in range(len(pts)) if mode[i] == MOTION_FREE]
    edges = []
    for a, i in enumerate(free):
        for j in free[a + 1 :]:
            d = math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])
            sumR = rad[i] + rad[j]
            if sumR > 0 and d <= alpha * sumR:
                edges.append((i, j))
    return free, edges


def metrics(pts, rad, mode):
    free, edges = contact_edges(pts, rad, mode)
    preg = [yreg(p[1]) for p in pts]
    adj = defaultdict(list)
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    cores = [i for i in free if preg[i] == "core"]
    mids = [i for i in free if preg[i] == "mid"]
    cm = mp = 0
    for i, j in edges:
        s = frozenset({preg[i], preg[j]})
        if s == {"core", "mid"}:
            cm += 1
        elif s == {"mid", "polar"}:
            mp += 1
    nff = len(edges)
    cm_nodes = set(cores) | set(mids)
    cm_adj = defaultdict(list)
    for i, j in edges:
        if i in cm_nodes and j in cm_nodes:
            cm_adj[i].append(j)
            cm_adj[j].append(i)
    mid_set = set(mids)
    deep = [i for i in cores if abs(pts[i][1]) / RD < 0.2]
    iface = [i for i in cores if 0.2 <= abs(pts[i][1]) / RD < 0.3]
    path_ok = deep_ok = 0
    iface_nmid0 = 0
    for c in cores:
        nmid = sum(1 for j in adj[c] if preg[j] == "mid")
        if c in iface and nmid == 0:
            iface_nmid0 += 1
        stack = [c]
        seen = {c}
        ok = False
        while stack and not ok:
            u = stack.pop()
            for v in cm_adj[u]:
                if v in seen:
                    continue
                seen.add(v)
                if v in mid_set:
                    ok = True
                    break
                stack.append(v)
        if ok:
            path_ok += 1
            if c in deep:
                deep_ok += 1
    stack = list(cores)
    seen = set(cores)
    while stack:
        u = stack.pop()
        for v in cm_adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    exits = 0
    for i, j in edges:
        if {preg[i], preg[j]} != {"mid", "polar"}:
            continue
        mid = i if preg[i] == "mid" else j
        if mid in seen:
            exits += 1
    Z = {i: 0 for i in free}
    for i, j in edges:
        Z[i] += 1
        Z[j] += 1

    def strip_ids(lo, hi):
        return [
            i
            for i in free
            if in_band(pts[i][0]) and in_strip(pts[i][1], lo, hi)
        ]

    def strip_stats(lo, hi):
        ids = strip_ids(lo, hi)
        if not ids:
            return dict(phi=0.0, Z=0.0, n=0, z5=0.0, maxCC=0, maxCCn=0.0)
        area = sum(math.pi * rad[i] * rad[i] for i in ids)
        box = 2 * BAND_HALF * 2 * (hi - lo) * RD
        phi = area / box if box > 0 else 0.0
        zmean = mean(Z[i] for i in ids)
        z5 = sum(1 for i in ids if Z[i] >= 5) / len(ids)
        idset = set(ids)
        best = 0
        seen_cc = set()
        for s in ids:
            if s in seen_cc:
                continue
            st = [s]
            seen_cc.add(s)
            sz = 0
            while st:
                u = st.pop()
                sz += 1
                for v in adj[u]:
                    if v in idset and v not in seen_cc:
                        seen_cc.add(v)
                        st.append(v)
            best = max(best, sz)
        return dict(
            phi=phi,
            Z=zmean,
            n=len(ids),
            z5=z5,
            maxCC=best,
            maxCCn=best / len(ids),
        )

    scm = strip_stats(CM_LO, CM_HI)
    smp = strip_stats(MP_LO, MP_HI)
    return dict(
        FREE=len(free),
        FF=nff,
        CM=cm,
        MP=mp,
        CM_FF=cm / nff if nff else 0.0,
        MP_FF=mp / nff if nff else 0.0,
        path_MID=path_ok / len(cores) if cores else 0.0,
        deep_path=deep_ok / len(deep) if deep else 0.0,
        Ndeep=len(deep),
        iface_Nmid0=iface_nmid0 / len(iface) if iface else 0.0,
        Niface=len(iface),
        exit_core=exits / len(cores) if cores else 0.0,
        exits=exits,
        Ncore=len(cores),
        Zmean=mean(Z.values()) if Z else 0.0,
        scm=scm,
        smp=smp,
    )


def try_insert_strip(pts, rad, mode, rmin, rmax, lo, hi, grid_div=10, max_insert=60):
    xs = [
        -BAND_HALF + (2 * BAND_HALF) * (ix + 0.5) / grid_div for ix in range(grid_div)
    ]
    ys = []
    for sign in (+1, -1):
        for iy in range(grid_div):
            yf = lo + (hi - lo) * (iy + 0.5) / grid_div
            ys.append(sign * yf * RD)
    sites = []
    for x in xs:
        for y in ys:
            rvoid = 1e9
            for i, (px, py, _pz) in enumerate(pts):
                d = math.hypot(x - px, y - py) - rad[i]
                if d < rvoid:
                    rvoid = d
            rvoid = min(rvoid, BAND_HALF - abs(x), RD - math.hypot(x, y))
            sites.append((rvoid, x, y))
    sites.sort(reverse=True)
    R_try = [rmax, 0.5 * (rmin + rmax), rmin]
    inserted = 0
    for rvoid, x, y in sites:
        if inserted >= max_insert:
            break
        if rvoid < rmin:
            continue
        placed = False
        for R in R_try:
            if R > rvoid + 1e-12:
                continue
            for dx, dy in (
                (0, 0),
                (0.15 * R, 0),
                (-0.15 * R, 0),
                (0, 0.15 * R),
                (0, -0.15 * R),
            ):
                xx, yy = x + dx, y + dy
                if can_place(xx, yy, R, pts, rad):
                    pts.append([xx, yy, 0.0])
                    rad.append(R)
                    mode.append(MOTION_FREE)
                    inserted += 1
                    placed = True
                    break
            if placed:
                break
    return inserted


def fmt_row(name, b, a, is_float=True):
    if is_float:
        print(f"{name:30s}  {b:10.4f}  {a:10.4f}  {a - b:+10.4f}")
    else:
        print(f"{name:30s}  {b:10d}  {a:10d}  {a - b:+10d}")


def run_tier(tag, root):
    rmin, rmax = R_RANGE[tag]
    pts0, rad0, mode0 = load(root)
    before = metrics(pts0, rad0, mode0)
    pts = copy.deepcopy(pts0)
    rad = rad0[:]
    mode = mode0[:]
    n1 = try_insert_strip(pts, rad, mode, rmin, rmax, CM_LO, CM_HI)
    n2 = try_insert_strip(pts, rad, mode, rmin, rmax, MP_LO, MP_HI)
    after = metrics(pts, rad, mode)
    print(f"=== {tag} P1 preview (virtual +CM={n1} +MP={n2} total+{n1 + n2}) ===")
    print(f"{'metric':30s}  {'before':>10}  {'after':>10}  {'delta':>10}")
    fmt_row("FREE", before["FREE"], after["FREE"], False)
    fmt_row("FF", before["FF"], after["FF"], False)
    fmt_row("CM", before["CM"], after["CM"], False)
    fmt_row("MP", before["MP"], after["MP"], False)
    fmt_row("CM/FF", before["CM_FF"], after["CM_FF"])
    fmt_row("MP/FF", before["MP_FF"], after["MP_FF"])
    fmt_row("path_to_MID", before["path_MID"], after["path_MID"])
    fmt_row("deep(|y|<0.2) path_to_MID", before["deep_path"], after["deep_path"])
    fmt_row("iface[0.2,0.3) Nmid0", before["iface_Nmid0"], after["iface_Nmid0"])
    fmt_row("radial_exit/Ncore", before["exit_core"], after["exit_core"])
    fmt_row("radial_exits", before["exits"], after["exits"], False)
    fmt_row("Zmean_FREE", before["Zmean"], after["Zmean"])
    for prefix, key in (("CM_strip", "scm"), ("MP_strip", "smp")):
        b, a = before[key], after[key]
        fmt_row(f"{prefix} phi", b["phi"], a["phi"])
        fmt_row(f"{prefix} Z", b["Z"], a["Z"])
        fmt_row(f"{prefix} n", b["n"], a["n"], False)
        fmt_row(f"{prefix} Z>=5 frac", b["z5"], a["z5"])
        fmt_row(f"{prefix} maxCC", b["maxCC"], a["maxCC"], False)
        fmt_row(f"{prefix} maxCC/n", b["maxCCn"], a["maxCCn"])
    return before, after, n1 + n2


def main():
    os.chdir(os.path.dirname(_HERE))
    results = {}
    for tag, path in TIERS:
        if not os.path.isdir(path):
            print(f"MISSING {tag}: {path}", file=sys.stderr)
            continue
        results[tag] = run_tier(tag, path)
    print("\n=== cross-tier exit/core & path ===")
    for tag in ("Rbase", "Rfine"):
        if tag not in results:
            continue
        b, a, n = results[tag]
        print(
            f"{tag} (+{n}): path {b['path_MID']:.3f}->{a['path_MID']:.3f}  "
            f"deep_path {b['deep_path']:.3f}->{a['deep_path']:.3f}  "
            f"exit/core {b['exit_core']:.3f}->{a['exit_core']:.3f}  "
            f"MP {b['MP']}->{a['MP']}"
        )


if __name__ == "__main__":
    main()
